from __future__ import annotations

import re
from typing import Iterable

import pymysql
import requests

from .models import FetchedSequence, GeneLocus

UCSC_MYSQL_HOST = "genome-mysql.soe.ucsc.edu"
UCSC_MYSQL_USER = "genome"
UCSC_SEQUENCE_URL = "https://api.genome.ucsc.edu/getData/sequence"
DEFAULT_GENOME = "hg38"

# Prefer MANE / RefSeq Select, then curated RefSeq, then full ncbiRefSeq.
_LOOKUP_TABLES = (
    ("ncbiRefSeqSelect", "MANE / RefSeq Select"),
    ("ncbiRefSeqCurated", "NCBI RefSeq Curated"),
    ("ncbiRefSeq", "NCBI RefSeq"),
)


class GeneLookupError(LookupError):
    pass


class SequenceFetchError(RuntimeError):
    pass


def _connect(genome: str = DEFAULT_GENOME):
    return pymysql.connect(
        host=UCSC_MYSQL_HOST,
        user=UCSC_MYSQL_USER,
        database=genome,
        cursorclass=pymysql.cursors.DictCursor,
        connect_timeout=20,
        read_timeout=60,
    )


def _rows_to_loci(
    rows: Iterable[dict], symbol: str, source_table: str
) -> list[GeneLocus]:
    loci: list[GeneLocus] = []
    for row in rows:
        chrom = row["chrom"]
        if "_" in chrom:  # skip alt / random contigs by default
            continue
        loci.append(
            GeneLocus(
                symbol=symbol,
                transcript_id=row["name"],
                chrom=chrom,
                tx_start=int(row["txStart"]),
                tx_end=int(row["txEnd"]),
                strand=row["strand"],
                exon_count=int(row["exonCount"]),
                source_table=source_table,
            )
        )
    return loci


def lookup_gene(symbol: str, genome: str = DEFAULT_GENOME) -> GeneLocus:
    """
    Resolve a gene symbol to one canonical transcript locus.

    Prefers ncbiRefSeqSelect (MANE Select / RefSeq Select on hg38), then curated,
    then full RefSeq. Full gene span = txStart–txEnd (exons + introns).
    """
    symbol = symbol.strip()
    if not symbol:
        raise GeneLookupError("Gene symbol is empty.")

    last_error = None
    with _connect(genome) as conn:
        with conn.cursor() as cur:
            for table, label in _LOOKUP_TABLES:
                try:
                    cur.execute(
                        f"""
                        SELECT name, name2, chrom, txStart, txEnd, strand, exonCount
                        FROM `{table}`
                        WHERE name2 = %s
                        ORDER BY (chrom LIKE '%%_%%') ASC,
                                 (txEnd - txStart) DESC,
                                 name ASC
                        """,
                        (symbol,),
                    )
                    rows = cur.fetchall()
                except pymysql.err.ProgrammingError as exc:
                    last_error = exc
                    continue

                loci = _rows_to_loci(rows, symbol, label)
                if loci:
                    # Prefer primary chromosomes; already sorted with alts last.
                    primary = [x for x in loci if "_" not in x.chrom]
                    return (primary or loci)[0]

    # Case-insensitive fallback on Select table
    with _connect(genome) as conn:
        with conn.cursor() as cur:
            cur.execute(
                """
                SELECT name, name2, chrom, txStart, txEnd, strand, exonCount
                FROM ncbiRefSeqSelect
                WHERE UPPER(name2) = UPPER(%s)
                ORDER BY (chrom LIKE '%%_%%') ASC,
                         (txEnd - txStart) DESC,
                         name ASC
                """,
                (symbol,),
            )
            loci = _rows_to_loci(cur.fetchall(), symbol, "MANE / RefSeq Select")
            if loci:
                primary = [x for x in loci if "_" not in x.chrom]
                return (primary or loci)[0]

    hint = f" (last DB error: {last_error})" if last_error else ""
    raise GeneLookupError(
        f"No RefSeq/MANE transcript found for '{symbol}' in {genome}.{hint}"
    )


def chrom_size(chrom: str, genome: str = DEFAULT_GENOME) -> int | None:
    try:
        with _connect(genome) as conn:
            with conn.cursor() as cur:
                cur.execute(
                    "SELECT size FROM chromInfo WHERE chrom = %s", (chrom,)
                )
                row = cur.fetchone()
                return int(row["size"]) if row else None
    except Exception:
        return None


def fetch_sequence(
    chrom: str,
    start_0: int,
    end_0: int,
    genome: str = DEFAULT_GENOME,
    header: str = "sequence",
    locus: GeneLocus | None = None,
) -> FetchedSequence:
    """
    Fetch genomic DNA from UCSC REST API as + strand raw coordinates.

    Coordinates are 0-based half-open, matching UCSC API.
    """
    if end_0 <= start_0:
        raise SequenceFetchError("Invalid interval: end must be greater than start.")

    size = chrom_size(chrom, genome)
    note_parts: list[str] = []
    if size is not None and end_0 > size:
        end_0 = size
        note_parts.append(f"truncated to chromosome end ({size})")
    if start_0 < 0:
        start_0 = 0
        note_parts.append("clamped start to 0")

    params = {
        "genome": genome,
        "chrom": chrom,
        "start": start_0,
        "end": end_0,
    }
    try:
        resp = requests.get(UCSC_SEQUENCE_URL, params=params, timeout=60)
        resp.raise_for_status()
        payload = resp.json()
    except requests.RequestException as exc:
        raise SequenceFetchError(f"UCSC sequence request failed: {exc}") from exc

    dna = payload.get("dna") or payload.get("sequence")
    if not dna:
        raise SequenceFetchError(f"UCSC returned no DNA for {chrom}:{start_0}-{end_0}")

    dna = re.sub(r"\s+", "", str(dna)).upper()
    return FetchedSequence(
        header=header.lstrip(">"),
        sequence=dna,
        locus=locus,
        chrom=chrom,
        start_0=start_0,
        end_0=end_0,
        genome=genome,
        note="; ".join(note_parts),
    )


def fetch_gene_sequence(
    symbol: str,
    upstream: int = 0,
    downstream: int = 0,
    genome: str = DEFAULT_GENOME,
    header: str | None = None,
) -> FetchedSequence:
    locus = lookup_gene(symbol, genome=genome)
    start_0, end_0 = locus.padded_window(upstream, downstream)
    if header is None:
        header = make_sequence_header(locus.symbol, upstream, downstream)
    return fetch_sequence(
        chrom=locus.chrom,
        start_0=start_0,
        end_0=end_0,
        genome=genome,
        header=header,
        locus=locus,
    )


def make_sequence_header(symbol: str, upstream: int, downstream: int) -> str:
    parts = [symbol]
    if upstream:
        parts.append(f"{upstream}bpUpstream")
    if downstream:
        parts.append(f"{downstream}bpDownstream")
    if len(parts) == 1:
        parts.append("geneLocus")
    return "_".join(parts)


def make_job_title(symbols: list[str], upstream: int, downstream: int) -> str:
    if len(symbols) >= 2:
        base = f"{symbols[0]}-{symbols[1]}"
    elif symbols:
        base = symbols[0]
    else:
        base = "alignment"
    parts = [base]
    if upstream:
        parts.append(f"{upstream}bpUpstream")
    if downstream:
        parts.append(f"{downstream}bpDownstream")
    return "_".join(parts)
