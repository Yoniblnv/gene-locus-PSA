from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class GeneLocus:
    """Genomic locus for a chosen transcript (UCSC 0-based half-open coords)."""

    symbol: str
    transcript_id: str
    chrom: str
    tx_start: int  # 0-based inclusive
    tx_end: int  # 0-based exclusive
    strand: str  # '+' or '-'
    exon_count: int
    source_table: str

    @property
    def display_start(self) -> int:
        """1-based inclusive start (UCSC browser style)."""
        return self.tx_start + 1

    @property
    def display_end(self) -> int:
        """1-based inclusive end (UCSC browser style)."""
        return self.tx_end

    @property
    def length_bp(self) -> int:
        return self.tx_end - self.tx_start

    def padded_window(self, upstream: int, downstream: int) -> tuple[int, int]:
        """
        Return 0-based half-open genomic window after left/right padding.

        Strand-independent browser orientation:
        - upstream = extend left (lower genomic coordinates)
        - downstream = extend right (higher genomic coordinates)
        """
        up = max(0, int(upstream))
        down = max(0, int(downstream))
        start = self.tx_start - up
        end = self.tx_end + down
        return max(0, start), end

    def ucsc_position(self, upstream: int = 0, downstream: int = 0) -> str:
        start, end = self.padded_window(upstream, downstream)
        return f"{self.chrom}:{start + 1}-{end}"


@dataclass
class FetchedSequence:
    header: str
    sequence: str
    locus: GeneLocus | None
    chrom: str
    start_0: int
    end_0: int
    genome: str
    note: str = ""

    @property
    def fasta(self) -> str:
        seq = self.sequence
        wrapped = "\n".join(seq[i : i + 80] for i in range(0, len(seq), 80))
        return f">{self.header}\n{wrapped}\n"

    @property
    def length(self) -> int:
        return len(self.sequence)
