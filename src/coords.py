from __future__ import annotations

from dataclasses import dataclass

from .models import FetchedSequence, GeneLocus


class CoordinateMapError(ValueError):
    pass


@dataclass(frozen=True)
class MappedSelection:
    """Map a Needle/Water 1-based sequence range onto a fetched genomic window."""

    fetched: FetchedSequence
    needle_start_1: int  # inclusive, EMBOSS pair numbering
    needle_end_1: int  # inclusive
    pad_bp: int

    @property
    def seq_i0(self) -> int:
        return self.needle_start_1 - 1

    @property
    def seq_i1(self) -> int:
        """Python-style exclusive end index into ungapped DNA."""
        return self.needle_end_1

    @property
    def selected_seq(self) -> str:
        return self.fetched.sequence[self.seq_i0 : self.seq_i1]

    @property
    def gen_start_1(self) -> int:
        """1-based inclusive genomic start of the selection."""
        return self.fetched.start_0 + self.needle_start_1

    @property
    def gen_end_1(self) -> int:
        """1-based inclusive genomic end of the selection."""
        return self.fetched.start_0 + self.needle_end_1

    @property
    def chrom(self) -> str:
        return self.fetched.chrom

    @property
    def genome(self) -> str:
        return self.fetched.genome

    @property
    def locus(self) -> GeneLocus | None:
        return self.fetched.locus

    @property
    def gene_label(self) -> str:
        if self.locus:
            return self.locus.symbol
        return self.fetched.header

    @property
    def ctx_i0(self) -> int:
        return max(0, self.seq_i0 - self.pad_bp)

    @property
    def ctx_i1(self) -> int:
        return min(len(self.fetched.sequence), self.seq_i1 + self.pad_bp)

    @property
    def context_seq(self) -> str:
        return self.fetched.sequence[self.ctx_i0 : self.ctx_i1]

    @property
    def highlight_in_context(self) -> tuple[str, str, str]:
        """Split context into (left, selected, right) for display."""
        rel_start = self.seq_i0 - self.ctx_i0
        rel_end = self.seq_i1 - self.ctx_i0
        ctx = self.context_seq
        return ctx[:rel_start], ctx[rel_start:rel_end], ctx[rel_end:]

    @property
    def ctx_gen_start_1(self) -> int:
        return self.fetched.start_0 + self.ctx_i0 + 1

    @property
    def ctx_gen_end_1(self) -> int:
        return self.fetched.start_0 + self.ctx_i1

    @property
    def position_str(self) -> str:
        if self.gen_start_1 == self.gen_end_1:
            return f"{self.chrom}:{self.gen_start_1:,}"
        return f"{self.chrom}:{self.gen_start_1:,}-{self.gen_end_1:,}"

    @property
    def buffered_position_str(self) -> str:
        return f"{self.chrom}:{self.ctx_gen_start_1:,}-{self.ctx_gen_end_1:,}"

    @property
    def ucsc_url(self) -> str:
        genome = self.genome if self.genome != "import" else "hg38"
        return (
            "https://genome.ucsc.edu/cgi-bin/hgTracks"
            f"?db={genome}&position={self.chrom}:{self.ctx_gen_start_1}-{self.ctx_gen_end_1}"
        )


def map_needle_selection(
    fetched: FetchedSequence,
    needle_start_1: int,
    needle_end_1: int | None = None,
    pad_bp: int = 5,
) -> MappedSelection:
    """
    Convert EMBOSS pair 1-based indices on a fetched sequence to genomic coords.

    Formula (genomic + strand window from UCSC fetch):
        genomic_1based = fetched.start_0 + needle_1based

    which is equivalent to:
        display_window_start + needle_1based - 1
    """
    if fetched.genome == "import" or fetched.chrom == "import":
        raise CoordinateMapError(
            "This sequence was imported (no UCSC window). "
            "Genomic coordinates are only available for UCSC-fetched sequences."
        )
    if needle_end_1 is None:
        needle_end_1 = needle_start_1

    start = int(needle_start_1)
    end = int(needle_end_1)
    pad = max(0, int(pad_bp))
    n = len(fetched.sequence)

    if start < 1 or end < 1:
        raise CoordinateMapError("Needle positions must be >= 1.")
    if end < start:
        raise CoordinateMapError("Needle end must be >= start.")
    if start > n or end > n:
        raise CoordinateMapError(
            f"Needle range {start}-{end} is outside sequence length {n}."
        )

    return MappedSelection(
        fetched=fetched,
        needle_start_1=start,
        needle_end_1=end,
        pad_bp=pad,
    )
