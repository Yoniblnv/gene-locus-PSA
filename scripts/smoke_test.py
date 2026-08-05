#!/usr/bin/env python3
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.emboss import emboss_healthcheck, run_pairwise
from src.ucsc import fetch_gene_sequence, lookup_gene


def main() -> None:
    print("HEALTH", emboss_healthcheck())
    g1 = lookup_gene("HLA-DQA1")
    g2 = lookup_gene("HLA-DQA2")
    print(
        "DQA1",
        g1.transcript_id,
        g1.chrom,
        g1.display_start,
        g1.display_end,
        g1.strand,
        g1.source_table,
    )
    print(
        "DQA2",
        g2.transcript_id,
        g2.chrom,
        g2.display_start,
        g2.display_end,
        g2.strand,
        g2.source_table,
    )
    s1 = fetch_gene_sequence("HLA-DQA1", upstream=350, downstream=0)
    s2 = fetch_gene_sequence("HLA-DQA2", upstream=350, downstream=0)
    print("SEQ1", s1.header, s1.length, s1.chrom, s1.start_0 + 1, s1.end_0)
    print("SEQ2", s2.header, s2.length, s2.chrom, s2.start_0 + 1, s2.end_0)
    result = run_pairwise(
        s1.sequence[:800],
        s2.sequence[:800],
        s1.header,
        s2.header,
        "needle",
    )
    print("ALIGN", result.identity, result.gaps, result.score)
    print("\n".join(result.pair_text.splitlines()[:12]))


if __name__ == "__main__":
    main()
