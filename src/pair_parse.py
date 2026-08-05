from __future__ import annotations

import re
from dataclasses import asdict, dataclass
from typing import Any


_SEQ_LINE = re.compile(
    r"^(\S+)\s+(\d+)\s+([A-Za-z\-]+)\s+(\d+)\s*$"
)
_MID_LINE = re.compile(r"^[\s|.|:]+$")


@dataclass
class SeqLine:
    label: str
    left: int
    right: int
    chars: list[dict[str, Any]]  # {c, p} p is None for gaps


@dataclass
class AlignmentBlock:
    seq1: SeqLine
    mid: str
    seq2: SeqLine


def _expand_chars(seq: str, left: int) -> list[dict[str, Any]]:
    pos = left
    out: list[dict[str, Any]] = []
    for ch in seq:
        if ch == "-":
            out.append({"c": ch, "p": None})
        else:
            out.append({"c": ch, "p": pos})
            pos += 1
    return out


def parse_pair_blocks(pair_text: str) -> list[AlignmentBlock]:
    """
    Parse EMBOSS pair-format body into alignment blocks.

    Skips header comment lines. Expects repeating triplets:
    seq1 line, match line, seq2 line.
    """
    lines = [ln.rstrip("\n") for ln in pair_text.splitlines()]
    # Drop report header until after the first alignment body separator end
    body_start = 0
    for i, ln in enumerate(lines):
        if ln.startswith("#====") and i > 0:
            # end of stats block; body follows blank lines
            body_start = i + 1
    while body_start < len(lines) and (
        not lines[body_start].strip() or lines[body_start].lstrip().startswith("#")
    ):
        body_start += 1

    blocks: list[AlignmentBlock] = []
    i = body_start
    while i < len(lines):
        ln = lines[i]
        if not ln.strip() or ln.startswith("#"):
            i += 1
            continue
        m1 = _SEQ_LINE.match(ln.strip()) if ln.strip() else None
        # Some pair lines have variable spacing; try original too
        if not m1:
            m1 = _SEQ_LINE.match(ln)
        if not m1:
            i += 1
            continue
        if i + 2 >= len(lines):
            break
        mid = lines[i + 1]
        m2 = _SEQ_LINE.match(lines[i + 2].strip()) or _SEQ_LINE.match(lines[i + 2])
        if not m2:
            i += 1
            continue

        label1, left1, seq1, right1 = m1.group(1), int(m1.group(2)), m1.group(3), int(m1.group(4))
        label2, left2, seq2, right2 = m2.group(1), int(m2.group(2)), m2.group(3), int(m2.group(4))

        # Mid line may be shorter/longer; pad/trim to seq width for display
        width = max(len(seq1), len(seq2))
        mid_stripped = mid
        # Match lines are often indented to align under sequence; take rightmost width chars
        if len(mid_stripped) >= width:
            mid_disp = mid_stripped[-width:]
        else:
            mid_disp = mid_stripped.rjust(width)

        blocks.append(
            AlignmentBlock(
                seq1=SeqLine(label1, left1, right1, _expand_chars(seq1, left1)),
                mid=mid_disp,
                seq2=SeqLine(label2, left2, right2, _expand_chars(seq2, left2)),
            )
        )
        i += 3

    return blocks


def blocks_to_payload(
    blocks: list[AlignmentBlock],
    seq1_label: str,
    seq2_label: str,
) -> dict[str, Any]:
    return {
        "seq1_label": seq1_label,
        "seq2_label": seq2_label,
        "blocks": [
            {
                "seq1": asdict(b.seq1),
                "mid": b.mid,
                "seq2": asdict(b.seq2),
            }
            for b in blocks
        ],
    }
