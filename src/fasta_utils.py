from __future__ import annotations

import re
from dataclasses import dataclass


@dataclass
class FastaRecord:
    header: str
    sequence: str

    @property
    def fasta(self) -> str:
        seq = self.sequence.upper()
        wrapped = "\n".join(seq[i : i + 80] for i in range(0, len(seq), 80))
        return f">{self.header}\n{wrapped}\n"


def parse_fasta(text: str) -> list[FastaRecord]:
    text = (text or "").strip()
    if not text:
        return []

    if not text.startswith(">"):
        seq = re.sub(r"[^ACGTacgtNn]", "", text)
        if not seq:
            return []
        return [FastaRecord(header="imported_sequence", sequence=seq.upper())]

    records: list[FastaRecord] = []
    header: str | None = None
    chunks: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                seq = re.sub(r"[^ACGTacgtNn]", "", "".join(chunks)).upper()
                if seq:
                    records.append(FastaRecord(header=header, sequence=seq))
            header = line[1:].strip() or f"sequence_{len(records) + 1}"
            chunks = []
        else:
            chunks.append(line)
    if header is not None:
        seq = re.sub(r"[^ACGTacgtNn]", "", "".join(chunks)).upper()
        if seq:
            records.append(FastaRecord(header=header, sequence=seq))
    return records


def sanitize_seq_name(name: str, fallback: str = "seq") -> str:
    name = (name or fallback).strip()
    name = re.sub(r"\s+", "_", name)
    name = re.sub(r"[^A-Za-z0-9._-]", "", name)
    return name[:40] or fallback
