from __future__ import annotations

import os
import platform
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

from .fasta_utils import sanitize_seq_name

# Needleman–Wunsch uses ~O(n*m) memory. Above this product, prefer stretcher.
# ~8–9 kb × 8–9 kb is usually fine; ~15 kb × 15 kb often fails on typical machines.
NEEDLE_MAX_PRODUCT = 80_000_000

_OOM_EXIT_CODES = {9, -9, 137, 247}  # SIGKILL / common OOM wrappers


class EmbossNotFoundError(RuntimeError):
    pass


class EmbossRunError(RuntimeError):
    pass


@dataclass
class AlignmentResult:
    algorithm: str  # needle | water | stretcher
    stdout: str
    pair_text: str
    score: str | None
    identity: str | None
    similarity: str | None
    gaps: str | None
    command: list[str]
    note: str = ""
    requested_algorithm: str = ""


def _which(cmd: str) -> str | None:
    return shutil.which(cmd)


def detect_emboss_launcher(tool: str = "needle") -> list[str]:
    """
    Return argv prefix to run an EMBOSS tool.

    Prefers a native binary (Linux / WSL), otherwise `wsl <tool>` from Windows.
    """
    native = _which(tool)
    if native:
        return [native]

    if platform.system() == "Windows":
        wsl = _which("wsl") or _which("wsl.exe")
        if wsl:
            check = subprocess.run(
                [wsl, "bash", "-lc", f"command -v {tool}"],
                capture_output=True,
                text=True,
                timeout=30,
            )
            if check.returncode == 0 and check.stdout.strip():
                return [wsl, tool]

    raise EmbossNotFoundError(
        f"EMBOSS '{tool}' not found.\n"
        "This app expects Linux or WSL.\n"
        "In Ubuntu/WSL run: sudo apt update && sudo apt install -y emboss\n"
        "Then verify with: needle -version && water -version && stretcher -version\n"
        "Prefer launching Streamlit from inside WSL."
    )


def emboss_healthcheck() -> dict[str, str | bool]:
    info: dict[str, str | bool] = {
        "platform": platform.platform(),
        "needle_ok": False,
        "water_ok": False,
        "stretcher_ok": False,
        "needle_version": "",
        "water_version": "",
        "stretcher_version": "",
        "hint": "",
    }
    for tool, key_ok, key_ver in (
        ("needle", "needle_ok", "needle_version"),
        ("water", "water_ok", "water_version"),
        ("stretcher", "stretcher_ok", "stretcher_version"),
    ):
        try:
            cmd = detect_emboss_launcher(tool) + ["-version"]
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
            text = (proc.stdout or proc.stderr or "").strip()
            info[key_ver] = text.splitlines()[0] if text else ""
            info[key_ok] = proc.returncode == 0 or "EMBOSS" in text
        except Exception as exc:  # noqa: BLE001
            info[key_ver] = str(exc)
            info[key_ok] = False

    if not (info["needle_ok"] and info["water_ok"]):
        info["hint"] = (
            "Install EMBOSS in WSL/Linux (`sudo apt install emboss`) "
            "and run this app from WSL."
        )
    elif not info["stretcher_ok"]:
        info["hint"] = (
            "stretcher not found — long global alignments may fail. "
            "Reinstall EMBOSS to include stretcher."
        )
    return info


def needle_memory_product(len_a: int, len_b: int) -> int:
    return int(len_a) * int(len_b)


def should_use_stretcher_for_needle(len_a: int, len_b: int) -> bool:
    """True when needle is likely to exhaust memory for these lengths."""
    return needle_memory_product(len_a, len_b) > NEEDLE_MAX_PRODUCT


def stretcher_needed_note(len_a: int, len_b: int) -> str:
    product = needle_memory_product(len_a, len_b)
    return (
        f"Using **EMBOSS stretcher** instead of needle for this global alignment "
        f"(sequences are {len_a:,} × {len_b:,} bp; product {product:,} exceeds "
        f"the safe needle limit of {NEEDLE_MAX_PRODUCT:,}). "
        "Stretcher is a memory-efficient global aligner for long DNA."
    )


def _windows_to_wsl_path(path: Path) -> str:
    """
    Convert a Windows path to a WSL /mnt/<drive>/... path.

    Avoid calling `wsl wslpath` from PowerShell: backslashes in Windows
    paths are often stripped before they reach wsl.exe.
    """
    resolved = path.resolve()
    s = str(resolved)
    if len(s) >= 2 and s[1] == ":":
        drive = s[0].lower()
        rest = s[2:].replace("\\", "/").lstrip("/")
        return f"/mnt/{drive}/{rest}"
    return s.replace("\\", "/")


def _uses_wsl(launcher: list[str]) -> bool:
    if not launcher:
        return False
    return Path(launcher[0]).name.lower().startswith("wsl")


def _path_for_emboss(path: Path, launcher: list[str]) -> str:
    path = path.resolve()
    if _uses_wsl(launcher):
        return _windows_to_wsl_path(path)
    return str(path)


def _write_fasta(path: Path, header: str, sequence: str) -> None:
    name = sanitize_seq_name(header)
    seq = re.sub(r"[^ACGTacgtNn]", "", sequence).upper()
    wrapped = "\n".join(seq[i : i + 80] for i in range(0, len(seq), 80))
    path.write_text(f">{name}\n{wrapped}\n", encoding="utf-8")


def _parse_stats(text: str) -> dict[str, str | None]:
    def grab(pattern: str) -> str | None:
        m = re.search(pattern, text, flags=re.IGNORECASE)
        return m.group(1).strip() if m else None

    return {
        "score": grab(r"#\s*Score:\s*(.+)"),
        "identity": grab(r"#\s*Identity:\s*(.+)"),
        "similarity": grab(r"#\s*Similarity:\s*(.+)"),
        "gaps": grab(r"#\s*Gaps:\s*(.+)"),
    }


def _looks_like_oom(returncode: int, err: str) -> bool:
    if returncode in _OOM_EXIT_CODES:
        return True
    lower = (err or "").lower()
    markers = (
        "out of memory",
        "sequences too big",
        "too big",
        "ajmem",
        "assertion failed",
        "cannot allocate",
        "memory",
    )
    return any(m in lower for m in markers)


def _run_emboss_tool(
    seq_a: str,
    seq_b: str,
    name_a: str,
    name_b: str,
    algorithm: str,
    timeout: int,
) -> AlignmentResult:
    launcher = detect_emboss_launcher(algorithm)

    with tempfile.TemporaryDirectory(prefix="emboss_") as tmp:
        tmp_path = Path(tmp)
        fa = tmp_path / "a.fa"
        fb = tmp_path / "b.fa"
        out = tmp_path / "out.pair"
        _write_fasta(fa, name_a, seq_a)
        _write_fasta(fb, name_b, seq_b)

        a_arg = _path_for_emboss(fa, launcher)
        b_arg = _path_for_emboss(fb, launcher)
        out_arg = _path_for_emboss(out, launcher)

        cmd = launcher + [
            "-asequence",
            a_arg,
            "-bsequence",
            b_arg,
            "-outfile",
            out_arg,
            "-aformat",
            "pair",
            "-auto",
        ]

        env = os.environ.copy()
        proc = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=timeout,
            env=env,
        )
        if proc.returncode != 0:
            err = (proc.stderr or proc.stdout or "").strip()
            raise EmbossRunError(
                f"EMBOSS {algorithm} failed (exit {proc.returncode}).\n{err}"
            )

        if not out.exists():
            if _uses_wsl(launcher):
                cat = subprocess.run(
                    ["wsl", "cat", out_arg],
                    capture_output=True,
                    text=True,
                    timeout=60,
                )
                if cat.returncode != 0 or not cat.stdout:
                    raise EmbossRunError(
                        "EMBOSS finished but output file is missing.\n"
                        + (cat.stderr or "")
                    )
                pair_text = cat.stdout
            else:
                raise EmbossRunError("EMBOSS finished but output file is missing.")
        else:
            pair_text = out.read_text(encoding="utf-8", errors="replace")

    stats = _parse_stats(pair_text)
    return AlignmentResult(
        algorithm=algorithm,
        stdout=proc.stdout or "",
        pair_text=pair_text,
        score=stats["score"],
        identity=stats["identity"],
        similarity=stats["similarity"],
        gaps=stats["gaps"],
        command=cmd,
        requested_algorithm=algorithm,
    )


def run_pairwise(
    seq_a: str,
    seq_b: str,
    name_a: str = "seq1",
    name_b: str = "seq2",
    algorithm: str = "needle",
) -> AlignmentResult:
    """
    Run EMBOSS pairwise alignment and return pair-format text.

    For ``needle``, automatically switches to ``stretcher`` when sequences are
    too long for Needleman–Wunsch memory, and also falls back to stretcher if
    needle is killed / OOMs. ``water`` is unchanged.
    """
    requested = algorithm.lower().strip()
    if requested not in {"needle", "water", "stretcher"}:
        raise ValueError("algorithm must be 'needle', 'water', or 'stretcher'")

    len_a = len(re.sub(r"[^ACGTacgtNn]", "", seq_a))
    len_b = len(re.sub(r"[^ACGTacgtNn]", "", seq_b))

    tool = requested
    note = ""
    if requested == "needle" and should_use_stretcher_for_needle(len_a, len_b):
        tool = "stretcher"
        note = stretcher_needed_note(len_a, len_b)

    # Long stretcher jobs can take a while
    timeout = 1800 if tool == "stretcher" else 600

    try:
        result = _run_emboss_tool(seq_a, seq_b, name_a, name_b, tool, timeout)
    except EmbossRunError as exc:
        if requested == "needle" and tool == "needle":
            err_text = str(exc)
            code_m = re.search(r"exit (-?\d+)", err_text)
            code = int(code_m.group(1)) if code_m else 0
            if _looks_like_oom(code, err_text):
                note = (
                    "Needle failed (likely out of memory). "
                    "Retrying with **EMBOSS stretcher** (memory-efficient global aligner)."
                )
                result = _run_emboss_tool(
                    seq_a, seq_b, name_a, name_b, "stretcher", timeout=1800
                )
                result.note = note
                result.requested_algorithm = requested
                return result
        raise

    result.note = note
    result.requested_algorithm = requested
    return result
