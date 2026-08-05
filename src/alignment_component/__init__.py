from __future__ import annotations

from pathlib import Path
from typing import Any

import streamlit.components.v1 as components

_FRONTEND = Path(__file__).parent / "frontend"

_alignment_click_viewer = components.declare_component(
    "alignment_click_viewer",
    path=str(_FRONTEND),
)


def alignment_click_viewer(
    payload: dict[str, Any],
    *,
    key: str | None = None,
    default: dict[str, Any] | None = None,
) -> dict[str, Any] | None:
    """
    Interactive pairwise alignment: click start base, then end base.

    Returns dict like:
      {"seq_slot": 1|2, "start": int, "end": int, "bases": str, "label": str}
    or None until a complete selection is made.
    """
    return _alignment_click_viewer(payload=payload, key=key, default=default)
