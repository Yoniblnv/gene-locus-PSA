from __future__ import annotations

import sys
from pathlib import Path

import streamlit as st
import streamlit.components.v1 as components

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.alignment_component import alignment_click_viewer  # noqa: E402
from src.coords import CoordinateMapError, map_needle_selection  # noqa: E402
from src.emboss import (  # noqa: E402
    EmbossNotFoundError,
    EmbossRunError,
    emboss_healthcheck,
    run_pairwise,
    should_use_stretcher_for_needle,
    stretcher_needed_note,
)
from src.fasta_utils import parse_fasta, sanitize_seq_name  # noqa: E402
from src.models import FetchedSequence  # noqa: E402
from src.pair_parse import blocks_to_payload, parse_pair_blocks  # noqa: E402
from src.ucsc import (  # noqa: E402
    DEFAULT_GENOME,
    GeneLookupError,
    SequenceFetchError,
    fetch_gene_sequence,
    lookup_gene,
    make_job_title,
    make_sequence_header,
)

st.set_page_config(
    page_title="Gene Locus PSA",
    page_icon="🧬",
    layout="wide",
)

st.title("Gene locus pairwise alignment")
st.caption(
    "Fetch full gene loci (exons + introns) from UCSC hg38, "
    "optionally pad left/right (upstream/downstream), then align with "
    "local EMBOSS needle or water. Designed to run on Linux / WSL."
)


def _init_state() -> None:
    defaults = {
        "seq1": None,
        "seq2": None,
        "alignment": None,
        "last_error": "",
    }
    for key, value in defaults.items():
        if key not in st.session_state:
            st.session_state[key] = value


def _install_cache_shortcut_guard() -> None:
    """
    Streamlit binds bare 'C' to Clear cache and does not expose remapping.
    Block lone C/c, and map Ctrl+Shift+C to the Clear cache menu item instead.
    """
    components.html(
        """
<script>
(() => {
  const doc = window.parent.document;
  if (doc.getElementById("gene-psa-cache-shortcut-guard")) return;
  const flag = doc.createElement("div");
  flag.id = "gene-psa-cache-shortcut-guard";
  flag.style.display = "none";
  doc.body.appendChild(flag);

  function isEditable(el) {
    if (!el) return false;
    const tag = (el.tagName || "").toLowerCase();
    return tag === "input" || tag === "textarea" || el.isContentEditable;
  }

  function clickClearCache() {
    const nodes = Array.from(
      doc.querySelectorAll('[role="menuitem"], button, span, li, a, p')
    );
    const item = nodes.find((el) =>
      /^\\s*clear cache\\s*$/i.test((el.textContent || "").trim())
    );
    if (item) {
      item.click();
      return true;
    }
    const menu =
      doc.querySelector("#MainMenu button") ||
      doc.querySelector('[data-testid="stMainMenuToolbarButton"]') ||
      doc.querySelector('[data-testid="stMainMenu"] button');
    if (menu) {
      menu.click();
      setTimeout(() => {
        const later = Array.from(
          doc.querySelectorAll('[role="menuitem"], button, span, li, a, p')
        ).find((el) =>
          /^\\s*clear cache\\s*$/i.test((el.textContent || "").trim())
        );
        if (later) later.click();
      }, 120);
      return true;
    }
    return false;
  }

  doc.addEventListener(
    "keydown",
    (e) => {
      if (isEditable(e.target)) return;
      const isC = e.key === "c" || e.key === "C";
      if (!isC) return;

      if (e.ctrlKey && e.shiftKey && !e.altKey && !e.metaKey) {
        clickClearCache();
        e.preventDefault();
        e.stopImmediatePropagation();
        return;
      }

      if (!e.ctrlKey && !e.metaKey && !e.altKey && !e.shiftKey) {
        e.preventDefault();
        e.stopImmediatePropagation();
      }
    },
    true
  );
})();
</script>
        """,
        height=0,
    )


_init_state()
_install_cache_shortcut_guard()


with st.sidebar:
    st.header("Environment")
    health = emboss_healthcheck()
    n_ok = bool(health["needle_ok"])
    w_ok = bool(health["water_ok"])
    s_ok = bool(health["stretcher_ok"])
    st.write(f"Platform: `{health['platform']}`")
    st.write(f"needle: {'OK — ' + str(health['needle_version']) if n_ok else 'missing'}")
    st.write(f"water: {'OK — ' + str(health['water_version']) if w_ok else 'missing'}")
    st.write(
        f"stretcher: {'OK — ' + str(health['stretcher_version']) if s_ok else 'missing'}"
    )
    if health["hint"]:
        st.warning(str(health["hint"]))
    if st.button("Clear cache", help="Also: Ctrl+Shift+C (bare C is disabled)"):
        st.cache_data.clear()
        st.cache_resource.clear()
        st.rerun()
    st.divider()
    st.markdown(
        "**Notes**\n"
        "- Transcript: MANE / RefSeq Select when available\n"
        "- Region: full transcription span (introns included)\n"
        "- Sequence: genomic + strand (raw UCSC coords)\n"
        "- Padding: upstream = left (lower coords), downstream = right "
        "(higher coords), independent of strand\n"
        "- Locate: click two bases in the alignment (or enter Needle indices)\n"
        "- Long global alignments auto-use stretcher (not needle) when needed"
    )


tab_fetch, tab_align, tab_help = st.tabs(
    ["1 · Sequences", "2 · Align", "Help"]
)


def _render_locate_result(mapped) -> None:
    left, mid, right = mapped.highlight_in_context
    info = st.columns(3)
    info[0].metric("Gene", mapped.gene_label)
    info[1].metric("Exact position", mapped.position_str)
    info[2].metric("With pad", mapped.buffered_position_str)

    if mapped.locus:
        st.write(
            f"`{mapped.locus.transcript_id}` · strand `{mapped.locus.strand}` · "
            f"fetch window `{mapped.chrom}:{mapped.fetched.start_0 + 1:,}"
            f"-{mapped.fetched.end_0:,}` · "
            f"needle {mapped.needle_start_1}–{mapped.needle_end_1} → "
            f"`{mapped.selected_seq}`"
        )
    else:
        st.write(
            f"Needle {mapped.needle_start_1}–{mapped.needle_end_1} → "
            f"`{mapped.selected_seq}`"
        )

    st.markdown(
        f'<div style="font-family: monospace; font-size: 1.05rem; '
        f'word-break: break-all; line-height: 1.6;">'
        f'<span style="color:#666;">{left}</span>'
        f'<span style="background:#ffe08a; font-weight:700; '
        f'border-bottom:2px solid #c0392b;">{mid}</span>'
        f'<span style="color:#666;">{right}</span>'
        f"</div>",
        unsafe_allow_html=True,
    )
    st.markdown(
        f"**Genomic coordinate:** `{mapped.position_str}`  \n"
        f"**Buffered view:** `{mapped.buffered_position_str}`  \n"
        f"[Open buffered region in UCSC]({mapped.ucsc_url})"
    )


def _apply_click_selection(
    selection: dict,
    seq1: FetchedSequence,
    seq2: FetchedSequence,
    pad_bp: int,
) -> None:
    slot = int(selection.get("seq_slot", 0))
    chosen = seq1 if slot == 1 else seq2 if slot == 2 else None
    if chosen is None:
        st.error("Could not determine which sequence was clicked.")
        return
    try:
        mapped = map_needle_selection(
            chosen,
            needle_start_1=int(selection["start"]),
            needle_end_1=int(selection["end"]),
            pad_bp=pad_bp,
        )
        st.session_state["locate_result"] = mapped
        st.session_state["click_locate"] = selection
    except CoordinateMapError as exc:
        st.session_state["locate_result"] = None
        st.error(str(exc))


def _render_seq_card(label: str, fetched: FetchedSequence | None) -> None:
    if fetched is None:
        st.info(f"{label}: not loaded yet.")
        return
    locus = fetched.locus
    st.subheader(label)
    cols = st.columns(4)
    cols[0].metric("Length (bp)", f"{fetched.length:,}")
    cols[1].metric("Chrom", fetched.chrom)
    cols[2].metric("Start (1-based)", f"{fetched.start_0 + 1:,}")
    cols[3].metric("End (1-based)", f"{fetched.end_0:,}")
    if locus:
        st.write(
            f"**{locus.symbol}** · `{locus.transcript_id}` · "
            f"strand `{locus.strand}` · {locus.exon_count} exons · "
            f"source: {locus.source_table}"
        )
        st.code(
            f"{fetched.genome} {fetched.chrom}:{fetched.start_0 + 1}-{fetched.end_0}"
            + (f"  ({fetched.note})" if fetched.note else ""),
            language="text",
        )
    st.download_button(
        f"Download {label} FASTA",
        data=fetched.fasta,
        file_name=f"{sanitize_seq_name(fetched.header)}.fa",
        mime="text/plain",
        key=f"dl_{label}",
    )
    with st.expander(f"Preview {label}"):
        st.code(fetched.fasta[:2000] + ("…" if len(fetched.fasta) > 2000 else ""))


with tab_fetch:
    st.subheader("Sequence sources")
    genome = st.selectbox("Genome assembly", options=[DEFAULT_GENOME], index=0)

    mode = st.radio(
        "How many sequences?",
        options=["Two genes (pairwise)", "One gene only"],
        horizontal=True,
    )
    two_seqs = mode.startswith("Two")

    c1, c2 = st.columns(2)
    with c1:
        st.markdown("**Sequence 1**")
        src1 = st.radio(
            "Source 1",
            ["Fetch from UCSC", "Import / paste"],
            key="src1",
            horizontal=True,
        )
        gene1 = st.text_input("Gene symbol 1", value="HLA-DQA1", key="gene1")
        paste1 = st.text_area(
            "FASTA / DNA 1",
            height=140,
            key="paste1",
            disabled=src1 != "Import / paste",
            placeholder=">name\nACGT...",
        )
    with c2:
        st.markdown("**Sequence 2**")
        src2 = st.radio(
            "Source 2",
            ["Fetch from UCSC", "Import / paste"],
            key="src2",
            horizontal=True,
            disabled=not two_seqs,
        )
        gene2 = st.text_input(
            "Gene symbol 2",
            value="HLA-DQA2",
            key="gene2",
            disabled=not two_seqs,
        )
        paste2 = st.text_area(
            "FASTA / DNA 2",
            height=140,
            key="paste2",
            disabled=(not two_seqs) or src2 != "Import / paste",
            placeholder=">name\nACGT...",
        )

    st.divider()
    st.subheader("Extra bases (genomic left / right)")

    need_ucsc = src1 == "Fetch from UCSC" or (
        two_seqs and src2 == "Fetch from UCSC"
    )
    shared = st.toggle(
        "Apply the same upstream/downstream settings to both genes",
        value=True,
        disabled=not (two_seqs and need_ucsc),
        help=(
            "When on, both UCSC fetches use identical padding. "
            "Upstream = left (lower coords), downstream = right (higher coords)."
        ),
    )

    if shared or not two_seqs:
        pc1, pc2 = st.columns(2)
        up_shared = pc1.number_input(
            "Upstream / left (bp)",
            min_value=0,
            value=0,
            step=50,
            key="up_shared",
            help="Extend toward lower genomic coordinates (browser left).",
        )
        down_shared = pc2.number_input(
            "Downstream / right (bp)",
            min_value=0,
            value=0,
            step=50,
            key="down_shared",
            help="Extend toward higher genomic coordinates (browser right).",
        )
        up1 = up2 = int(up_shared)
        down1 = down2 = int(down_shared)
    else:
        left, right = st.columns(2)
        with left:
            st.caption("Sequence 1 padding")
            up1 = int(
                st.number_input(
                    "Upstream / left (bp)",
                    min_value=0,
                    value=0,
                    key="up1",
                    help="Extend toward lower genomic coordinates.",
                )
            )
            down1 = int(
                st.number_input(
                    "Downstream / right (bp)",
                    min_value=0,
                    value=0,
                    key="down1",
                    help="Extend toward higher genomic coordinates.",
                )
            )
        with right:
            st.caption("Sequence 2 padding")
            up2 = int(
                st.number_input(
                    "Upstream / left (bp)",
                    min_value=0,
                    value=0,
                    key="up2",
                    help="Extend toward lower genomic coordinates.",
                )
            )
            down2 = int(
                st.number_input(
                    "Downstream / right (bp)",
                    min_value=0,
                    value=0,
                    key="down2",
                    help="Extend toward higher genomic coordinates.",
                )
            )

    # Preview planned windows for UCSC genes
    if need_ucsc:
        st.markdown("**Planned genomic windows**")
        preview_cols = st.columns(2 if two_seqs else 1)
        targets = [(gene1, up1, down1, preview_cols[0])]
        if two_seqs:
            targets.append((gene2, up2, down2, preview_cols[1]))
        for symbol, up, down, col in targets:
            with col:
                if not symbol.strip():
                    st.write("Enter a gene symbol to preview.")
                    continue
                try:
                    locus = lookup_gene(symbol.strip(), genome=genome)
                    start_0, end_0 = locus.padded_window(up, down)
                    st.success(
                        f"{locus.symbol} `{locus.transcript_id}`\n\n"
                        f"Gene: `{locus.chrom}:{locus.display_start:,}-{locus.display_end:,}` "
                        f"({locus.strand}, {locus.length_bp:,} bp, {locus.exon_count} exons)\n\n"
                        f"Fetch: `{locus.chrom}:{start_0 + 1:,}-{end_0:,}` "
                        f"({end_0 - start_0:,} bp) · {locus.source_table}"
                    )
                except GeneLookupError as exc:
                    st.error(str(exc))
                except Exception as exc:  # noqa: BLE001
                    st.error(f"Lookup failed (network/UCSC?): {exc}")

    if st.button("Load sequences", type="primary"):
        st.session_state.alignment = None
        st.session_state.last_error = ""
        try:
            # Sequence 1
            if src1 == "Fetch from UCSC":
                seq1 = fetch_gene_sequence(
                    gene1.strip(),
                    upstream=up1,
                    downstream=down1,
                    genome=genome,
                )
            else:
                records = parse_fasta(paste1)
                if not records:
                    raise ValueError("Sequence 1 paste/import is empty or invalid.")
                rec = records[0]
                seq1 = FetchedSequence(
                    header=rec.header,
                    sequence=rec.sequence,
                    locus=None,
                    chrom="import",
                    start_0=0,
                    end_0=len(rec.sequence),
                    genome="import",
                )

            seq2 = None
            if two_seqs:
                if src2 == "Fetch from UCSC":
                    seq2 = fetch_gene_sequence(
                        gene2.strip(),
                        upstream=up2,
                        downstream=down2,
                        genome=genome,
                    )
                else:
                    records = parse_fasta(paste2)
                    if not records:
                        raise ValueError(
                            "Sequence 2 paste/import is empty or invalid."
                        )
                    rec = records[0]
                    seq2 = FetchedSequence(
                        header=rec.header,
                        sequence=rec.sequence,
                        locus=None,
                        chrom="import",
                        start_0=0,
                        end_0=len(rec.sequence),
                        genome="import",
                    )

            st.session_state.seq1 = seq1
            st.session_state.seq2 = seq2
            st.success("Sequences loaded.")
        except (GeneLookupError, SequenceFetchError, ValueError) as exc:
            st.session_state.last_error = str(exc)
            st.error(str(exc))
        except Exception as exc:  # noqa: BLE001
            st.session_state.last_error = str(exc)
            st.error(f"Unexpected error: {exc}")

    st.divider()
    _render_seq_card("Sequence 1", st.session_state.seq1)
    if two_seqs or st.session_state.seq2 is not None:
        _render_seq_card("Sequence 2", st.session_state.seq2)


with tab_align:
    st.subheader("Pairwise Sequence Alignment")
    seq1: FetchedSequence | None = st.session_state.seq1
    seq2: FetchedSequence | None = st.session_state.seq2

    if seq1 is None or seq2 is None:
        st.info("Load two sequences in the Sequences tab first.")
    else:
        algo = st.selectbox(
            "Algorithm",
            options=[
                "needle — global (EMBOSS Needle)",
                "water — local (EMBOSS Water)",
                "none — skip alignment / export only",
            ],
            index=0,
        )
        default_title = make_job_title(
            [
                sanitize_seq_name(seq1.header),
                sanitize_seq_name(seq2.header),
            ],
            upstream=0,
            downstream=0,
        )
        # Prefer richer title if headers already encode padding
        title = st.text_input("Job title", value=f"{seq1.header}_vs_{seq2.header}")

        # Warn before run when needle would auto-switch
        if algo.startswith("needle") and should_use_stretcher_for_needle(
            len(seq1.sequence), len(seq2.sequence)
        ):
            st.info(stretcher_needed_note(len(seq1.sequence), len(seq2.sequence)))

        run_cols = st.columns([1, 1, 2])
        with run_cols[0]:
            do_run = st.button("Run alignment", type="primary", disabled=algo.startswith("none"))
        with run_cols[1]:
            both_fasta = seq1.fasta + "\n" + seq2.fasta
            st.download_button(
                "Download both FASTAs",
                data=both_fasta,
                file_name=f"{sanitize_seq_name(title)}.fa",
                mime="text/plain",
            )

        if do_run:
            tool = "needle" if algo.startswith("needle") else "water"
            try:
                will_stretch = tool == "needle" and should_use_stretcher_for_needle(
                    len(seq1.sequence), len(seq2.sequence)
                )
                spin_label = (
                    "Running EMBOSS stretcher (auto for long sequences)…"
                    if will_stretch
                    else f"Running EMBOSS {tool}…"
                )
                with st.spinner(spin_label):
                    result = run_pairwise(
                        seq_a=seq1.sequence,
                        seq_b=seq2.sequence,
                        name_a=seq1.header,
                        name_b=seq2.header,
                        algorithm=tool,
                    )
                st.session_state.alignment = result
                if result.note:
                    st.info(result.note)
                st.success(f"{result.algorithm} finished.")
            except (EmbossNotFoundError, EmbossRunError) as exc:
                st.error(str(exc))
            except Exception as exc:  # noqa: BLE001
                st.error(f"Alignment failed: {exc}")

        result = st.session_state.alignment
        if result is not None:
            m1, m2, m3, m4 = st.columns(4)
            m1.metric("Algorithm", result.algorithm)
            m2.metric("Identity", result.identity or "—")
            m3.metric("Gaps", result.gaps or "—")
            m4.metric("Score", result.score or "—")
            if result.note:
                st.info(result.note)
            if result.similarity:
                st.caption(f"Similarity: {result.similarity}")

            st.markdown("**Pairwise alignment**")
            st.code(result.pair_text, language="text")
            st.download_button(
                "Download alignment (.txt)",
                data=result.pair_text,
                file_name=f"{sanitize_seq_name(title)}_{result.algorithm}.txt",
                mime="text/plain",
                key="dl_aln_raw",
            )

            show_locate = st.toggle(
                "Locate selection (optional)",
                value=False,
                key="locate_toggle",
                help="Map Needle positions to genomic coordinates via click start/end.",
            )
            if show_locate:
                st.caption(
                    "Blue = sequence 1, green = sequence 2. Click start then end "
                    "on the same gene (any sub-range). Gaps are not clickable."
                )
                pad = st.number_input(
                    "Pad around selection (bp)",
                    min_value=0,
                    value=5,
                    step=1,
                    key="locate_pad",
                    help="Bases of context left/right of the selected range.",
                )

                blocks = parse_pair_blocks(result.pair_text)
                if not blocks:
                    st.warning(
                        "Could not parse alignment blocks for the click viewer. "
                        "Use manual locate below."
                    )
                else:
                    payload = blocks_to_payload(blocks, seq1.header, seq2.header)
                    payload["selection"] = st.session_state.get("click_locate")
                    click_sel = alignment_click_viewer(
                        payload,
                        key=f"aln_click_{result.algorithm}_{len(result.pair_text)}",
                        default=None,
                    )
                    if (
                        click_sel
                        and isinstance(click_sel, dict)
                        and "start" in click_sel
                    ):
                        sig = (
                            int(click_sel["seq_slot"]),
                            int(click_sel["start"]),
                            int(click_sel["end"]),
                            int(pad),
                        )
                        if st.session_state.get("locate_sig") != sig:
                            _apply_click_selection(click_sel, seq1, seq2, int(pad))
                            st.session_state["locate_sig"] = sig

                mapped = st.session_state.get("locate_result")
                if mapped is not None:
                    st.markdown("**Located selection**")
                    _render_locate_result(mapped)

                with st.expander("Manual locate (fallback)"):
                    st.caption(
                        "Type Needle 1-based start/end from the pair output if needed."
                    )
                    gene_options = {
                        f"Sequence 1 — {seq1.header}": seq1,
                        f"Sequence 2 — {seq2.header}": seq2,
                    }
                    loc_cols = st.columns([2, 1, 1])
                    with loc_cols[0]:
                        which = st.selectbox(
                            "Which gene / row?",
                            options=list(gene_options.keys()),
                            key="locate_which",
                        )
                    with loc_cols[1]:
                        n_start = st.number_input(
                            "Needle start",
                            min_value=1,
                            value=1,
                            step=1,
                            key="locate_start",
                        )
                    with loc_cols[2]:
                        n_end = st.number_input(
                            "Needle end",
                            min_value=1,
                            value=1,
                            step=1,
                            key="locate_end",
                        )
                    if st.button("Map to genome", type="primary", key="locate_btn"):
                        chosen = gene_options[which]
                        try:
                            mapped_manual = map_needle_selection(
                                chosen,
                                needle_start_1=int(n_start),
                                needle_end_1=int(n_end),
                                pad_bp=int(pad),
                            )
                            st.session_state["locate_result"] = mapped_manual
                            st.session_state["click_locate"] = {
                                "seq_slot": 1 if chosen is seq1 else 2,
                                "start": int(n_start),
                                "end": int(n_end),
                                "bases": mapped_manual.selected_seq,
                                "label": chosen.header,
                            }
                            st.session_state["locate_sig"] = (
                                st.session_state["click_locate"]["seq_slot"],
                                int(n_start),
                                int(n_end),
                                int(pad),
                            )
                        except CoordinateMapError as exc:
                            st.error(str(exc))


with tab_help:
    st.markdown(
        f"""
### What this app does
1. Resolves gene symbols on **{DEFAULT_GENOME}** to a **MANE / RefSeq Select** transcript when possible.
2. Takes the **full transcription locus** (`txStart`–`txEnd`): all exons **and** introns — not CDS-only.
3. Adds optional **upstream (left / lower coords)** and **downstream (right / higher coords)** bases — independent of strand.
4. Downloads **genomic + strand** DNA from the UCSC REST API (no reverse-complement by default).
5. Aligns two sequences with local **EMBOSS needle** (global) or **water** (local).
   For long global jobs, **stretcher** is used automatically instead of needle (with a note).
6. **Locate selection (optional):** turn on the toggle under the alignment to click
   start/end bases (or enter Needle indices) and map to genomic coordinates.

### Locate formula
For a UCSC-fetched window starting at 1-based coordinate `S` (stored as `start_0 = S-1`):

`genomic_coordinate = S + needle_position - 1 = start_0 + needle_position`

### Keyboard
- Bare **C** (Streamlit clear-cache) is blocked in this app.
- Use **Ctrl+Shift+C**, or the sidebar **Clear cache** button.

### Runtime requirement
EMBOSS is **not** available via conda on native Windows. Run this app on **Linux or WSL**:

```bash
sudo apt update && sudo apt install -y emboss
needle -version
cd /mnt/c/Users/yonib/Desktop/Research/duplication_polyA-T_project
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
streamlit run app.py
```

### Example
Compare **HLA-DQA1** vs **HLA-DQA2**, then run **needle**. Enable **Locate selection** only if you need genomic coordinates for a subsequence.
"""
    )
