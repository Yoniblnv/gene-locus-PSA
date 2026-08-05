# Gene Locus Pairwise Alignment

Streamlit app that automates the research workflow:

**UCSC gene locus fetch → optional up/downstream padding → EMBOSS pairwise alignment → genomic locate**

Short pitch: *Automated UCSC → EMBOSS gene-locus DNA alignment.*

---

## Features

- Fetch full gene loci from **UCSC hg38** (exons **and** introns; MANE / RefSeq Select preferred)
- Shared or per-gene **upstream / downstream** padding (genomic left / right)
- Import pasted FASTA instead of (or mixed with) UCSC fetch
- Local EMBOSS **needle** (global) or **water** (local)
- Auto-switch to **stretcher** for long global alignments (with an on-screen note)
- Optional **click start → end** locator: Needle index + fetch window → genomic coords + UCSC link
- Runs on **Windows + WSL EMBOSS** or fully under Linux/WSL

---

## Requirements

| Dependency | Notes |
| --- | --- |
| Python 3.10+ | Tested with 3.12 / 3.13 |
| Internet | UCSC MySQL + REST sequence API |
| EMBOSS | `needle`, `water`, `stretcher` on Linux or WSL |

EMBOSS is **not** available via conda on native Windows. Install it in WSL/Ubuntu (or run the whole app in Linux).

---

## 1. Install EMBOSS (WSL / Ubuntu)

```bash
sudo apt update
sudo apt install -y emboss
needle -version
water -version
stretcher -version
```

Quick check from Windows PowerShell:

```powershell
wsl needle -version
wsl water -version
wsl stretcher -version
```

---

## 2. Install Python dependencies

From the project root:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

Linux / WSL:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

---

## 3. Run the app

```powershell
streamlit run app.py
```

Or:

```powershell
.\run.ps1
```

Linux / WSL:

```bash
streamlit run app.py
# or: ./run.sh
```

Open the URL Streamlit prints (usually `http://localhost:8501`).

The sidebar should show **needle / water / stretcher** as OK.

---

## Usage (typical)

1. **Sequences** — choose two genes (e.g. `HLA-DQA1`, `HLA-DQA2`) or paste FASTA  
2. Set upstream/downstream padding (defaults = 0)  
3. **Load sequences**  
4. **Align** — pick needle or water → **Run alignment**  
5. Optionally enable **Locate selection** to map a subsequence to genomic coordinates  

---

## Project layout

```
app.py                          # Streamlit UI
requirements.txt
run.ps1 / run.sh                # Convenience launchers
README.md
LICENSE
.gitignore
src/
  ucsc.py                       # Gene lookup + sequence fetch
  emboss.py                     # needle / water / stretcher runner
  coords.py                     # Needle index → genome mapping
  pair_parse.py                 # Pair-format parser
  fasta_utils.py
  models.py
  alignment_component/          # Click start/end viewer (Streamlit component)
    frontend/index.html
scripts/
  smoke_test.py                 # Optional end-to-end check
```

---

## Smoke test (optional)

Needs network + working EMBOSS:

```powershell
python scripts\smoke_test.py
```

---

## Troubleshooting

| Issue | What to try |
| --- | --- |
| `needle` / `water` missing | Install EMBOSS in WSL; confirm `wsl needle -version` |
| `EMBOSS needle failed (exit 9)` | Sequences too long for needle — app should auto-use **stretcher**; reload if on an older build |
| Gene not found | Check symbol spelling; assembly is hg38; uses RefSeq Select / MANE when available |
| Preview FASTA ends with `…` | UI preview only (2000 chars); full sequence is used for align/download |
| Locate panel closes / odd UI state | Use the **Locate selection** toggle; clear cache via sidebar if widgets act stale |

---

## License

MIT — see [LICENSE](LICENSE).
