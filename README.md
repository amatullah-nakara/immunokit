# ImmunoKit

Design, visualize, and compare immunotherapy constructs (CARs, T cell engagers, and antibody-based therapeutics) in a local Streamlit app.

## Setup & Run

```bash
pip install -r requirements.txt
python app.py
```

Or directly with Streamlit:

```bash
streamlit run app.py
```

## Project Structure (15 files total)

- `app.py` — entry point / Streamlit launcher
- `requirements.txt` — Python dependencies
- `README.md` — setup and structure notes
- `immunokit/`
  - `__init__.py` — package export
  - `constants.py` — colors, domain lengths, and UI options
  - `sequences.py` — standard domain sequence library
  - `models.py` — polypeptide chain / domain builders (CAR, TCE, antibody)
  - `draw_utils.py` — matplotlib primitives and linear domain map
  - `draw_car.py` — membrane-embedded CAR and multi-receptor cartoons
  - `draw_antibody.py` — IgG, Fab, scFv, VHH, and bispecific/trispecific IgG renderers (linear C-terminal scFv)
  - `draw_tce.py` — tandem scFv/VHH, DART, TandAb, and bispecific IgG renderers
  - `developability.py` — sequence-based heuristic liability scan
  - `storage.py` — JSON save/load, comparison table rows, and HTML FASTA
  - `report_pdf.py` — multi-page PDF report generator
  - `ui.py` — Streamlit UI
