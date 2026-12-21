# ImmunoKit

**Design, visualize and compare immunotherapy constructs on your own computer.**

ImmunoKit is a local [Streamlit](https://streamlit.io) app for planning CARs, T cell engagers and antibody-based
therapeutics. You answer a short series of questions, and ImmunoKit builds the construct domain by domain: it draws
it, fills in standard sequences, writes a colour-coded FASTA, flags sequence liabilities, lets you save and compare
designs, and exports everything as a PDF report.

Everything runs locally. Your sequences never leave your computer.

> **Scope:** ImmunoKit is a design and bookkeeping aid. Its figures are schematics, its developability scan is a
> sequence heuristic, and it does not predict how well a construct will perform. Verify every sequence against
> UniProt or your lab's validated constructs before cloning or ordering.

---

## Features

- **Three modalities, many formats.** CARs, T cell engagers and antibody-based therapeutics (full list below).
- **Question-driven builder.** Pick a modality, then a type, then answer only the questions that apply to it.
- **Per-scFv control.** Every scFv gets its own orientation (VH-VL or VL-VH) and its own linker, and every junction
  between scFvs gets a linker too. Linkers can be (GxS)y, Whitlow, or custom.
- **Two figures per construct.** A linear domain map and a structure view (CAR in the membrane, or a molecule
  schematic for engagers and antibodies), with explicit covalent links and the exact N-to-C order printed under each.
- **Built-in sequence library.** Signal peptides, hinges, transmembrane domains, costimulatory domains, CD3ζ, IgG
  constant regions, kappa and lambda CL, cytokines, transcription factors and six CD3ε binders are pre-filled.
  Anything not in the library is left blank for you to paste.
- **Colour-coded FASTA.** One record per chain (HC1, HC2, LC1, LC2, and so on), with each domain in its own colour.
- **Developability scan.** Motif and property flags (glycosylation sites, deamidation, isomerization, unpaired
  cysteines, hydrophobic stretches, pI, and more) for the sequences you provide.
- **Save and compare.** Save constructs locally and line them up in a comparison table.
- **One-click PDF report.** Summary, figures, coloured FASTA, raw sequence of every part, comparison and flags.

## What you can build

| Modality | Types |
|---|---|
| **CAR** | 1st to 5th generation (single scFv) · Tandem CAR (TanCAR, 2-5 scFvs) · Inhibitory CAR (iCAR) · Dual-targeting CARs · Triple-targeting CARs · Split / co-stimulatory CARs (AND-gate) · SynNotch CAR |
| **T cell engager** | BiTE · Half-life-extended BiTE · Tandem scFv (2-6 scFvs, optional Fc) · DART · Tandem diabody (TandAb) · Bispecific IgG (one arm CD3ε) · Trispecific TCE (IgG-like, tandem scFv ×3, tandem scFv ×3 + Fc, tandem VHH ×3) |
| **Antibody-based** | Full-length IgG · Bispecific IgG · F(ab')2 · Fab · scFv · Nanobody (VHH) · scFv-Fc · VHH-Fc |

Fc options: IgG1, IgG1 LALA-PG, IgG2, IgG4 and IgG4 (S228P). Light chains can be kappa or lambda.

## Quick start

**Requirements:** Python 3.9 or newer.

```bash
git clone https://github.com/amatullah-nakara/immunokit.git
cd immunokit
python3 -m pip install -r requirements.txt
python3 app.py
```

`python3 app.py` starts the app and opens it in your browser (usually at <http://localhost:8501>). Stop it with
`Ctrl+C` in the terminal.

You can also start it with Streamlit directly:

```bash
streamlit run app.py
```

### About Streamlit's first-run email prompt

The first time Streamlit runs on a computer it asks for an email address. That prompt appears *before* any app code
runs, so only `python3 app.py` can avoid it: it creates `~/.streamlit/credentials.toml` with an empty email (only if
the file does not already exist) and turns off Streamlit's usage statistics, then launches the app. If you start the
app with `streamlit run app.py` instead, you may see the prompt once. You can press Enter to skip it.

## How it works

1. **Choose a modality** (CAR, T cell engager, or antibody-based therapeutic).
2. **Choose a type** (for example "2nd generation", "BiTE" or "F(ab')2"). Nothing else is asked until you do.
3. **Answer the questions** that appear: targets, binders, scFv orientation and linkers, hinge, transmembrane
   domain, costimulatory domains, Fc isotype, kappa or lambda, and so on.
4. **Optionally edit lengths or paste sequences** for any domain in the "Edit domain lengths or paste sequences"
   section. Pasted sequences override the default length.
5. **Review the outputs** below the form, then save the construct, compare it with others, or download the PDF.

Read the full walkthrough in the **[user manual](MANUAL.md)**.

## Outputs

| Output | Details |
|---|---|
| Domain map | One row per chain with residue ranges and lengths. PNG and SVG download. |
| Structure view | CAR in the T-cell membrane, or a molecule schematic. PNG and SVG download. |
| Summary | Amino acids, approximate mass, ORF length (CARs) or chain count, plus a warning for ORFs that are long for viral packaging. |
| FASTA | One record per chain, colour-coded by domain, with domain boundaries. Plain-text copy and download. |
| Saved constructs and comparison | Save locally; compare size, domains and flag counts side by side. |
| Developability flags | High, Medium and Low flags with positions, plus per-chain pI, charge and mass. |
| PDF report | Everything above plus the raw sequence of every part of the construct. |

## Built-in sequence library

`immunokit/sequences.py` holds the standard sequences used to pre-fill domains:

- Signal peptides: CD8α, IgK, GM-CSFRα
- Hinges: CD8α, CD28, IgG4 short (WT and stabilized S228P)
- Transmembrane domains: CD8α, CD28
- Costimulatory domains: CD28, 4-1BB, OX40, ICOS
- CD3ζ, IL-2Rβ (YXXQ), and the inhibitory domains PD-1 and CTLA-4
- Cytokines for 4th-generation CARs: IL-12, IL-15, IL-18, IL-7, IL-21, IL-27
- SynNotch parts: Notch core, Gal4-VP64, tTA2
- IgG1, IgG1 LALA-PG, IgG2 and IgG4 CH1, hinge, CH2 and CH3; kappa and lambda CL
- CD3ε binders (VH and VL): OKT3, L2K-07, UCHT1, teclistamab (SP34-derived), visilizumab, otelixizumab
- The Whitlow linker

Binder sequences for your own targets (VH, VL, VHH, autoantigens) are always left blank for you to paste. To add or
change library entries, edit `immunokit/sequences.py` (see the manual, section 12).

## Project structure

```
immunokit/
├── app.py                  # entry point and launcher
├── requirements.txt
├── README.md
├── MANUAL.md               # full user manual
└── immunokit/
    ├── __init__.py
    ├── constants.py        # colours, default domain lengths, option lists
    ├── sequences.py        # standard sequence library
    ├── models.py           # builds chains and domains for each construct type
    ├── draw_utils.py       # drawing primitives and the linear domain map
    ├── draw_car.py         # CAR membrane views and multi-receptor views
    ├── draw_antibody.py    # IgG, Fab, F(ab')2, scFv, VHH and IgG-like schematics
    ├── draw_tce.py         # tandem scFv/VHH, DART and TandAb schematics
    ├── developability.py   # sequence-based liability scan
    ├── storage.py          # save/load, comparison rows, coloured FASTA
    ├── report_pdf.py       # PDF report builder
    └── ui.py               # the Streamlit interface
```

Saved constructs are written to `saved_constructs.json` in the project folder (not tracked by git; add it to
`.gitignore`).

## Scientific notes and limitations

- **Schematics, not structures.** Figures show domain order and connectivity, not 3D geometry.
- **Default lengths are placeholders** for domains without a sequence (for example VH 120, VL 108, VHH 125 and
  autoantigen 200 aa). Paste a sequence and the real length is used.
- **Mass** is estimated as 0.110 kDa per residue and excludes glycosylation. The developability table uses residue
  masses.
- **ORF warning** triggers above 2.4 kb of coding sequence, a rule of thumb for lentiviral or retroviral packaging.
- **Developability flags are heuristics.** CDRs are not annotated, so VH, VL and VHH are all treated as higher risk.
  There is no structure, no solvent exposure and no polyreactivity or immunogenicity prediction. A clean result does
  not mean a construct is developable. Sequences that come from the built-in library are counted in chain
  properties but are not scanned for liabilities.
- **Library sequences are provided as-is.** Verify them before use.
- **Downstream signaling is not simulated.** For 4th-generation CARs the cytokine cassette is a separate transgene;
  for 5th-generation CARs JAK-STAT signaling and TCR knock-out are drawn only for single-scFv CARs.

## Privacy

ImmunoKit's code makes no network requests. Sequences, saved constructs and reports stay on your machine. When you
start the app with `python3 app.py`, Streamlit's usage statistics are turned off.

## Troubleshooting

| Problem | Fix |
|---|---|
| `Streamlit is not installed for this Python` | `python3 -m pip install -r requirements.txt` (use the same `python3` you run the app with). |
| Browser does not open | Go to <http://localhost:8501> manually, or check the address printed in the terminal. |
| Port already in use | Close the other Streamlit session, or run `streamlit run app.py --server.port 8502`. |
| Deprecation warnings about `use_container_width` | Newer Streamlit versions deprecate this argument. Replace it with `width="stretch"` in `immunokit/ui.py`. |
| "Could not write the save file" | The project folder is read-only. Run the app from a folder you can write to. |

More in the [manual](MANUAL.md#14-troubleshooting-and-faq).

## Contributing

Issues and pull requests are welcome. When changing the sequence library, include the source of each sequence. When
adding a construct type, follow the existing pattern: a row builder in `models.py`, a renderer in one of the
`draw_*.py` files, and the questions in `ui.py`.
