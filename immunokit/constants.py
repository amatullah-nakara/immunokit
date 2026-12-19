"""Constants, color palette, domain lengths, and UI option lists for ImmunoKit."""
import os

KDA, LONG_ORF = 0.110, 2400
GREEN, GREEN2, YEL = "#2f9e6b", "#6cc5a0", "#e8b923"
BLUE, LBLUE, PURPLE = "#2f6fed", "#7aa2f7", "#9b59d0"
AMBER, ORANGE, LORANGE, RED, TEAL = "#d98c1f", "#f0883e", "#f7c59f", "#d6453d", "#2aa7a0"
GRAY, LGRAY, SLATE = "#8a8d98", "#b8bac2", "#9aa3b5"
DARK, BROWN = "#333333", "#8d6e63"

VH, VL, VHH, CH1, CL, CH2, CH3 = 120, 108, 125, 103, 107, 110, 107

SAVE_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "saved_constructs.json")

CD3_OPTS = {
    "OKT3 / Muromonab": "CD3ε (OKT3)",
    "L2K-07 / Blinatumomab": "CD3ε (L2K-07)",
    "UCHT1 / Tebentafusp": "CD3ε (UCHT1)",
    "Teclistamab CD3 binder (SP34-derived)": "CD3ε (teclistamab)",
    "Visilizumab": "CD3ε (visilizumab)",
    "Otelixizumab": "CD3ε (otelixizumab)",
    "Custom…": None,
}
MODS = ["CAR", "T cell engager", "Antibody-based therapeutic"]
GENS = ["1st generation", "2nd generation", "3rd generation", "4th generation (TRUCKs)", "5th generation"]
GEN_LABELS = [f"{g} (single scFv)" for g in GENS]
NEW_TYPES = [
    "Tandem CAR (TanCAR)", "Inhibitory CAR (iCAR)", "Dual-targeting CARs",
    "Triple-targeting CARs", "Split / co-stimulatory CARs (AND-gate)", "SynNotch CAR",
]
CAR_TYPES = GEN_LABELS + NEW_TYPES
BINDERS = ["scFv (VH-linker-VL)", "scFv (VL-linker-VH)", "Nanobody (VHH)", "Autoantigen (CAAR)"]
SP = {"CD8α": 21, "IgK": 20, "GM-CSFRα": 22, "none": 0}
HINGE = {"CD8α": 45, "CD28": 39, "IgG4 (short, stabilized S228P)": 12, "IgG4 (short, WT)": 12, "none": 0}
TMS = {"CD8α": 24, "CD28": 27}

ISO = {
    "IgG1": dict(ch1=98, hinge=15, ch2=110, ch3=107),
    "IgG1 LALA-PG": dict(ch1=98, hinge=15, ch2=110, ch3=107),
    "IgG2": dict(ch1=98, hinge=12, ch2=109, ch3=107),
    "IgG4": dict(ch1=98, hinge=12, ch2=110, ch3=107),
    "IgG4 (S228P)": dict(ch1=98, hinge=12, ch2=110, ch3=107),
}
IGH = {k: v["hinge"] for k, v in ISO.items()}
ISO_NOTE = (
    "CH1, hinge, CH2 and CH3 (IgG1, IgG1 LALA-PG, IgG2, IgG4) and the light chain CL come from your sequence file. "
    "Your Fc hinge entries end with the first residues of CH2, which are used once, in CH2. "
    "IgG4 uses the WT hinge from your file; IgG4 (S228P) uses the stabilized one."
)
TCE_FMT = [
    "BiTE (tandem scFv)", "Half-life-extended BiTE (scFv-scFv-Fc)", "Tandem scFv (choose number of scFvs)",
    "DART (diabody)", "Tandem diabody (TandAb)", "Bispecific IgG (one arm CD3ε)", "Trispecific TCE",
]
ROLES = [
    "Target antigen (diseased/target cell)", "CD3ε (T cell)",
    "Costimulatory receptor on T cell (e.g., CD28, 4-1BB)", "Albumin (half-life extension)",
]
PAL = [
    (GREEN, GREEN2, "#1f7a52"), (ORANGE, LORANGE, "#c9692a"), (PURPLE, "#c9a6e8", "#6a4fb3"),
    (TEAL, "#8fd3cf", "#1d7d78"), (RED, "#eca3a0", "#9c2f29"), (AMBER, "#f0d29a", "#9a6a14"),
]
TRI_DESIGNS = [
    "IgG-like (Fab/scFv binders + heterodimeric Fc)", "Tandem scFv ×3",
    "Tandem scFv ×3 + Fc (half-life extended)", "Tandem VHH ×3 (nanobody-based)",
]
TRI_B = ["Second tumor antigen", "CD28 (costimulatory)", "4-1BB (costimulatory)", "CD2 (costimulatory)", "Albumin (half-life extension)"]
EXTRA_LOC = ["N-terminus of arm 2", "N-terminus of arm 1", "C-terminus of HC1 (after CH3)", "C-terminus of HC2 (after CH3)"]
AB_FMT = ["Full-length IgG (monoclonal)", "Bispecific IgG", "F(ab')2", "Fab fragment", "scFv", "Nanobody (VHH)", "scFv-Fc", "VHH-Fc"]
H_STAB, H_WT = "IgG4 (short, stabilized S228P)", "IgG4 (short, WT)"
