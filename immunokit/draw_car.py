"""Membrane-embedded CAR and multi-receptor schematic renderers."""
import textwrap

import numpy as np
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle, RegularPolygon

from .constants import (
    BLUE, BROWN, DARK, GENS, GRAY, GREEN, HINGE, LGRAY, ORANGE, PURPLE, RED, TEAL, YEL,
)
from .draw_tce import chain_stack
from .draw_utils import canvas, dna, lbl, membrane, order_caption, pill, scfv_vertical
from .models import car_rows, design_rows

def car_cartoon(c):
    g, cx, m0, m1 = c["gen"], 4.6, 4.0, 5.4
    fig, ax = canvas()
    ax.add_patch(Rectangle((0, 0), 12, m0, fc="#f6efe0", ec="none", zorder=0))
    membrane(ax, m0, m1)
    for y, t in ((8.9, "EXTRACELLULAR\nDOMAIN"), (4.7, "TRANSMEMBRANE\nDOMAIN"), (1.8, "INTRACELLULAR\nDOMAIN")):
        lbl(ax, 0.15, y, t, fs=6.5, color="#777")
    b = c["binder"]
    ct_pt = (cx, 6.7)
    if b.startswith("scFv"):
        first, second = (("VH", GREEN), ("VL", YEL)) if "VH-linker-VL" in b else (("VL", YEL), ("VH", GREEN))
        _, ct_pt = scfv_vertical(ax, cx, 6.7, 1.7, first, second)
        lbl(ax, cx - 1.05, 7.6, "scFv", "right")
        lbl(ax, cx, 9.0, f"linker ({first[0]}–{second[0]})", "center", 7, style="italic")
    elif b.startswith("Nano"):
        pill(ax, cx - 0.3, 6.7, 0.6, 1.7, GREEN, "VHH")
        lbl(ax, cx - 0.5, 7.6, "nanobody", "right")
    else:
        ax.add_patch(RegularPolygon((cx, 7.6), 6, radius=0.85, fc=YEL, ec="none", zorder=3))
        lbl(ax, cx, 7.6, "Ag", "center", fontweight="bold")
        lbl(ax, cx - 1.0, 7.6, "autoantigen", "right")
    hn = HINGE[c["hinge"]]
    ax.plot([ct_pt[0], cx], [ct_pt[1], 6.45], color="#555", lw=1.4, zorder=3)
    ys = np.linspace(6.45, m1 + 0.1, 50)
    ax.plot(cx + (0.1 if hn else 0) * np.sin(np.linspace(0, 5 * np.pi, 50)), ys, color="#555", lw=1.4, zorder=3)
    if hn > 100:
        pill(ax, cx - 0.45, 5.85, 0.9, 0.6, LGRAY, "CH2-3", 6)
    lbl(ax, cx - 0.55, 6.1, "hinge" if hn else "(no hinge)", "right")
    pill(ax, cx - 0.3, m0 - 0.1, 0.6, m1 - m0 + 0.3, PURPLE)
    lbl(ax, cx + 0.45, 4.7, f"{c['tm']} TM", fs=7, color="#555")
    items = []
    if c.get("cs1"):
        items.append((c["cs1"], RED, 0.9, "costimulatory\ndomain" + (" I" if g == 3 else ""), False))
    if c.get("cs2"):
        items.append((c["cs2"], TEAL, 0.9, "costimulatory\ndomain II", False))
    if g == 4:
        items.append(("Inducer", GRAY, 0.9, f"cytokine inducer\n({c['cytokine']}, NFAT)", True))
    if g == 5:
        items.append(("IL-2Rβ", ORANGE, 0.9, "cytokine receptor\ndomain", False))
    items.append(("CD3ζ", BLUE, 1.1, "signalling\ndomain", False))
    y, ymid = m0 - 0.12, {}
    for name, col, h, desc, circ in items:
        y -= h
        if circ:
            ax.add_patch(Circle((cx, y + h / 2), 0.42, fc=col, ec="none", zorder=3))
        else:
            pill(ax, cx - 0.3, y, 0.6, h, col)
        lbl(ax, cx - 0.55, y + h / 2, name, "right", 9, fontweight="bold")
        lbl(ax, cx + 0.55, y + h / 2, desc, fs=7.5, style="italic", color="#555")
        ymid[name] = y + h / 2
        ax.plot([cx, cx], [y, y - 0.1], color="#555", lw=1.5, zorder=2)
        y -= 0.1
    if g == 4:
        gy = ymid["Inducer"]
        dna(ax, 6.0, 10.6, 0.9)
        pill(ax, 6.4, 0.65, 0.9, 0.5, GRAY, "NFAT", 6.5)
        pill(ax, 8.4, 0.65, 1.2, 0.5, TEAL, c["cytokine"], 7)
        ax.annotate("", xy=(6.85, 1.2), xytext=(cx + 2.1, gy - 0.1),
                    arrowprops=dict(arrowstyle="-|>", color="#555", connectionstyle="arc3,rad=-0.3"), zorder=5)
        lbl(ax, 9.0, 0.2, f"{c['cytokine']} production", "center", 7.5, style="italic")
        ax.annotate("", xy=(9.0, 7.7), xytext=(9.0, 1.3), arrowprops=dict(arrowstyle="-|>", color=TEAL, lw=2.5), zorder=5)
        rng = np.random.default_rng(1)
        ax.scatter(rng.uniform(8.2, 10.3, 22), rng.uniform(6.0, 9.0, 22), s=14, c=TEAL, zorder=4)
        lbl(ax, 10.45, 7.9, "cytokines", fs=8, style="italic", color=TEAL)
    if g == 5:
        jx, jy = cx + 2.4, ymid["IL-2Rβ"]
        ax.add_patch(Circle((jx, jy), 0.3, fc="#3aa65a", ec="none", zorder=3))
        lbl(ax, jx, jy + 0.55, "JAK", "center", 8)
        for dy in (0.4, -0.4):
            ax.add_patch(Circle((jx + 1.0, jy + dy), 0.2, fc=RED, ec="none", zorder=3))
        lbl(ax, jx + 1.4, jy, c["stat"], fs=8, color=RED)
        dna(ax, 6.2, 9.6, 0.9)
        ax.annotate("", xy=(8.0, 1.2), xytext=(jx + 1.0, jy - 0.7), arrowprops=dict(arrowstyle="-|>", color="#555"), zorder=5)
        lbl(ax, 7.9, 0.35, "target gene expression", "center", 7.5, style="italic")
        pill(ax, 10.45, m0 - 0.1, 0.38, 3.0, "#1d6f8a")
        pill(ax, 10.95, m0 - 0.1, 0.38, 3.0, "#2a8fb0")
        lbl(ax, 10.9, 7.4, "TCRαβ", "center", 8, style="italic")
        if c["tcr_ko"]:
            for xs, ys2 in (([10.2, 11.6], [6.9, 4.4]), ([10.2, 11.6], [4.4, 6.9])):
                ax.plot(xs, ys2, color=RED, lw=3, zorder=6)
            ax.plot([10.9, 10.9], [3.6, 1.7], color=RED, lw=2.5, zorder=6)
            ax.plot([10.5, 11.3], [1.7, 1.7], color=RED, lw=2.5, zorder=6)
            lbl(ax, 10.9, 1.3, "TRAC\ninactivation", "center", 7.5, color=RED)
    ax.set_title(f"{GENS[g - 1]} CAR" + (f" targeting {c['target']}" if c["target"] else ""), loc="left", fontsize=11)
    order_caption(ax, car_rows(c))
    return fig



def draw_receptor(ax, x, rec, m0=4.0, m1=5.4):
    """One receptor in the membrane: binder(s) on top, hinge/Notch core, TM, intracellular modules. Returns layout info."""
    notch = rec.get("notch")
    pill(ax, x - 0.3, m0 - 0.1, 0.6, m1 - m0 + 0.3, PURPLE)
    if notch:
        pill(ax, x - 0.3, m1 + 0.25, 0.6, 1.0, "#7d3c98", "NRR", 6.5)
        for yy, tx in ((m1 + 0.2, "S2"), (m0 + 0.6, "S3")):
            ax.plot([x - 0.55, x + 0.55], [yy, yy], color=RED, lw=1.4, ls="--", zorder=6)
            lbl(ax, x + 0.6, yy, tx, fs=6.5, color=RED)
        ystart = m1 + 1.35
        ax.plot([x, x], [m1 + 1.25, ystart], color="#555", lw=1.4, zorder=3)
    else:
        hn = HINGE.get(rec["hinge"], 0)
        ystart = m1 + 1.0
        t = np.linspace(0, 1, 40)
        ax.plot(x + (0.1 if hn else 0) * np.sin(t * 5 * np.pi), (m1 + 0.1) + (ystart - m1 - 0.1) * t, color="#555", lw=1.4, zorder=3)
        if hn > 100:
            pill(ax, x - 0.45, m1 + 0.3, 0.9, 0.55, LGRAY, "CH2-3", 6)
        lbl(ax, x - 0.2, m1 + 0.55, "hinge" if hn else "", "right", 6.5, color="#555")
        lbl(ax, x + 0.45, 4.7, f"{rec['tm']} TM", fs=6.5, color="#555")
    top = ystart + 0.5
    b0 = rec["binders"][0]
    if b0["kind"] == "Ag":
        ax.add_patch(RegularPolygon((x, ystart + 0.85), 6, radius=0.7, fc=b0["c1"], ec="none", zorder=3))
        lbl(ax, x, ystart + 0.85, "Ag", "center", 8, fontweight="bold")
        lbl(ax, x + 0.85, ystart + 0.85, f"autoantigen: {b0['name']}", fs=7.5)
        top = ystart + 1.8
    else:
        units = [dict(name=b["name"], fmt=b["kind"], c1=b["c1"], c2=b["c2"], vf=b["vf"]) for b in rec["binders"]]
        Us = chain_stack(ax, (x, ystart), (0, 1), 1, units, True)
        ax.plot([Us[-1]["ct"][0], x], [Us[-1]["ct"][1], ystart], color="#555", lw=1.4, zorder=3)
        for U, b in zip(Us, rec["binders"]):
            lbl(ax, x + 0.95, U["ctr"][1], f"{b['kind']}: {b['name']}", fs=7.5)
        top = Us[0]["end"][1] + 0.5
    y, ymid, ncs = m0 - 0.12, {}, 0
    for kind, nm in rec["intra"]:
        h = 1.0 if kind in ("z", "tf") else 0.85
        y -= h
        if kind == "inducer":
            ax.add_patch(Circle((x, y + h / 2), 0.4, fc=GRAY, ec="none", zorder=3))
            txt = f"cytokine inducer ({nm})"
        else:
            col = {"cs": RED if ncs == 0 else TEAL, "il2rb": ORANGE, "z": BLUE, "inh": DARK, "tf": BROWN}[kind]
            ncs += kind == "cs"
            pill(ax, x - 0.3, y, 0.6, h, col)
            txt = {"cs": nm, "il2rb": "IL-2Rβ", "z": "CD3ζ", "inh": f"{nm} (inhibitory)", "tf": f"{nm} (transcription factor)"}[kind]
        lbl(ax, x + 0.5, y + h / 2, txt, fs=7.5, fontweight="bold")
        ymid[kind] = y + h / 2
        ax.plot([x, x], [y, y - 0.1], color="#555", lw=1.5, zorder=2)
        y -= 0.1
    return dict(top=top, bottom=y, ymid=ymid)


def receptors_cartoon(c):
    import textwrap
    recs, ct = c["recs"], c["ctype"]
    xs = [2.8, 9.2] if ct == "sn" else {1: [6.0], 2: [3.8, 8.2], 3: [2.6, 6.0, 9.4]}[len(recs)]
    def need(r):
        if r["binders"][0]["kind"] == "Ag":
            return 8
        ext = sum(1.4 if b["kind"] == "VHH" else (1.75 if i == 0 else 2.6) for i, b in enumerate(r["binders"]))
        return (7.0 if r.get("notch") else 6.4) + ext + 1.8
    H, m0, m1 = max(12, int(np.ceil(max(need(r) for r in recs)))), 4.0, 5.4
    fig, ax = canvas((10.5, 9.4 * H / 12), H)
    ax.add_patch(Rectangle((0, 0), 12, m0, fc="#f6efe0", ec="none", zorder=0))
    membrane(ax, m0, m1)
    for y, t in ((8.3, "EXTRACELLULAR\nDOMAIN"), (4.7, "TRANSMEMBRANE\nDOMAIN"), (1.8, "INTRACELLULAR\nDOMAIN")):
        lbl(ax, 0.15, y, t, fs=6.5, color="#777")
    infos = [draw_receptor(ax, x, r) for x, r in zip(xs, recs)]
    for x, r, I in zip(xs, recs, infos):
        lbl(ax, x, I["top"] + 0.55, "\n".join(textwrap.wrap(r["title"], 24)), "center", 8, fontweight="bold")
        if r.get("role") == "induced":
            ax.add_patch(FancyBboxPatch((x - 1.5, I["bottom"] - 0.2), 3.0, I["top"] + 1.1 - I["bottom"] + 0.2,
                                        boxstyle="round,pad=0,rounding_size=0.2", fc="none", ec="#999", ls="--", lw=1, zorder=1))
    if ct == "icar":
        a, b = infos
        ax.annotate("", xy=(xs[0] + 0.45, a["ymid"]["z"]), xytext=(xs[1] - 0.45, b["ymid"]["inh"]),
                    arrowprops=dict(arrowstyle="-[", color=RED, lw=2, mutation_scale=9), zorder=6)
        lbl(ax, (xs[0] + xs[1]) / 2, (a["ymid"]["z"] + b["ymid"]["inh"]) / 2 + 0.35, "inhibits activation", "center", 7.5, color=RED, style="italic")
    if ct == "split":
        ax.text(6.0, H - 0.6, "AND: full activation needs both antigens", ha="center", va="center", fontsize=9, fontweight="bold",
                zorder=7, bbox=dict(boxstyle="round,pad=0.4", fc="white", ec="#555"))
    if ct == "sn":
        a, b = infos
        dna(ax, 4.2, 8.0, 0.9)
        pill(ax, 4.6, 0.65, 1.0, 0.5, "#6d4c41", c["promoter"], 7)
        pill(ax, 6.2, 0.65, 1.7, 0.5, TEAL, "CAR", 7)
        ax.annotate("", xy=(5.1, 1.2), xytext=(xs[0] + 0.5, a["ymid"]["tf"]),
                    arrowprops=dict(arrowstyle="-|>", color=RED, ls="--", lw=1.6, connectionstyle="arc3,rad=0.25"), zorder=6)
        lbl(ax, 3.6, 2.0, "transcription factor released\nafter S2/S3 cleavage", fs=7, color=RED, style="italic")
        ax.annotate("", xy=(xs[1], b["bottom"] - 0.25), xytext=(7.2, 1.3),
                    arrowprops=dict(arrowstyle="-|>", color="#555", lw=1.6, connectionstyle="arc3,rad=-0.2"), zorder=6)
        lbl(ax, 8.1, 0.55, "CAR expressed", fs=7, color="#555", style="italic")
    ax.set_title(c["label"], loc="left", fontsize=11)
    order_caption(ax, design_rows(c))
    return fig

