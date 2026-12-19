"""IgG, Fab, scFv, VHH, bispecific IgG, and IgG-like trispecific renderers."""
import numpy as np

from .constants import BLUE, GREEN, GREEN2, LBLUE, YEL
from .draw_utils import bar, canvas, lbl, pill, tcol, order_caption
from .models import ab_rows, tce_rows

def igg_stack(ax, p, u, sgn, fmt, c1, c2, vf=True, style="paired", link_side="tip"):
    """Fab / scFv / VHH drawn from base point p along unit vector u (binding site at the far end).
    style="linear" draws an scFv as two domains end to end; link_side puts the scFv linker at the "tip" or "base" end.
    Returns end (far end), ctr (variable-region centre), nt (where the N-terminus sits), ct (where the C-terminus leaves)."""
    HCC, LCC, LK_ = "#5f6f8d", "#d8dde8", "#3b4a6b"
    p, u = np.array(p, float), np.array(u, float)
    v, o, w = np.array([-u[1], u[0]]) * sgn, 0.28, 0.5

    def b(q, L, col, off, txt):
        a = q + v * off
        e = a + u * L
        bar(ax, a, e, w, col)
        ax.text(*((a + e) / 2), txt, ha="center", va="center", fontsize=6, color=tcol(col), zorder=6)
        return a, e

    def link(a, e):
        ax.plot([a[0], e[0]], [a[1], e[1]], color=LK_, lw=2.5, zorder=5)

    if fmt == "VHH":
        a_, e_ = b(p, 1.1, c1, 0, "VHH")
        return dict(end=p + u * 1.1, ctr=p + u * 0.55, nt=e_, ct=a_)
    if fmt == "Fab":
        ch1, cl = b(p, 1.2, HCC, o, "CH1"), b(p, 1.2, LCC, -o, "CL")
        q = p + u * 1.3
        vh, vl = b(q, 1.1, c1, o, "VH"), b(q, 1.1, c2, -o, "VL")
        link(ch1[1], vh[0])          # VH -> CH1 (heavy chain)
        link(cl[1], vl[0])           # VL -> CL (light chain)
        ax.plot(*zip(p + u * 0.15 + v * (o - 0.25), p + u * 0.15 - v * (o - 0.25)), color="#b04040", lw=1.3, ls="--", zorder=6)
        return dict(end=q + u * 1.1, ctr=q + u * 0.55, nt=vh[1], ct=ch1[0])
    first, second = (("VH", c1), ("VL", c2)) if vf else (("VL", c2), ("VH", c1))
    if style == "linear":
        sb = b(p, 1.0, second[1], 0, second[0])               # C-terminal domain at the base
        fa = b(p + u * 1.25, 1.0, first[1], 0, first[0])      # N-terminal domain further out
        link(sb[1], fa[0])                                    # scFv linker, in line
        return dict(end=p + u * 2.25, ctr=p + u * 1.1, nt=fa[1], ct=sb[0])
    fa, sb = b(p, 1.1, first[1], o, first[0]), b(p, 1.1, second[1], -o, second[0])
    if link_side == "base":
        pts = [fa[0], fa[0] - u * 0.3, sb[0] - u * 0.3, sb[0]]
    else:
        pts = [fa[1], fa[1] + u * 0.3, sb[1] + u * 0.3, sb[1]]   # linker joins the two domains directly at their tips
    ax.plot(*zip(*pts), color=LK_, lw=1.6, zorder=5, solid_joinstyle="round")
    return dict(end=p + u * 1.1, ctr=p + u * 0.55, nt=fa[1], ct=sb[0])


def igg_scene(ax, iso, arms, extra=None, loc=""):
    """Fc with two arms (each dict: name, fmt, c1, c2, vf, ec) and an optional extra binder fused to an arm or the Fc."""
    HCC, LK_ = "#5f6f8d", "#3b4a6b"
    la = "\nLALA-PG" if "LALA" in iso else ""
    for x in (5.28, 6.08):
        pill(ax, x, 4.4, 0.64, 1.1, HCC, "CH2" + la, 6.5)
        pill(ax, x, 3.1, 0.64, 1.1, HCC, "CH3", 6.5)
        ax.plot([x + 0.32] * 2, [4.2, 4.4], color=LK_, lw=2.5, zorder=2)
    for y in (5.55, 5.65, 5.75):
        ax.plot([5.92, 6.08], [y, y], color="#b04040", lw=1.5, zorder=4)
    lbl(ax, 5.1, 5.1, "hinge S–S", "right", 7, color="#555")
    lbl(ax, 6.9, 3.3, f"Fc ({iso})", fs=8, color="#555")
    lbl(ax, 5.2, 3.65, "HC1", "right", 7, color="#555")
    lbl(ax, 6.8, 3.85, "HC2", "left", 7, color="#555")
    r2 = np.sqrt(2)
    spec = [((5.6, 5.9), np.array([-1, 1]) / r2, 1, -1, 5.6), ((6.4, 5.9), np.array([1, 1]) / r2, -1, 1, 6.4)]
    n_ext_idx = (1 if "arm 2" in loc else 0) if (extra and loc.startswith("N-terminus")) else None
    tips, units = [], []
    for i, a in enumerate(arms):
        s_, u, sg, side, xc = spec[i]
        arm_style = "linear" if (i == n_ext_idx and a["fmt"] == "scFv") else "paired"
        U = igg_stack(ax, s_, u, sg, a["fmt"], a["c1"], a["c2"], a["vf"], style=arm_style)
        ax.plot([U["ct"][0], xc], [U["ct"][1], 5.5], color=LK_, lw=3, zorder=2)   # arm C-term -> hinge -> CH2
        tips.append((U["ctr"], side, 0.2, a))
        units.append((U, u, sg, side))
    if extra:
        if loc.startswith("N-terminus"):
            U0, u, sg, side = units[n_ext_idx]
            gap = 0.35 if arms[n_ext_idx]["fmt"] == "scFv" else 0.25
            X = igg_stack(ax, np.array(U0["end"]) + u * gap, u, sg, extra["fmt"], extra["c1"], extra["c2"], extra["vf"])
            ax.plot([X["ct"][0], U0["nt"][0]], [X["ct"][1], U0["nt"][1]], color=LK_, lw=2.5, zorder=5)   # extra C-term -> arm N-term
            tips.append((X["ctr"], side, 0.2, extra))
        else:
            x, sg, side = (5.6, -1, -1) if "HC1" in loc else (6.4, 1, 1)
            x_style = "linear" if extra["fmt"] == "scFv" else "paired"
            X = igg_stack(ax, (x, 2.85), (0, -1), sg, extra["fmt"], extra["c1"], extra["c2"], extra["vf"], style=x_style)
            ax.plot([x, x], [3.1, 2.85], color=LK_, lw=2.5, zorder=5)  # direct CH3 -> top of extra binder
            tips.append((X["ctr"], side, 0.0, extra))
    for ctr, side, dy, a in tips:
        ax.text(ctr[0] + side * 1.7, ctr[1] + dy, a["name"], ha="center", va="center", fontsize=10, zorder=7,
                bbox=dict(boxstyle="square,pad=0.35", fc="white", ec=a["ec"]))


def fig_legend(ax, extra_text="", ss=True):
    ax.plot([0.3, 0.9], [1.5, 1.5], color="#3b4a6b", lw=2.5)
    lbl(ax, 1.0, 1.5, "covalent link", fs=7)
    if ss:
        ax.plot([0.3, 0.9], [1.1, 1.1], color="#b04040", lw=1.3, ls="--")
        lbl(ax, 1.0, 1.1, "inter-chain S–S", fs=7)
    if extra_text:
        lbl(ax, 0.3, 0.7, extra_text, fs=7, color="#555", style="italic")


def igg_tri_cartoon(c):
    t = c["tri"]
    ks, fm, oris = t["order"], t["fmts"], t["oris"]
    spec = lambda i: dict(name=t["binders"][ks[i]][0], fmt=fm[i], c1=t["binders"][ks[i]][1], c2=t["binders"][ks[i]][2],
                          vf=oris[i], ec=t["binders"][ks[i]][1])
    fig, ax = canvas((9.5, 8.2))
    igg_scene(ax, c["iso"], [spec(0), spec(1)], spec(2), t["extra_loc"])
    fig_legend(ax, f"Extra binder attached at: {t['extra_loc']}")
    ax.set_title("IgG-like trispecific TCE", loc="left", fontsize=11)
    order_caption(ax, tce_rows(c))
    return fig




def fab2_scene(ax, iso, arms):
    """Two Fab' arms joined at the hinge by disulfide bonds, with no Fc (CH2/CH3) tail."""
    LK_ = "#3b4a6b"
    r2 = np.sqrt(2)
    spec = [((5.6, 4.4), np.array([-1, 1]) / r2, 1, -1, 5.6), ((6.4, 4.4), np.array([1, 1]) / r2, -1, 1, 6.4)]
    tips = []
    for i, a in enumerate(arms):
        s_, u, sg, side, xc = spec[i]
        U = igg_stack(ax, s_, u, sg, a["fmt"], a["c1"], a["c2"], a["vf"])
        ax.plot([U["ct"][0], xc], [U["ct"][1], 4.0], color=LK_, lw=3, zorder=2)
        tips.append((U["ctr"], side, 0.2, a))
    # Hinge bridge and inter-chain disulfide bonds (no Fc)
    ax.plot([5.6, 6.4], [4.0, 4.0], color="#d98c1f", lw=3.0, zorder=4)
    for y in (3.82, 3.94):
        ax.plot([5.92, 6.08], [y, y], color="#b04040", lw=1.6, zorder=5)
    lbl(ax, 6.0, 3.5, f"hinge S–S ({iso}, no Fc)", "center", 7.5, color="#555")
    for ctr, side, dy, a in tips:
        ax.text(ctr[0] + side * 1.7, ctr[1] + dy, a["name"], ha="center", va="center", fontsize=10, zorder=7,
                bbox=dict(boxstyle="square,pad=0.35", fc="white", ec=a["ec"]))


def ab_structure(c):
    """Molecule schematic for antibody-based formats (no cells)."""
    f, iso, vf = c["format"], c.get("iso", "IgG1"), c.get("vf", True)
    t1, t2 = c["t1"] or "Target", c.get("t2") or "Target 2"
    A = dict(name=t1, fmt="Fab", c1=GREEN, c2=GREEN2, vf=True, ec=GREEN)
    fig, ax = canvas((9.5, 8.2))
    if f.startswith(("Full", "Bispecific")):
        B = dict(A, name=t2, c1=BLUE, c2=LBLUE, ec=BLUE) if f.startswith("Bis") else A
        igg_scene(ax, iso, [A, B])
    elif f.startswith("F(ab')2"):
        fab2_scene(ax, iso, [A, A])
    elif f.startswith("scFv-Fc"):
        S = dict(A, fmt="scFv", c2=YEL, vf=vf)
        igg_scene(ax, iso, [S, S])
    elif f.startswith("VHH-Fc"):
        V = dict(A, fmt="VHH")
        igg_scene(ax, iso, [V, V])
    else:
        a = A if f.startswith("Fab") else dict(A, fmt="scFv", c2=YEL, vf=vf) if f == "scFv" else dict(A, fmt="VHH")
        U = igg_stack(ax, (6.0, 3.0), (0, 1), 1, a["fmt"], a["c1"], a["c2"], a["vf"])
        ax.text(U["ctr"][0] + 2.0, U["ctr"][1], a["name"], ha="center", va="center", fontsize=10, zorder=7,
                bbox=dict(boxstyle="square,pad=0.35", fc="white", ec=a["ec"]))
    fig_legend(ax)
    ax.set_title(f, loc="left", fontsize=11)
    order_caption(ax, ab_rows(c))
    return fig

