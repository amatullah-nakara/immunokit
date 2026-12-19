"""T-cell engager schematic renderers (tandem scFv/VHH, DART, TandAb, bispecific IgG)."""
import numpy as np
from matplotlib.patches import FancyBboxPatch

from .constants import BLUE, GREEN, GREEN2, LBLUE
from .draw_antibody import fig_legend, igg_scene, igg_stack, igg_tri_cartoon
from .draw_utils import canvas, lbl, order_caption, pill
from .models import tce_rows

def fc_block(ax, iso, single=False):
    HCC, LK_ = "#5f6f8d", "#3b4a6b"
    la = "\nLALA-PG" if "LALA" in iso else ""
    for x in ((5.28,) if single else (5.28, 6.08)):
        pill(ax, x, 4.4, 0.64, 1.1, HCC, "CH2" + la, 6.5)
        pill(ax, x, 3.1, 0.64, 1.1, HCC, "CH3", 6.5)
        ax.plot([x + 0.32] * 2, [4.2, 4.4], color=LK_, lw=2.5, zorder=2)
    if single:
        lbl(ax, 6.1, 4.2, f"Fc ({iso}), one CH2–CH3", fs=8, color="#555")
        lbl(ax, 5.1, 5.1, "hinge", "right", 7, color="#555")
        return
    for y in (5.55, 5.65, 5.75):
        ax.plot([5.92, 6.08], [y, y], color="#b04040", lw=1.5, zorder=4)
    lbl(ax, 5.1, 5.1, "hinge S–S", "right", 7, color="#555")
    lbl(ax, 6.9, 3.3, f"Fc ({iso})", fs=8, color="#555")
    lbl(ax, 5.2, 3.65, "HC1", "right", 7, color="#555")
    lbl(ax, 6.8, 3.85, "HC2", "left", 7, color="#555")


def chain_stack(ax, start, u, sgn, units, has_fc=False):
    """Stack scFv/VHH units in a line. `units` are in N→C order. The C-terminal unit sits at `start`; each earlier unit sits beyond
    the tip of the next one, so every connector runs from a unit's C-terminus (base) to the next unit's N-terminus (tip).
    To keep connectors from crossing linkers: the first unit is paired with its linker at the tip, the last unit (when there is no Fc)
    is paired with its linker at the base, and all other scFvs are drawn in line."""
    u, pos = np.array(u, float), np.array(start, float)
    n = len(units)
    out, inner_nt, prev_sgn, prev_paired = [None] * n, None, sgn, False
    for idx in range(n - 1, -1, -1):
        it = units[idx]
        paired = it["fmt"] == "scFv" and (idx == 0 or (idx == n - 1 and not has_fc))
        cur = -prev_sgn if (paired and prev_paired) else sgn      # opposite lanes so the connector between paired scFvs is straight
        U = igg_stack(ax, pos, u, cur, it["fmt"], it["c1"], it["c2"], it["vf"], "paired" if paired or it["fmt"] != "scFv" else "linear",
                      "tip" if idx == 0 else "base")
        if inner_nt is not None:
            ax.plot([U["ct"][0], inner_nt[0]], [U["ct"][1], inner_nt[1]], color="#3b4a6b", lw=2.5, zorder=5)
        out[idx], inner_nt, prev_sgn, prev_paired = U, U["nt"], cur, paired
        gap = 0.65 if paired and idx == 0 else 0.35 if it["fmt"] == "scFv" else 0.3
        pos = np.array(U["end"]) + u * gap
    return out


def tandem_units(c):
    """Single-chain tandem formats: (units in N→C order, has Fc)."""
    f = c["format"]
    if f.startswith("Tandem scFv"):
        t = c["tn"]
        return [dict(name=i["name"], fmt="scFv", c1=i["c1"], c2=i["c2"], vf=i["vf"]) for i in t["items"]], t["fc"]
    if f.startswith("Trispecific"):
        t = c["tri"]
        kind = "VHH" if t["design"].startswith("Tandem VHH") else "scFv"
        return [dict(name=t["binders"][k][0], fmt=kind, c1=t["binders"][k][1], c2=t["binders"][k][2], vf=t["oris"][i])
                for i, k in enumerate(t["order"])], "+ Fc" in t["design"]
    tgt = dict(name=c["target"] or "Target", fmt="scFv", c1=GREEN, c2=GREEN2, vf=c.get("ori_t", True))
    cd = dict(name=c.get("cd3", "CD3ε"), fmt="scFv", c1=BLUE, c2=LBLUE, vf=c.get("ori_c", True))
    return ([tgt, cd] if c["order"].startswith("Target") else [cd, tgt]), f.startswith("Half")


def tandem_structure(c):
    units, fc = tandem_units(c)
    LK_ = "#3b4a6b"
    n = len(units)

    def ext(i, it):    # length along the chain axis used by unit i, including the gap to the next unit
        if it["fmt"] == "VHH":
            return 1.4
        return 1.75 if (i == 0 or (i == n - 1 and not fc)) else 2.6

    total = sum(ext(i, it) for i, it in enumerate(units))
    box = lambda U, it, dx, dy: ax.text(U["ctr"][0] + dx, U["ctr"][1] + dy, it["name"], ha="center", va="center", fontsize=10, zorder=7,
                                        bbox=dict(boxstyle="square,pad=0.35", fc="white", ec=it["c1"]))
    if fc:
        H = max(10, int(np.ceil(5.9 + total * 0.7071 + 1.8)))
        fig, ax = canvas((9.5, 8.2 * H / 10), H)
        fc_block(ax, c.get("iso", "IgG1"), True)
        Us = chain_stack(ax, (5.6, 5.9), np.array([-1, 1]) / np.sqrt(2), 1, units, True)
        ax.plot([Us[-1]["ct"][0], 5.6], [Us[-1]["ct"][1], 5.5], color=LK_, lw=3, zorder=2)
        for U, it in zip(Us, units):
            box(U, it, -1.7, 0.2)
        ax.text(Us[0]["nt"][0] - 0.2, Us[0]["nt"][1] + 0.55, "N", fontsize=9, fontweight="bold", color="#555", zorder=7)
        fig_legend(ax, ss=False)
    else:
        W = max(12.0, total + 1.5)
        fig, ax = canvas((10.5 * W / 12, 5.6))
        ax.set_xlim(0, W)
        ax.set_ylim(2.2, 8.2)
        Us = chain_stack(ax, (W / 2 + total / 2 - 0.4, 5.0), (-1, 0), 1, units, False)
        for i, (U, it) in enumerate(zip(Us, units)):
            box(U, it, 0, 1.3 if i % 2 == 0 else -1.3)
        ax.text(Us[0]["nt"][0] - 0.7, Us[0]["nt"][1], "N", fontsize=10, fontweight="bold", color="#555", va="center")
        ax.text(Us[-1]["ct"][0] + 0.6, Us[-1]["ct"][1], "C", fontsize=10, fontweight="bold", color="#555", va="center")
    ax.set_title(c.get("format", "").split(" (")[0] + ": " + " – ".join(it["name"] for it in units) + ("  + Fc" if fc else ""), loc="left", fontsize=11)
    order_caption(ax, tce_rows(c))
    return fig


def diabody_structure(c):
    """DART / tandem diabody: every binding site (Fv) is a column of two domains; chain 1 runs left→right, chain 2 right→left."""
    rows = tce_rows(c)
    V = lambda r: [d for d in r["doms"] if d["short"] in ("VH", "VL")]
    a_list = V(rows[0])
    b_list = V(rows[1]) if len(rows) > 1 else a_list
    n = len(a_list)
    fig, ax = canvas((10.5, 5.6))
    ax.set_ylim(2.6, 8.2)
    xs = np.linspace(2.4, 9.6, n)
    for k, x in enumerate(xs):
        a, b = a_list[k], b_list[n - 1 - k]
        pill(ax, x - 0.8, 5.5, 1.6, 0.75, a["color"], a["label"], 6.5)
        pill(ax, x - 0.8, 4.5, 1.6, 0.75, b["color"], b["label"], 6.5)
        ax.add_patch(FancyBboxPatch((x - 0.95, 4.35), 1.9, 2.05, boxstyle="round,pad=0,rounding_size=0.15", fc="none", ec="#999",
                                    ls="--", lw=1, zorder=2))
        ax.text(x, 4.1, "binding site (Fv)\n" + a["label"].rsplit(" ", 1)[0], ha="center", va="top", fontsize=7, color="#555")
        if k < n - 1:
            ax.annotate("", xy=(xs[k + 1] - 0.8, 5.87), xytext=(x + 0.8, 5.87), arrowprops=dict(arrowstyle="-|>", color="#3b4a6b", lw=2))
            ax.annotate("", xy=(x + 0.8, 4.87), xytext=(xs[k + 1] - 0.8, 4.87),
                        arrowprops=dict(arrowstyle="-|>", color="#b04040", lw=2, linestyle="--"))
    same = len(rows) == 1
    lbl(ax, 0.2, 6.55, "chain 1 (solid): N→C left to right" if not same else "chain (solid): N→C left to right", fs=7, color="#3b4a6b")
    lbl(ax, 0.2, 2.9, "chain 2 (dashed): N→C right to left" if not same else "second copy (dashed): head-to-tail", fs=7, color="#b04040")
    ax.set_title(c["format"], loc="left", fontsize=11)
    order_caption(ax, rows)
    return fig


def bsigg_structure(c):
    t, cd3 = c["target"] or "Target", c.get("cd3", "CD3ε")
    tgt = dict(name=t, fmt="Fab", c1=GREEN, c2=GREEN2, vf=True, ec=GREEN)
    cdd = dict(name=cd3, fmt="Fab", c1=BLUE, c2=LBLUE, vf=True, ec=BLUE)
    fig, ax = canvas((9.5, 8.2))
    igg_scene(ax, c["iso"], [cdd, tgt] if c.get("cd3_arm", "Arm 2 (HC2)").startswith("Arm 1") else [tgt, cdd])
    fig_legend(ax)
    ax.set_title(f"Bispecific IgG: {t} × {cd3}", loc="left", fontsize=11)
    order_caption(ax, tce_rows(c))
    return fig


def tce_structure(c):
    f = c["format"]
    if f.startswith(("DART", "Tandem diabody")):
        return diabody_structure(c)
    if f.startswith("Bispecific IgG"):
        return bsigg_structure(c)
    if f.startswith("Trispecific") and c["tri"].get("igg"):
        return igg_tri_cartoon(c)
    return tandem_structure(c)

