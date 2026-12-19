"""Low-level matplotlib drawing helpers and linear domain-map schematic."""
import io
import textwrap

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle

def tcol(h):
    r, g, b = (int(h[i:i + 2], 16) for i in (1, 3, 5))
    return "#222" if 0.299 * r + 0.587 * g + 0.114 * b > 150 else "white"


def pill(ax, x, y, w, h, col, txt="", fs=8, z=3):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={min(0.2, w / 2, h / 2)}",
                                fc=col, ec="none", zorder=z))
    if txt:
        ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=fs, color=tcol(col),
                fontweight="bold", zorder=z + 1)


def bar(ax, p0, p1, w, col):
    p0, p1 = np.array(p0, float), np.array(p1, float)
    d = p1 - p0
    n = np.array([-d[1], d[0]]) / np.hypot(*d) * w / 2
    ax.add_patch(Polygon([p0 + n, p1 + n, p1 - n, p0 - n], fc=col, ec="white", lw=0.8, zorder=3))


def canvas(size=(9.5, 7.9), H=10):
    fig, ax = plt.subplots(figsize=size)
    ax.set_xlim(0, 12)
    ax.set_ylim(0, H)
    ax.set_aspect("equal")
    ax.axis("off")
    return fig, ax


def membrane(ax, y0, y1, fill="#dcdde4"):
    ax.add_patch(Rectangle((0, y0), 12, y1 - y0, fc=fill, ec="none", zorder=0))
    xs = np.arange(0.2, 12, 0.42)
    for y in (y0 + 0.1, y1 - 0.1):
        ax.scatter(xs, [y] * len(xs), s=20, c="#b9bac6", zorder=1)


def dna(ax, x0, x1, y):
    xs = np.linspace(x0, x1, 200)
    for ph in (0, np.pi):
        ax.plot(xs, y + 0.1 * np.sin(xs * 7 + ph), color="#3b4a9c", lw=1.2, zorder=2)


def lbl(ax, x, y, t, ha="left", fs=8, **k):
    ax.text(x, y, t, ha=ha, va="center", fontsize=fs, zorder=6, **k)


def order_caption(ax, rows):
    """Print the exact covalent N->C order of every chain under the figure."""
    import textwrap
    lines = []
    for r in rows:
        chain = " → ".join(d["label"] if d["short"] in ("VH", "VL", "VHH", "Partner") else d["short"] for d in r["doms"])
        lines += textwrap.wrap(f"{r['title']}: N– {chain} –C", 120, subsequent_indent="      ")
    ax.text(0.0, -0.01, "Covalent order (N→C):\n" + "\n".join(lines), transform=ax.transAxes, va="top", fontsize=6.5, color="#444")


def scfv_vertical(ax, cx, y, h, first, second, w=0.58, gap=0.16, up=True):
    """scFv drawn as two upright domains. `first` is N-terminal (VH or VL). The linker runs from the first domain's
    C-terminus (base) to the second domain's N-terminus (tip). Returns (N-term point, C-term point)."""
    xl, xr = cx - gap / 2 - w, cx + gap / 2
    pill(ax, xl, y, w, h, first[1], first[0])
    pill(ax, xr, y, w, h, second[1], second[0])
    ytip, ybase = (y + h, y) if up else (y, y + h)
    d = 0.3 if up else -0.3
    pts = [(xl + w / 2, ytip), (xl + w / 2, ytip + d), (xr + w / 2, ytip + d), (xr + w / 2, ytip)]   # direct link between the tips
    ax.plot(*zip(*pts), color="#3b4a6b", lw=1.6, zorder=5, solid_joinstyle="round")
    return (xl + w / 2, ytip), (xr + w / 2, ybase)


def wave(ax, x0, y0, x1, y1, amp=0.1):
    t = np.linspace(0, 1, 50)
    ax.plot(x0 + (x1 - x0) * t + amp * np.sin(t * 5 * np.pi) * (abs(y1 - y0) > abs(x1 - x0)),
            y0 + (y1 - y0) * t + amp * np.sin(t * 5 * np.pi) * (abs(y1 - y0) <= abs(x1 - x0)), color="#555", lw=1.4, zorder=3)


def fig_bytes(fig, fmt):
    b = io.BytesIO()
    fig.savefig(b, format=fmt, dpi=200, bbox_inches="tight")
    return b.getvalue()


def draw_linear(rows, title):
    n, step = len(rows), 4.0
    fig, ax = plt.subplots(figsize=(11, 0.6 * ((n - 1) * step + 4.3) + 0.5))
    ax.set_xlim(-0.6, 18.8)
    ax.set_ylim(-(n - 1) * step - 1.6, 2.7)
    ax.axis("off")
    ax.set_title(title, loc="left", fontsize=10)
    for ri, r in enumerate(rows):
        y0, doms = -ri * step, r["doms"]
        wts = [max(d["n"], 1) ** 0.5 for d in doms]
        gap = 0.12
        sc = (18 - gap * (len(doms) - 1)) / sum(wts)
        ax.text(0, y0 + 1.95, r["title"], fontsize=9, fontweight="bold")
        ax.plot([0, 18], [y0 + 0.5] * 2, color="#999", lw=1.2, zorder=0)
        x = pos = 0
        for i, (d, w) in enumerate(zip(doms, wts)):
            wd = w * sc
            ax.add_patch(FancyBboxPatch((x, y0), wd, 1, boxstyle=f"round,pad=0,rounding_size={min(0.15, wd / 2)}",
                                        fc=d["color"], ec="none"))
            wide = wd > 1.7
            if wide:
                ax.text(x + wd / 2, y0 + 0.5, d["short"], ha="center", va="center", color=tcol(d["color"]),
                        fontsize=8, fontweight="bold")
                ax.text(x + wd / 2, y0 + 1.3, f"{pos + 1}–{pos + d['n']}", ha="center", fontsize=6, color="#888")
            ax.text(x + wd / 2, y0 - (0.45 if i % 2 == 0 else 1.0),
                    f"{d['n']} aa" if wide else f"{d['short']}\n{d['n']} aa", ha="center", va="center", fontsize=7, color="#555")
            pos += d["n"]
            x += wd + gap
    return fig

