"""Multi-page PDF construct report generator (matplotlib PdfPages)."""
import datetime
import io
import itertools
import textwrap

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle

from .draw_utils import tcol

def build_report(meta, imgs, fasta_blocks, notes, summ_lines, summ, flags, cmp_rows, rows=None):
    """Whole analysis as a multi-page PDF (matplotlib only, no extra packages)."""
    import textwrap
    from matplotlib.backends.backend_pdf import PdfPages
    W, HH, M = 612.0, 792.0, 46.0
    buf, S = io.BytesIO(), dict(fig=None, ax=None, y=M, n=0)
    SEVC = {"High": "#b3261e", "Medium": "#c46a00", "Low": "#666666"}
    with PdfPages(buf) as pdf:
        pdf.infodict()["Title"] = f"{meta['name']} - ImmunoKit construct report"
        pdf.infodict()["Creator"] = "ImmunoKit"

        def new_page():
            if S["fig"] is not None:
                S["ax"].text(W / 2, HH - 24, f"{meta['name']}  |  page {S['n']}", ha="center", fontsize=7, color="#888")
                pdf.savefig(S["fig"])
                plt.close(S["fig"])
            fig = plt.figure(figsize=(8.5, 11))
            ax = fig.add_axes([0, 0, 1, 1])
            ax.set_xlim(0, W)
            ax.set_ylim(HH, 0)
            ax.axis("off")
            S.update(fig=fig, ax=ax, y=M, n=S["n"] + 1)

        def need(h):
            if S["y"] + h > HH - M - 10:
                new_page()

        def text(t, fs=9, weight="normal", color="#222", mono=False, indent=0):
            cpl = max(20, int((W - 2 * M - indent) / (fs * (0.60 if mono else 0.52))))
            for ln in (textwrap.wrap(t, cpl, subsequent_indent="    ") or [""]):
                need(fs * 1.5)
                S["ax"].text(M + indent, S["y"], ln, fontsize=fs, fontweight=weight, color=color, va="top",
                             family="monospace" if mono else None)
                S["y"] += fs * 1.45

        def heading(t):
            need(40)
            S["y"] += 10
            text(t, 13, "bold", "#1f3a8a")
            S["y"] += 3

        def image(png, title):
            arr = plt.imread(io.BytesIO(png), format="png")
            h0, w0 = arr.shape[:2]
            sc = min((W - 2 * M) / w0, (HH - 2 * M - 70) / h0)
            w, h = w0 * sc, h0 * sc
            need(h + 46)
            heading(title)
            S["ax"].imshow(arr, extent=(M, M + w, S["y"] + h, S["y"]), aspect="auto", zorder=1)
            S["ax"].set_xlim(0, W)
            S["ax"].set_ylim(HH, 0)
            S["y"] += h + 8

        def fasta(head, doms):
            have = [d for d in doms if d["seq"]]
            res = "".join(d["seq"] for d in have)
            cols = [d["color"] for d in have for _ in d["seq"]]
            text(head, 8, "bold")
            x = M
            for d in doms:
                lab = d["label"] if d["seq"] else d["label"] + " (no sequence)"
                w = len(lab) * 7 * 0.55 + 12
                if x + w > W - M:
                    x, S["y"] = M, S["y"] + 15
                need(16)
                if d["seq"]:
                    S["ax"].text(x, S["y"], lab, fontsize=7, color=tcol(d["color"]), va="top",
                                 bbox=dict(boxstyle="round,pad=0.25", fc=d["color"], ec="none"))
                else:
                    S["ax"].text(x, S["y"], lab, fontsize=7, color="#888", va="top",
                                 bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#888", ls="--"))
                x += w
            S["y"] += 18
            cw, lh = 0.602 * 7.5, 7.5 * 1.5
            for i in range(0, len(res), 60):
                need(lh)
                S["ax"].text(M, S["y"], f"{i + 1:>4}", fontsize=7.5, family="monospace", color="#888", va="top")
                x0 = M + 5 * cw
                for col, g in itertools.groupby(zip(res[i:i + 60], cols[i:i + 60]), key=lambda z: z[1]):
                    seg = "".join(a for a, _ in g)
                    S["ax"].add_patch(Rectangle((x0, S["y"] - 0.5), len(seg) * cw, lh - 1.5, fc=col, ec="none", zorder=1))
                    S["ax"].text(x0, S["y"], seg, fontsize=7.5, family="monospace", color=tcol(col), va="top", zorder=2)
                    x0 += len(seg) * cw
                S["y"] += lh
            S["y"] += 10

        new_page()
        text(meta["name"], 20, "bold", "#1f3a8a")
        text(meta["sub"], 11, color="#444")
        text(f"ImmunoKit report  |  {meta['mod']}  |  generated {datetime.date.today().isoformat()}", 9, color="#888")
        S["y"] += 8
        heading("Summary")
        for ln in summ_lines:
            text(ln, 10)
        if notes:
            S["y"] += 4
            text("Notes", 10, "bold")
            for n_ in notes:
                text("- " + n_, 8, color="#444")
        for title, png in imgs:
            image(png, title)
        heading("FASTA (colour = domain)")
        if fasta_blocks:
            for head, doms in fasta_blocks:
                fasta(head, doms)
        else:
            text("No sequences were provided, so there is no FASTA.", 9, color="#666")
        if rows:
            heading("Sequences of each part (raw)")
            for r_ in rows:
                text(r_["title"], 9, "bold")
                for d_ in r_["doms"]:
                    has = bool(d_["seq"])
                    lab = f"{d_['label']}  ({len(d_['seq'])} aa)" if has else f"{d_['label']}  (no sequence provided)"
                    need(34)
                    if has:
                        S["ax"].text(M + 4, S["y"], lab, fontsize=7.5, color=tcol(d_["color"]), va="top",
                                     bbox=dict(boxstyle="round,pad=0.25", fc=d_["color"], ec="none"))
                    else:
                        S["ax"].text(M + 4, S["y"], lab, fontsize=7.5, color="#888", va="top",
                                     bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#888", ls="--"))
                    S["y"] += 16
                    for k_ in range(0, len(d_["seq"]), 90):
                        need(11)
                        S["ax"].text(M + 10, S["y"], d_["seq"][k_:k_ + 90], fontsize=7, family="monospace", color="#222", va="top")
                        S["y"] += 10.5
                    S["y"] += 4
        if cmp_rows:
            heading("Comparison")
            for r_ in cmp_rows:
                text(f"{r_['Name']}  ({r_['Type']})", 9, "bold")
                text(f"{r_['aa']} aa, {r_['kDa']} kDa; flags (H / M / L): {r_['Flags (H / M / L)']}", 8, indent=10)
                text(r_["Domains"], 7, color="#555", indent=10)
        heading("Developability flags (sequence-based)")
        text("Heuristic motif and property scan of the sequences provided. CDRs are not annotated, so variable domains (VH, VL, VHH) "
             "are treated as higher-risk throughout. It does not replace experimental assessment.", 8, color="#555")
        if not summ:
            text("No sequences were provided, so no scan was run.", 9, color="#666")
        else:
            S["y"] += 4
            for r_ in summ:
                text(f"{r_['Chain']}: {r_['Residues']} residues ({r_['Domains with sequence']} domains), {r_['Mass (kDa)']} kDa, "
                     f"pI {r_['pI']}, net charge {r_['Net charge (pH 7.4)']}, {r_['Cys']} Cys, mean hydropathy {r_['Mean hydropathy']}", 8)
            S["y"] += 4
            text("High: {}   Medium: {}   Low: {}".format(*[sum(f["Severity"] == v for f in flags) for v in ("High", "Medium", "Low")]), 9, "bold")
            for f_ in flags:
                text(f"[{f_['Severity']}] {f_['Domain']}: {f_['Issue']} ({f_['Motif']}), domain pos {f_['Pos (domain)']}, chain pos {f_['Pos (chain)']}",
                     7.5, color=SEVC[f_["Severity"]], indent=6)
            if not flags:
                text("No motif or property flags were raised.", 9, color="#2e7d32")
        S["y"] += 8
        text("Verify every domain length and sequence against UniProt or your lab's validated constructs before cloning. "
             "This report is a visualization and bookkeeping aid, not a performance predictor.", 7.5, color="#666")
        S["ax"].text(W / 2, HH - 24, f"{meta['name']}  |  page {S['n']}", ha="center", fontsize=7, color="#888")
        pdf.savefig(S["fig"])
        plt.close(S["fig"])
    return buf.getvalue()

