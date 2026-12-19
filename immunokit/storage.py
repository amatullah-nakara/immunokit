"""Saved-construct persistence, comparison table formatting, and HTML FASTA rendering."""
import html as _html
import itertools
import json

from .constants import SAVE_PATH
from .developability import analyze
from .draw_utils import tcol

def load_saved():
    try:
        with open(SAVE_PATH, encoding="utf-8") as fh:
            return json.load(fh)
    except Exception:
        return {}


def write_saved(d):
    try:
        with open(SAVE_PATH, "w", encoding="utf-8") as fh:
            json.dump(d, fh, indent=1, ensure_ascii=False)
        return True
    except Exception:
        return False


def cmp_row(e):
    summ, flags = analyze(e["rows"])
    fl = "no sequences" if not summ else " / ".join(str(sum(f["Severity"] == v for f in flags)) for v in ("High", "Medium", "Low"))
    return {"Name": e["name"], "Type": e["type"], "aa": e["aa"], "kDa": e["kda"], "Flags (H / M / L)": fl,
            "Domains": " | ".join(" – ".join(f"{d['short']} ({d['n']})" for d in r["doms"]) for r in e["rows"])}


def fasta_html(header, doms):
    """Colour-coded sequence: each domain has its own colour; domains without a sequence are listed as dashed chips."""
    have = [d for d in doms if d["seq"]]
    if not have:
        return ""
    res = "".join(d["seq"] for d in have)
    cols = [d["color"] for d in have for _ in d["seq"]]
    legend, pos = [], 0
    for d in doms:
        if d["seq"]:
            legend.append(f'<span style="background:{d["color"]};color:{tcol(d["color"])};padding:1px 7px;border-radius:4px;'
                          f'margin:0 6px 4px 0;display:inline-block;font-size:12px">{_html.escape(d["label"])} {pos + 1}–{pos + len(d["seq"])}</span>')
            pos += len(d["seq"])
        else:
            legend.append(f'<span style="border:1px dashed #888;color:#888;padding:1px 7px;border-radius:4px;margin:0 6px 4px 0;'
                          f'display:inline-block;font-size:12px">{_html.escape(d["label"])}: paste your sequence</span>')
    lines = []
    for i in range(0, len(res), 60):
        runs = []
        for col, g in itertools.groupby(zip(res[i:i + 60], cols[i:i + 60]), key=lambda x: x[1]):
            runs.append(f'<span style="background:{col};color:{tcol(col)}">{"".join(a for a, _ in g)}</span>')
        lines.append(f'<div><span style="color:#888;display:inline-block;width:3.4em">{i + 1}</span>{"".join(runs)}</div>')
    return (f'<div style="margin-bottom:6px"><b>{_html.escape(header)}</b></div><div>{"".join(legend)}</div>'
            f'<div style="font-family:ui-monospace,Menlo,monospace;font-size:13px;line-height:1.75;margin:4px 0 18px 0">{"".join(lines)}</div>')

