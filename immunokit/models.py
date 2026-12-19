"""Construct domain-map and polypeptide chain builders (CAR, TCE, antibody)."""
import re

from .constants import (
    AMBER, BLUE, BROWN, CL, DARK, GRAY, GREEN, GREEN2, HINGE, ISO, LBLUE, LGRAY,
    ORANGE, PURPLE, RED, SLATE, SP, TEAL, TMS, VH, VHH, VL, YEL,
)
from .sequences import (
    CD3Z, CD3_SEQ, CL_LEN, CL_SEQ, COSTIM, CYT, CYT_SEQ, IL2RB_SEQ,
    INH, INH_SEQ, ISO_SEQ, NOTCH_LEN, NOTCH_SEQ, RECALLED, SEQLIB, TF, TF_SEQ,
)

def clean_seq(t):
    return re.sub(r"[^A-Za-z]", "", re.sub(r"^>.*$", "", t or "", flags=re.M)).upper()


def D(i, short, n, col, label=None, seq=""):
    seq = clean_seq(seq)
    return dict(id=i, short=short, label=label or short, n=len(seq) if seq else n, color=col, seq=seq, lib=bool(seq),
                rec=seq in RECALLED)


def R(title, doms, copies=1):
    return dict(title=title, doms=doms, copies=copies)


def vdom(i, kind, col, name):
    """VH or VL domain; the sequence is filled in automatically when `name` is one of the CD3ε binders from your file."""
    q = CD3_SEQ.get(name, ("", ""))[0 if kind == "VH" else 1]
    d = D(i, kind, VH if kind == "VH" else VL, col, f"{name} {kind}", q)
    d["lib"] = False      # binder sequences are scanned for developability liabilities
    return d


def scfv(p, tag, c1, c2, vh_first=True, link="GGGGSGGGGSGGGGS"):
    a = [vdom(f"{p}_VH", "VH", c1, tag), D(f"{p}_linker", "linker", 15, GRAY, "scFv linker", link),
         vdom(f"{p}_VL", "VL", c2, tag)]
    return a if vh_first else a[::-1]


def fc_doms(p, iso):
    k, la, q = ISO[iso], " (LALA-PG)" if "LALA" in iso else "", ISO_SEQ.get(iso, {})
    return [D(f"{p}_h", "hinge", k["hinge"], AMBER, "Fc hinge", q.get("hinge", "")),
            D(f"{p}_2", "CH2", k["ch2"], LGRAY, f"CH2{la}", q.get("ch2", "")), D(f"{p}_3", "CH3", k["ch3"], LGRAY, "CH3", q.get("ch3", ""))]


def cl_dom(i, kind, label=None):
    kind = kind if kind in CL_SEQ else "Kappa"
    return D(i, "CL", CL_LEN[kind], SLATE, label or f"CL ({kind.lower()})", CL_SEQ[kind])


def ch1_seq(iso):
    return ISO_SEQ.get(iso, {}).get("ch1", "")


def car_rows(c):
    d, b = [], c["binder"]
    if c["signal"] != "none":
        d.append(D("car_sp", "SP", SP[c["signal"]], GRAY, f"{c['signal']} signal peptide", SEQLIB["SP"].get(c["signal"], "")))
    if b.startswith("scFv"):
        d += scfv("car_bd", "scFv", GREEN, YEL, "VH-linker-VL" in b, c["linker"])
    elif b.startswith("Nano"):
        d.append(D("car_bd", "VHH", VHH, GREEN, "Nanobody VHH"))
    else:
        d.append(D("car_bd", "Autoantigen", 200, YEL, "Autoantigen (CAAR)"))
    if c["hinge"] != "none":
        d.append(D("car_hg", "Hinge", HINGE[c["hinge"]], AMBER, f"{c['hinge']} hinge", SEQLIB["hinge"].get(c["hinge"], "")))
    d.append(D("car_tm", "TM", TMS[c["tm"]], PURPLE, f"{c['tm']} transmembrane", SEQLIB["TM"].get(c["tm"], "")))
    for k, col in (("cs1", RED), ("cs2", TEAL)):
        if c.get(k):
            d.append(D(f"car_{k}", c[k], COSTIM[c[k]], col, f"{c[k]} costimulatory", SEQLIB["cs"].get(c[k], "")))
    if c["gen"] == 5:
        d.append(D("car_il2rb", "IL-2Rβ", 100, ORANGE, f"Truncated IL-2Rβ ({c['stat']} motif)", IL2RB_SEQ))
    d.append(D("car_z", "CD3ζ", 112, BLUE, "CD3ζ signaling", CD3Z))
    rows = [R("CAR polypeptide (N→C)", d)]
    if c["gen"] == 4:
        rows.append(R("Inducible cassette (separate transgene, NFAT-responsive promoter)",
                      [D("car_cyt", c["cytokine"], CYT[c["cytokine"]], TEAL, f"{c['cytokine']} (inducible payload)", CYT_SEQ[c["cytokine"]])]))
    return rows


def gen_intra(g, cs1=None, cs2=None, cyt=None, stat=None):
    """Intracellular modules (membrane to C-terminus) for a CAR of generation g."""
    it = []
    if g >= 2:
        it.append(("cs", cs1))
    if g == 3:
        it.append(("cs", cs2))
    if g == 4:
        it.append(("inducer", cyt))
    if g == 5:
        it.append(("il2rb", stat))
    it.append(("z", "CD3ζ"))
    return it


def receptor_rows(rec, p):
    d = []
    if rec.get("signal", "none") != "none":
        d.append(D(f"{p}_sp", "SP", SP[rec["signal"]], GRAY, f"{rec['signal']} signal peptide", SEQLIB["SP"].get(rec["signal"], "")))
    for i, b in enumerate(rec["binders"]):
        if i:
            ik = rec["inters"][i - 1] if rec.get("inters") else rec.get("inter", "")
            d.append(D(f"{p}_ik{i}", "linker", len(ik), GRAY, f"Linker between scFv {i} and scFv {i + 1}", ik))
        if b["kind"] == "scFv":
            d += scfv(f"{p}_b{i}", b["name"], b["c1"], b["c2"], b["vf"], b["link"])
        elif b["kind"] == "VHH":
            d.append(D(f"{p}_b{i}", "VHH", VHH, b["c1"], f"{b['name']} VHH"))
        else:
            d.append(D(f"{p}_b{i}", "Autoantigen", 200, b["c1"], f"{b['name']} autoantigen"))
    if rec.get("notch"):
        d.append(D(f"{p}_nt", "Notch core", NOTCH_LEN, "#7d3c98", "Notch core (NRR + TM)", NOTCH_SEQ))
    else:
        if rec["hinge"] != "none":
            d.append(D(f"{p}_hg", "Hinge", HINGE[rec["hinge"]], AMBER, f"{rec['hinge']} hinge", SEQLIB["hinge"].get(rec["hinge"], "")))
        d.append(D(f"{p}_tm", "TM", TMS[rec["tm"]], PURPLE, f"{rec['tm']} transmembrane", SEQLIB["TM"].get(rec["tm"], "")))
    ncs = 0
    for k, (kind, nm) in enumerate(rec["intra"]):
        if kind == "cs":
            d.append(D(f"{p}_c{k}", nm, COSTIM[nm], RED if ncs == 0 else TEAL, f"{nm} costimulatory", SEQLIB["cs"].get(nm, "")))
            ncs += 1
        elif kind == "il2rb":
            d.append(D(f"{p}_il", "IL-2Rβ", 100, ORANGE, f"Truncated IL-2Rβ ({nm} motif)", IL2RB_SEQ))
        elif kind == "inh":
            d.append(D(f"{p}_inh", nm, INH[nm], DARK, f"{nm} inhibitory domain", INH_SEQ.get(nm, "")))
        elif kind == "tf":
            d.append(D(f"{p}_tf", nm, TF[nm], BROWN, f"{nm} transcription factor", TF_SEQ[nm]))
        elif kind == "z":
            d.append(D(f"{p}_z", "CD3ζ", 112, BLUE, "CD3ζ signaling", CD3Z))
    return R(rec["title"], d)


def design_rows(c):
    """Rows (one per receptor polypeptide, plus any inducible cassette) for multi-receptor CAR designs."""
    rows = [receptor_rows(r, f"r{i}") for i, r in enumerate(c["recs"])]
    seen = set()
    for i, r in enumerate(c["recs"]):
        for kind, nm in r["intra"]:
            if kind == "inducer" and nm not in seen:
                seen.add(nm)
                rows.append(R(f"Inducible cassette (separate transgene): {nm}", [D(f"r{i}_cyt", nm, CYT[nm], TEAL, f"{nm} (inducible payload)", CYT_SEQ[nm])]))
    return rows


def tri_rows(c):
    t, vhh = c["tri"], c["tri"]["design"].startswith("Tandem VHH")
    if t.get("igg"):
        return igg_tri_rows(c)
    doms = []
    for i, key in enumerate(t["order"]):
        name, c1, c2 = t["binders"][key][:3]
        if i:
            ik = (t.get("inters") or ["GGGGS"] * 2)[i - 1]
            doms.append(D(f"tri_lk{i}", "linker", len(ik), GRAY, f"Linker between binder {i} and binder {i + 1}", ik))
        doms += [D(f"tri_p{i}", "VHH", VHH, c1, f"{name} VHH")] if vhh else scfv(
            f"tri_p{i}", name, c1, c2, t["oris"][i], (t.get("links") or [c.get("linker", "GGGGSGGGGSGGGGS")] * 3)[i])
    if t["design"].startswith("Tandem scFv ×3 + Fc"):
        return [R("scFv–scFv–scFv–Fc chain (single chain, one CH2–CH3)", doms + fc_doms("tri_f1", c["iso"]))]
    return [R("Single chain", doms)]


def igg_tri_rows(c):
    """IgG-like trispecific: arm 1 (HC1), arm 2 (HC2) and an extra binder fused to an arm or the Fc."""
    t, iso = c["tri"], c["iso"]
    ks, fm = t["order"], t["fmts"]
    nm = lambda k: t["binders"][k][0]

    def bparts(p, k, fmt, vf=True, cl="Kappa", lk=None):
        name, c1, c2 = t["binders"][k][:3]
        if fmt == "scFv":
            return scfv(p, name, c1, c2, vf, lk or c.get("linker", "GGGGSGGGGSGGGGS")), []
        return ([vdom(f"{p}_VH", "VH", c1, name), D(f"{p}_CH1", "CH1", ISO[iso]["ch1"], SLATE, f"{name} CH1", ch1_seq(iso))],
                [vdom(f"{p}_VL", "VL", c2, name), cl_dom(f"{p}_CL", cl, f"{name} CL ({cl.lower()})")])

    hc, lcs, desc = {}, [], {1: f"arm 1: {nm(ks[0])} {fm[0]}", 2: f"arm 2: {nm(ks[1])} {fm[1]}"}
    for arm in (1, 2):
        hp, lp = bparts(f"a{arm}", ks[arm - 1], fm[arm - 1], t["oris"][arm - 1], t.get("cls", ["Kappa"] * 3)[arm - 1], t.get("links", [None] * 3)[arm - 1])
        hc[arm] = hp + fc_doms(f"h{arm}", iso)
        if lp:
            lcs.append(R(f"LC{arm}: light chain of arm {arm} ({nm(ks[arm - 1])})", lp))
    hp, lp = bparts("x", ks[2], fm[2], t["oris"][2], t.get("cls", ["Kappa"] * 3)[2], t.get("links", [None] * 3)[2])
    ix = t.get("inter_x", "GGGGSGGGGS")
    inter = D("x_lk", "linker", len(ix), GRAY, "Linker between the extra binder and its attachment point", ix)
    loc = t["extra_loc"]
    arm = 2 if ("arm 2" in loc or "HC2" in loc) else 1
    hc[arm] = hp + [inter] + hc[arm] if loc.startswith("N-terminus") else hc[arm] + [inter] + hp
    desc[arm] += f" + {nm(ks[2])} {fm[2]} at {'N-terminus' if loc.startswith('N-') else 'C-terminus'}"
    if lp:
        lcs.append(R(f"LC-extra: light chain of {nm(ks[2])} Fab", lp))
    return [R(f"HC1 ({desc[1]})", hc[1]), R(f"HC2 ({desc[2]})", hc[2])] + lcs


def tn_rows(c):
    """Tandem scFv: user-defined number of scFvs in a row, optionally fused to an Fc."""
    t, doms = c["tn"], []
    for i, it in enumerate(t["items"]):
        if i:
            ik = (t.get("inters") or [t.get("inter", "GGGGS")] * len(t["items"]))[i - 1]
            doms.append(D(f"tn_lk{i}", "linker", len(ik), GRAY, f"Linker between scFv {i} and scFv {i + 1}", ik))
        doms += scfv(f"tn{i}", it["name"], it["c1"], it["c2"], it["vf"], it.get("link") or c.get("linker", "GGGGSGGGGSGGGGS"))
    if t["fc"]:
        return [R(f"{len(t['items'])} scFvs–Fc chain (single chain, one CH2–CH3)", doms + fc_doms("tn_f1", c["iso"]))]
    return [R(f"Single chain ({len(t['items'])} scFvs in tandem)", doms)]


def bsigg_rows(c):
    """Bispecific IgG: one Fab arm binds the target, the other binds CD3ε (heterodimeric Fc, HC1/HC2 and LC1/LC2 separate)."""
    iso, t, cd3 = c["iso"], c["target"] or "Target", c.get("cd3", "CD3ε")
    cd3_first = c.get("cd3_arm", "Arm 2 (HC2)").startswith("Arm 1")
    arms = [(cd3, BLUE, LBLUE), (t, GREEN, GREEN2)] if cd3_first else [(t, GREEN, GREEN2), (cd3, BLUE, LBLUE)]
    rows = []
    for i, (n, c1, c2) in enumerate(arms, 1):
        rows.append(R(f"HC{i}: heavy chain ({n})", [vdom(f"h{i}_1", "VH", c1, n),
                                                    D(f"h{i}_2", "CH1", ISO[iso]["ch1"], SLATE, "CH1", ch1_seq(iso)), *fc_doms(f"h{i}", iso)]))
        rows.append(R(f"LC{i}: light chain ({n})", [vdom(f"l{i}_1", "VL", c2, n), cl_dom(f"l{i}_2", c.get(f"cl{i}", "Kappa"))]))
    return rows


def tce_rows(c):
    f = c["format"]
    if f.startswith("Bispecific IgG"):
        return bsigg_rows(c)
    if f.startswith("Trispecific"):
        return tri_rows(c)
    if f.startswith("Tandem scFv"):
        return tn_rows(c)
    t = c["target"] or "Target"
    cd3 = c.get("cd3", "CD3ε")
    T = lambda p: scfv(p, t, GREEN, GREEN2, c.get("ori_t", True), c.get("link_t", c.get("linker", "GGGGSGGGGSGGGGS")))
    C = lambda p: scfv(p, cd3, BLUE, LBLUE, c.get("ori_c", True), c.get("link_c", c.get("linker", "GGGGSGGGGSGGGGS")))
    lk = lambda i, s: D(i, "linker", len(s), GRAY, "Linker", s)
    if f.startswith("DART"):
        dl = c.get("dlinks") or ["GGGSGGGG"] * 2
        return [R("Chain 1", [vdom("a1", "VL", GREEN2, t), lk("a2", dl[0]), vdom("a3", "VH", BLUE, cd3)]),
                R("Chain 2", [vdom("b1", "VL", LBLUE, cd3), lk("b2", dl[1]), vdom("b3", "VH", GREEN, t)])]
    if f.startswith("Tandem diabody"):
        dl = c.get("dlinks") or ["GGGGS"] * 3
        return [R("Single chain (×2, head-to-tail homodimer)",
                  [vdom("x1", "VH", GREEN, t), lk("x2", dl[0]), vdom("x3", "VL", LBLUE, cd3),
                   lk("x4", dl[1]), vdom("x5", "VH", BLUE, cd3), lk("x6", dl[2]),
                   vdom("x7", "VL", GREEN2, t)], 2)]
    arms = (T("t"), C("c")) if c["order"].startswith("Target") else (C("c"), T("t"))
    chain = arms[0] + [lk("lk", c.get("inter", "GGGGS"))] + arms[1]
    if f.startswith("Half"):
        return [R("scFv–scFv–Fc chain (single chain, one CH2–CH3)", chain + fc_doms("f1", c["iso"]))]
    return [R("Single chain", chain)]


def ab_rows(c):
    f, iso = c["format"], c.get("iso", "IgG1")
    t1, t2 = c["t1"] or "Target", c.get("t2") or "Target 2"
    heavy = lambda p, t, col: [D(f"{p}1", "VH", VH, col, f"{t} VH"), D(f"{p}2", "CH1", ISO[iso]["ch1"], SLATE, "CH1", ch1_seq(iso)),
                               *[dict(d, id=f"{p}{3 + i}") for i, d in enumerate(fc_doms("z", iso))]]
    light = lambda p, t, col, cl="Kappa": [D(f"{p}1", "VL", VL, col, f"{t} VL"), cl_dom(f"{p}2", cl)]
    if f.startswith("Bispecific"):
        return [R(f"HC1: heavy chain A ({t1})", heavy("ha", t1, GREEN)), R(f"LC1: light chain A ({t1})", light("la", t1, GREEN2, c.get("cl1", "Kappa"))),
                R(f"HC2: heavy chain B ({t2})", heavy("hb", t2, BLUE)), R(f"LC2: light chain B ({t2})", light("lb", t2, LBLUE, c.get("cl2", "Kappa")))]
    if f.startswith("Fab"):
        return [R("Fab heavy (VH–CH1)", heavy("h", t1, GREEN)[:2]), R("Fab light", light("l", t1, GREEN2, c.get("cl", "Kappa")))]
    if f == "scFv":
        return [R("scFv", scfv("s", t1, GREEN, YEL, c.get("vf", True), c["linker"]))]
    if f.startswith("Nano"):
        return [R("Nanobody", [D("n", "VHH", VHH, GREEN, f"{t1} VHH")])]
    if f.startswith("scFv-Fc"):
        return [R("scFv–Fc chain (×2; HC1 = HC2)", scfv("s", t1, GREEN, YEL, c.get("vf", True), c["linker"]) + fc_doms("fc", iso), 2)]
    if f.startswith("VHH-Fc"):
        return [R("VHH–Fc chain (×2; HC1 = HC2)", [D("n", "VHH", VHH, GREEN, f"{t1} VHH")] + fc_doms("fc", iso), 2)]
    if f.startswith("F(ab')2"):
        k, q = ISO[iso], ISO_SEQ.get(iso, {})
        fab_h = lambda p, t, col: [
            D(f"{p}1", "VH", VH, col, f"{t} VH"),
            D(f"{p}2", "CH1", k["ch1"], SLATE, "CH1", ch1_seq(iso)),
            D(f"{p}3", "hinge", k["hinge"], AMBER, "Fab' hinge", q.get("hinge", "")),
        ]
        return [
            R("Fab' heavy chain (×2; VH–CH1–hinge)", fab_h("h", t1, GREEN), 2),
            R("Light chain (×2; VL–CL)", light("l", t1, GREEN2, c.get("cl", "Kappa")), 2),
        ]
    return [R("Heavy chain (×2; HC1 = HC2)", heavy("h", t1, GREEN), 2), R("Light chain (×2; LC1 = LC2)", light("l", t1, GREEN2, c.get("cl", "Kappa")), 2)]

