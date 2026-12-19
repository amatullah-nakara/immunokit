"""Streamlit user interface for ImmunoKit."""
import datetime
import os

import matplotlib.pyplot as plt

from .constants import (
    AB_FMT, BINDERS, BLUE, CAR_TYPES, CD3_OPTS, EXTRA_LOC, GEN_LABELS, GENS,
    GREEN, GREEN2, HINGE, IGH, ISO_NOTE, KDA, LBLUE, LONG_ORF, LORANGE, MODS,
    NEW_TYPES, ORANGE, PAL, PURPLE, ROLES, SAVE_PATH, SP, TCE_FMT, TMS, TRI_B,
    TRI_DESIGNS,
)
from .developability import analyze
from .draw_antibody import ab_structure
from .draw_car import car_cartoon, receptors_cartoon
from .draw_tce import tce_structure
from .draw_utils import draw_linear, fig_bytes
from .models import ab_rows, car_rows, clean_seq, design_rows, gen_intra, tce_rows
from .report_pdf import build_report
from .sequences import CL_OPTS, COSTIM, CYT, INH, TF, WHITLOW
from .storage import cmp_row, fasta_html, load_saved, write_saved

def main():
    import streamlit as st

    st.set_page_config(page_title="ImmunoKit", page_icon="🧬", layout="wide")
    st.title("ImmunoKit")
    st.caption("Answer the questions to build a construct. Lengths are approximate; paste verified sequences to override them.")
    ss = st.session_state
    ss.setdefault("cmp", [])

    def pick(col, label, opts, key, index=0):
        return col.selectbox(label, list(opts), key=key, index=index)

    def cd3_pick(col, key, label="CD3ε binder"):
        sel = col.selectbox(label, list(CD3_OPTS), key=f"{key}_cd3")
        if CD3_OPTS[sel]:
            return CD3_OPTS[sel]
        txt = col.text_input("Custom CD3ε binder name", key=f"{key}_cd3c").strip()
        return f"CD3ε ({txt})" if txt else "CD3ε (custom)"

    def ori_pick(col, label, key):
        return col.selectbox(label, ["VH-VL", "VL-VH"], key=key).startswith("VH")

    def linker_seq(key, label="scFv linker", ydef=3):
        a, b, c = st.columns(3)
        kind = a.selectbox(label, ["(GxS)y, e.g. (G4S)3", "Whitlow", "Custom"], key=f"{key}_lk")
        if kind.startswith("(G"):
            x = b.number_input("x (Gly per repeat)", 1, 10, 4, key=f"{key}_lx")
            y = c.number_input("y (repeats)", 1, 10, ydef, key=f"{key}_ly")
            seq = ("G" * x + "S") * y
        elif kind == "Whitlow":
            seq = WHITLOW
        else:
            seq = clean_seq(b.text_input("Custom linker sequence", key=f"{key}_lc"))
            if not seq:
                st.warning("Enter a custom linker; using (G4S)3 for now.")
                seq = "GGGGSGGGGSGGGGS"
        st.caption(f"{label}: {seq} ({len(seq)} aa)")
        return seq

    def car_designs(ctype):
        """UI for tandem, inhibitory, dual/triple-targeting, split (AND-gate) and SynNotch CARs."""
        key = {"Tandem CAR (TanCAR)": "tan", "Inhibitory CAR (iCAR)": "icar", "Dual-targeting CARs": "dual",
               "Triple-targeting CARs": "triple", "Split / co-stimulatory CARs (AND-gate)": "split", "SynNotch CAR": "sn"}[ctype]

        def gen_pick(k, label="Which generation of CAR?"):
            return GENS.index(st.selectbox(label, GENS, key=f"{k}_gen")) + 1

        def binder(k, label, idx, opts=BINDERS, target=""):
            a, b = st.columns(2)
            nm = a.text_input(f"{label}: target antigen", value=target, key=f"{k}_t") or label
            sel = b.selectbox(f"{label}: antigen-binding domain", list(opts), key=f"{k}_b")
            kind = "scFv" if sel.startswith("scFv") else "VHH" if sel.startswith("Nano") else "Ag"
            return dict(name=nm, kind=kind, vf="VH-linker-VL" in sel, c1=PAL[idx % len(PAL)][0], c2=PAL[idx % len(PAL)][1], link="")

        def htm(k):
            a, b, c = st.columns(3)
            return pick(a, "Signal peptide", SP, f"{k}_s"), pick(b, "Hinge/spacer", HINGE, f"{k}_h"), pick(c, "Transmembrane domain", TMS, f"{k}_m")

        def costims(k, g, d1=0, d2=2):
            a, b = st.columns(2)
            cs1 = pick(a, "Costimulatory domain" + (" I" if g == 3 else ""), COSTIM, f"{k}_c1", d1) if g >= 2 else None
            cs2 = pick(b, "Costimulatory domain II", COSTIM, f"{k}_c2", d2) if g == 3 else None
            return cs1, cs2

        def extras(k, g):
            cyt = pick(st, "Cytokine inducer (inducible payload)", CYT, f"{k}_y") if g == 4 else None
            stat = "STAT3" if g == 5 else None
            if g == 4:
                notes.append("The inducible cytokine cassette is a separate transgene; its downstream release is not drawn here.")
            if g == 5:
                notes.append("IL-2Rβ (28-ΔIL2RB-z, YXXQ / STAT3-binding) comes from your file; JAK–STAT signaling and TCR knock-out are not drawn here.")
            return cyt, stat

        def car_rec(title, binders, g, sig, hinge, tm, cs1, cs2, cyt, stat, inter="", role="act"):
            return dict(title=title, binders=binders, inter=inter, signal=sig, hinge=hinge, tm=tm,
                        intra=gen_intra(g, cs1, cs2, cyt, stat), role=role)

        g, recs, extra = None, [], {}
        if key == "tan":
            g = gen_pick("tan", "Which generation of CAR is the TanCAR built on?")
            n = int(st.number_input("How many scFvs in tandem?", 2, 5, 2, key="tan_n"))
            st.markdown(f"**scFv 1 is N-terminal (farthest from the membrane); scFv {n} is closest to the membrane.**")
            tdef = ["CD19", "CD20", "CD22", "CD79b", "CD38"]
            bs = []
            for i in range(n):
                b = binder(f"tan{i}", f"scFv {i + 1}", i, BINDERS[:3], tdef[i])
                if b["kind"] == "scFv":
                    b["link"] = linker_seq(f"tan{i}", f"scFv {i + 1}: linker inside the scFv")
                bs.append(b)
            inters = [linker_seq(f"tani{i}", f"Linker between scFv {i + 1} and scFv {i + 2}", 1) for i in range(n - 1)]
            sig, hinge, tm = htm("tan")
            cs1, cs2 = costims("tan", g)
            cyt, stat = extras("tan", g)
            r0 = car_rec(f"TanCAR ({n} scFvs in tandem)", bs, g, sig, hinge, tm, cs1, cs2, cyt, stat)
            r0["inters"] = inters
            recs = [r0]
            default, sub = f"TanCAR ×{n}", f"Tandem CAR ({n} scFvs), {GENS[g - 1]}"
        elif key == "icar":
            g = gen_pick("icar", "Which generation is the activating CAR?")
            st.markdown("**Activating CAR**")
            b1 = binder("ic1", "Activating CAR", 0, BINDERS, "CD19")
            if b1["kind"] == "scFv":
                b1["link"] = linker_seq("ic1", "Activating CAR: scFv linker (inside the scFv)")
            sig, hinge, tm = htm("ic1")
            cs1, cs2 = costims("ic1", g)
            cyt, stat = extras("ic1", g)
            st.markdown("**iCAR (inhibitory receptor against a healthy-tissue antigen)**")
            b2 = binder("ic2", "iCAR", 1, BINDERS[:3], "Normal-tissue antigen")
            if b2["kind"] == "scFv":
                b2["link"] = linker_seq("ic2", "iCAR: scFv linker (inside the scFv)")
            a, b, c3_ = st.columns(3)
            ih = pick(a, "Inhibitory domain", INH, "ic2_inh")
            hinge2, tm2 = pick(b, "iCAR hinge/spacer", HINGE, "ic2_h"), pick(c3_, "iCAR transmembrane domain", TMS, "ic2_m")
            recs = [car_rec("Activating CAR", [b1], g, sig, hinge, tm, cs1, cs2, cyt, stat),
                    dict(title="iCAR (inhibitory receptor)", binders=[b2], inter="", signal=sig, hinge=hinge2, tm=tm2, intra=[("inh", ih)], role="inh")]
            notes.append("PD-1 and CTLA-4 sequences come from your file. The iCAR carries no CD3ζ; it dampens signaling when its healthy-tissue antigen is engaged.")
            default, sub = "iCAR", f"Inhibitory CAR, activating CAR {GENS[g - 1]}"
        elif key in ("dual", "triple"):
            n = 2 if key == "dual" else 3
            g = gen_pick(key, "Generation (the same for every CAR)")
            sig, hinge, tm = htm(key)
            binders, cs_list = [], []
            tdef = ["CD19", "CD20", "CD22"]
            for i in range(n):
                st.markdown(f"**CAR {i + 1}**")
                binders.append(binder(f"{key}{i}", f"CAR {i + 1}", i, BINDERS, tdef[i]))
                if binders[-1]["kind"] == "scFv":
                    binders[-1]["link"] = linker_seq(f"{key}{i}", f"CAR {i + 1}: scFv linker (inside the scFv)")
                cs_list.append(costims(f"{key}{i}", g, i % 2, 2))
            cyt, stat = extras(key, g)
            recs = [car_rec(f"CAR {i + 1}: {b['name']}", [b], g, sig, hinge, tm, cs[0], cs[1], cyt, stat)
                    for i, (b, cs) in enumerate(zip(binders, cs_list))]
            notes.append("Each CAR is a separate receptor of the same generation; they can use different costimulatory domains.")
            default = "Dual-targeting CARs" if n == 2 else "Triple-targeting CARs"
            sub = f"{default}, {GENS[g - 1]}"
        elif key == "split":
            st.markdown("**Activating receptor (CD3ζ only)**")
            bA = binder("spA", "Activating receptor", 0, BINDERS, "CD19")
            if bA["kind"] == "scFv":
                bA["link"] = linker_seq("spA", "Activating receptor: scFv linker (inside the scFv)")
            sA, hA, tA = htm("spA")
            st.markdown("**Co-stimulatory receptor (costimulatory domain only, no CD3ζ)**")
            bB = binder("spB", "Co-stimulatory receptor", 1, BINDERS, "CD20")
            if bB["kind"] == "scFv":
                bB["link"] = linker_seq("spB", "Co-stimulatory receptor: scFv linker (inside the scFv)")
            sB, hB, tB = htm("spB")
            a, b = st.columns(2)
            cs1 = pick(a, "Costimulatory domain", COSTIM, "spB_c1", 0)
            cs2 = b.selectbox("Second costimulatory domain (optional)", ["None"] + list(COSTIM), key="spB_c2")
            recs = [dict(title="Activating receptor (CD3ζ only)", binders=[bA], inter="", signal=sA, hinge=hA, tm=tA, intra=[("z", "CD3ζ")], role="act"),
                    dict(title="Co-stimulatory receptor (no CD3ζ)", binders=[bB], inter="", signal=sB, hinge=hB, tm=tB,
                         intra=[("cs", cs1)] + ([("cs", cs2)] if cs2 != "None" else []), role="costim")]
            notes.append("AND-gate: the T cell is fully activated only when both antigens are engaged at the same time.")
            default, sub = "Split CARs (AND-gate)", "Split / co-stimulatory CARs"
        else:
            st.markdown("**SynNotch receptor (senses antigen A and releases a transcription factor)**")
            bA = binder("snA", "SynNotch receptor", 0, BINDERS[:3], "CD19")
            if bA["kind"] == "scFv":
                bA["link"] = linker_seq("snA", "SynNotch receptor: scFv linker (inside the scFv)")
            a, b = st.columns(2)
            sigA = pick(a, "SynNotch signal peptide", SP, "snA_s")
            tf = pick(b, "Transcription factor released on antigen A binding", TF, "snA_tf")
            st.markdown("**Response CAR (expressed only after SynNotch signaling)**")
            g = gen_pick("sn", "Generation of the response CAR")
            bB = binder("snB", "Response CAR", 1, BINDERS, "CD20")
            if bB["kind"] == "scFv":
                bB["link"] = linker_seq("snB", "Response CAR: scFv linker (inside the scFv)")
            sig, hinge, tm = htm("snB")
            cs1, cs2 = costims("snB", g)
            cyt, stat = extras("snB", g)
            promoter = "UAS" if tf.startswith("Gal4") else "TRE"
            recs = [dict(title="SynNotch receptor", binders=[bA], inter="", signal=sigA, hinge="none", tm=None, notch=True, intra=[("tf", tf)], role="synnotch"),
                    car_rec(f"Response CAR ({promoter} promoter)", [bB], g, sig, hinge, tm, cs1, cs2, cyt, stat, role="induced")]
            extra = dict(promoter=promoter)
            notes.append("Notch core and the transcription factor (Gal4-VP64 or tTA2) come from your file. The response CAR is driven by the "
                         f"{promoter} promoter, which the released transcription factor activates.")
            default, sub = "SynNotch CAR", f"SynNotch CAR, response CAR {GENS[g - 1]}"
        cfgn = dict(multi=True, ctype=key, gen=g, recs=recs, label=sub, **extra)
        return cfgn, design_rows(cfgn), default, sub

    mod = st.selectbox("Which modality?", MODS, index=None, placeholder="Choose a modality…", key="mod")
    if not mod:
        st.info("Choose a modality to begin.")
        return
    cfg, notes = {"mod": mod}, []

    if mod == "CAR":
        ctype = st.selectbox("What type of CAR?", CAR_TYPES, index=None, placeholder="Choose a CAR type…", key="gen")
        if not ctype:
            return
        if ctype in NEW_TYPES:
            cfg_n, rows, default, sub = car_designs(ctype)
            cfg.update(cfg_n)
        else:
            gen = GENS[GEN_LABELS.index(ctype)]
            g = GENS.index(gen) + 1
            k = f"car{g}"
            cfg["gen"] = g
            c1, c2, c3 = st.columns(3)
            cfg["target"] = c1.text_input("Target antigen (label only)", key=f"{k}_t", placeholder="e.g., CD19")
            cfg["binder"] = pick(c2, "Antigen-binding domain (scFv orientation included)", BINDERS, f"{k}_b")
            cfg["signal"] = pick(c3, "Signal peptide", SP, f"{k}_s")
            if cfg["binder"].startswith("scFv"):
                cfg["linker"] = linker_seq(k)
            d1, d2, d3 = st.columns(3)
            cfg["hinge"] = pick(d1, "Hinge/spacer", HINGE, f"{k}_h")
            cfg["tm"] = pick(d2, "Transmembrane domain", TMS, f"{k}_m")
            if g >= 2:
                cfg["cs1"] = pick(d3, "Costimulatory domain" + (" I" if g == 3 else ""), COSTIM, f"{k}_c1")
            e1, e2, e3 = st.columns(3)
            if g == 3:
                cfg["cs2"] = pick(e1, "Costimulatory domain II", COSTIM, f"{k}_c2", 2)
                if cfg["cs1"] == cfg["cs2"]:
                    st.warning("Both costimulatory domains are the same; 3rd-generation CARs usually combine two different ones.")
            if g == 4:
                cfg["cytokine"] = pick(e1, "Cytokine inducer (inducible payload)", CYT, f"{k}_y")
                notes.append("The inducible cytokine cassette is a separate transgene; it is not counted in the CAR ORF.")
            if g == 5:
                cfg["stat"] = "STAT3"
                cfg["tcr_ko"] = e2.checkbox("TCR knock-out (TRAC inactivation)", value=True, key=f"{k}_ko")
                notes.append("IL-2Rβ (28-ΔIL2RB-z, YXXQ / STAT3-binding) comes from your sequence file.")
            notes.append("Pre-filled from your sequence file: signal peptides (CD8α, IgK, GM-CSFRα), hinges (CD8α, CD28, IgG4 short), TMs (CD8α, CD28), "
                         "CD28, 4-1BB, OX40 and ICOS costimulatory domains, CD3ζ, IL-2Rβ, the cytokines, and the linkers you choose. "
                         "Left blank for you: the binders (VH/VL, VHH, autoantigen).")
            rows, default, sub = car_rows(cfg), f"{gen.split(' (')[0]} CAR", gen
    elif mod == "T cell engager":
        f = st.selectbox("What type of T cell engager?", TCE_FMT, index=None, placeholder="Choose a type…", key="tce_f")
        if not f:
            return
        cfg["format"] = f
        c1, c2, c3 = st.columns(3)
        if f.startswith("Trispecific"):
            design = pick(c1, "Trispecific design", TRI_DESIGNS, "tri_d")
            A = c2.text_input("Binder A: target antigen", value="CD19", key="tri_a")
            kind = pick(c3, "Binder B (third specificity)", TRI_B, "tri_bk")
            B = c1.text_input("Binder B name", value="CD20" if kind.startswith("Second") else kind.split(" (")[0], key=f"tri_bn_{kind}")
            cd3n = cd3_pick(c2, "tri")
            names = {"Target A": A or "Target A", "Specificity B": B or "Specificity B", "CD3ε": cd3n}
            opts, igg = list(names), design.startswith("IgG-like")
            oris, links = [True, True, True], [None, None, None]
            if igg:
                st.markdown(f"**Assign each binder to a position and choose Fab or scFv.** A = {names['Target A']}, "
                            f"B = {names['Specificity B']}; CD3ε is always the third binder.")
                cols = st.columns(3)
                order, fmts, cls = [], [], []
                for i, (lab, di, df) in enumerate((("Arm 1 (HC1)", 0, 0), ("Arm 2 (HC2)", 2, 0), ("Extra binder", 1, 1))):
                    order.append(cols[i].selectbox(f"{lab}: binder", opts, index=di, key=f"tri_pos{i}"))
                    fmts.append(cols[i].selectbox(f"{lab}: format", ["Fab", "scFv"], index=df, key=f"tri_fmt{i}"))
                    cls.append(cols[i].selectbox(f"{lab}: light chain constant region", CL_OPTS, key=f"tri_cl{i}") if fmts[-1] == "Fab" else "Kappa")
                    if fmts[-1] == "scFv":
                        oris[i] = ori_pick(cols[i], f"{lab}: scFv orientation", f"tri_ori{i}")
                        links[i] = linker_seq(f"tri{i}", f"{lab} ({names[order[i]]}): scFv linker (inside the scFv)")
                x1, x2, _x3 = st.columns(3)
                cfg["extra_loc"] = x1.selectbox("Extra binder attached to", EXTRA_LOC, key="tri_loc")
                cfg["iso"] = pick(x2, "Fc isotype", IGH, "tri_iso2")
            else:
                st.markdown(f"**Binder order (N→C).** A = {names['Target A']}, B = {names['Specificity B']}; CD3ε is always the third binder.")
                o1, o2, o3 = st.columns(3)
                order = [o1.selectbox("Position 1", opts, index=0, key="tri_o1"), o2.selectbox("Position 2", opts, index=2, key="tri_o2"),
                         o3.selectbox("Position 3", opts, index=1, key="tri_o3")]
                if len(set(order)) == 3 and not design.startswith("Tandem VHH"):
                    oc = st.columns(3)
                    oris = [ori_pick(oc[i], f"{names[order[i]]} scFv orientation", f"tri_ori{i}") for i in range(3)]
            if len(set(order)) < 3:
                st.warning("Use each binder exactly once across the three positions.")
                return
            side = "target" if kind.startswith("Second") else "alb" if kind.startswith("Albumin") else "tcell"
            binders = {
                "Target A": (names["Target A"], GREEN, GREEN2, "target", "#1f7a52"),
                "Specificity B": (names["Specificity B"], ORANGE, LORANGE, side, "#c9692a" if side == "target" else "#6a4fb3"),
                "CD3ε": (cd3n, BLUE, LBLUE, "tcell", PURPLE)}
            if igg:
                inter_x = linker_seq("trix", f"Linker between the extra binder ({names[order[2]]}) and the arm or Fc it is attached to", 2)
                cfg["tri"] = dict(design=design, igg=True, order=order, fmts=fmts, cls=cls, oris=oris, links=links, inter_x=inter_x,
                                  extra_loc=cfg.pop("extra_loc"), binders=binders)
                notes.append("HC1 and HC2 are listed as separate chains; each Fab adds its own light chain (an scFv arm has none).")
            else:
                if not design.startswith("Tandem VHH"):
                    links = [linker_seq(f"tri{i}", f"Binder {i + 1} ({names[order[i]]}): scFv linker (inside the scFv)") for i in range(3)]
                inters = [linker_seq(f"trii{i}", f"Linker between binder {i + 1} ({names[order[i]]}) and binder {i + 2} ({names[order[i + 1]]})", 1)
                          for i in range(2)]
                cfg["tri"] = dict(design=design, order=order, oris=oris, links=links, inters=inters, binders=binders)
                if "+ Fc" in design:
                    cfg["iso"] = pick(c2, "Fc isotype", IGH, "tri_i")
                    notes.append("With an Fc, the three scFvs and one CH2–CH3 form a single chain (no second Fc chain).")
            rows, default, sub = tce_rows(cfg), "Trispecific TCE", f"Trispecific TCE ({design})"
        elif f.startswith("Bispecific IgG"):
            cfg["target"] = c1.text_input("Target antigen on the target cell", value="CD19", key="bs_t")
            cfg["cd3"] = cd3_pick(c2, "bs")
            cfg["cd3_arm"] = pick(c3, "Which arm is the CD3ε binder?", ["Arm 1 (HC1)", "Arm 2 (HC2)"], "bs_arm", 1)
            cfg["iso"] = pick(c1, "Fc isotype", IGH, "bs_iso")
            l1, l2, _l3 = st.columns(3)
            cfg["cl1"] = pick(l1, "LC1 (arm 1) constant region", CL_OPTS, "bs_cl1")
            cfg["cl2"] = pick(l2, "LC2 (arm 2) constant region", CL_OPTS, "bs_cl2")
            notes.append("Heterodimeric IgG with one target Fab and one CD3ε Fab: HC1, LC1, HC2 and LC2 are listed as separate chains.")
            rows, default, sub = tce_rows(cfg), "Bispecific IgG (CD3ε)", f
        elif f.startswith("Tandem scFv"):
            n = int(c1.number_input("How many scFvs in tandem?", 2, 6, 3, key="tn_n"))
            hasfc = c2.checkbox("Add Fc (half-life extension)", key="tn_fc")
            if hasfc:
                cfg["iso"] = pick(c3, "Fc isotype", IGH, "tn_iso")
                notes.append("With an Fc, the scFvs and one CH2–CH3 form a single chain (no second Fc chain).")
            st.markdown("**Define each scFv in N→C order.**")
            dnames, items, k_pal = ["CD19", "CD3ε", "CD20", "CD22", "CD79b", "CD38"], [], 0
            for i in range(n):
                r1, r2, r3 = st.columns([2, 3, 1.5])
                role = r2.selectbox(f"scFv {i + 1}: role", ROLES, index=1 if i == 1 else 0, key=f"tn_role{i}")
                dflt = "CD3ε" if role.startswith("CD3") else "CD28" if role.startswith("Costim") else "Albumin" if role.startswith("Album") else dnames[i]
                if role.startswith("CD3"):
                    nm = cd3_pick(r1, f"tn{i}", f"scFv {i + 1}: CD3ε binder")
                else:
                    nm = r1.text_input(f"scFv {i + 1}: binds", value=dflt, key=f"tn_nm{i}_{role[:4]}") or f"scFv {i + 1}"
                vf = ori_pick(r3, f"scFv {i + 1}: orientation", f"tn_o{i}")
                lk_i = linker_seq(f"tn{i}", f"scFv {i + 1} ({nm}): linker inside the scFv")
                if role.startswith("CD3"):
                    cols_ = (BLUE, LBLUE, PURPLE)
                else:
                    cols_ = PAL[k_pal % len(PAL)]
                    k_pal += 1
                side = "target" if role.startswith("Target") else "alb" if role.startswith("Album") else "tcell"
                items.append(dict(name=nm, role=role, vf=vf, link=lk_i, c1=cols_[0], c2=cols_[1], rc=cols_[2], side=side))
            inters = [linker_seq(f"tni{i}", f"Linker between scFv {i + 1} and scFv {i + 2}", 1) for i in range(n - 1)]
            cfg["tn"] = dict(items=items, inters=inters, inter=inters[0], fc=hasfc)
            if not any(it["role"].startswith("CD3") for it in items):
                notes.append("None of the scFvs is a CD3ε binder, so this is not a T cell engager as defined.")
            rows, default, sub = tce_rows(cfg), f"Tandem scFv ×{n}", f"Tandem scFv ×{n}"
        else:
            cfg["target"] = c1.text_input("Target antigen on the target cell", value="CD19", key="tce_t")
            cfg["cd3"] = cd3_pick(c2, "tce")
            if f.startswith(("BiTE", "Half")):
                cfg["order"] = pick(c3, "Arm order (N→C)", ["Target arm first", "CD3 arm first"], "tce_o")
                o1, o2, _o3 = st.columns(3)
                cfg["ori_t"] = ori_pick(o1, f"{cfg['target'] or 'Target'} scFv orientation", "tce_ot")
                cfg["ori_c"] = ori_pick(o2, "CD3ε scFv orientation", "tce_oc")
                tn_, cn_ = cfg["target"] or "Target", cfg["cd3"]
                cfg["link_t"] = linker_seq("tce_lt", f"{tn_} scFv: linker inside the scFv")
                cfg["link_c"] = linker_seq("tce_lc", f"{cn_} scFv: linker inside the scFv")
                cfg["inter"] = linker_seq("tce_li", "Linker between the two scFvs", 1)
            if f.startswith("Half"):
                cfg["iso"] = pick(c1, "Fc isotype", IGH, "tce_i")
                notes.append("Modelled as a single scFv–scFv–Fc chain with one CH2–CH3 (no second Fc chain).")
            if f.startswith("Tandem diabody"):
                notes.append("Tandem diabodies are bivalent for each antigen; the cartoon shows both pairs.")
            if f.startswith("DART"):
                cfg["dlinks"] = [linker_seq("dart1", "Chain 1: linker between its VL and VH", 1),
                                 linker_seq("dart2", "Chain 2: linker between its VL and VH", 1)]
            if f.startswith("Tandem diabody"):
                tn_, cn_ = cfg["target"] or "Target", cfg["cd3"]
                cfg["dlinks"] = [linker_seq("tdb1", f"Linker 1 ({tn_} VH – {cn_} VL)", 1),
                                 linker_seq("tdb2", f"Linker 2 ({cn_} VL – {cn_} VH)", 1),
                                 linker_seq("tdb3", f"Linker 3 ({cn_} VH – {tn_} VL)", 1)]
            rows, default, sub = tce_rows(cfg), f.split(" (")[0], f
    else:
        f = st.selectbox("What type of antibody-based therapeutic?", AB_FMT, index=None, placeholder="Choose a type…", key="ab_f")
        if not f:
            return
        cfg["format"] = f
        c1, c2, c3 = st.columns(3)
        cfg["t1"] = c1.text_input("Target antigen" + (" 1" if f.startswith("Bis") else ""), value="CD20", key="ab_t1")
        if f.startswith("Bis"):
            cfg["t2"] = c2.text_input("Target antigen 2", value="CD3", key="ab_t2")
            notes.append("Shown as a heterodimeric IgG with two different heavy/light pairs (HC1/LC1 and HC2/LC2).")
        if f.startswith(("Full", "Bis", "F(ab')2", "scFv-Fc", "VHH-Fc")):
            cfg["iso"] = pick(c2 if not f.startswith("Bis") else c3, "Fc isotype", IGH, "ab_i")
        if f.startswith(("Full", "Fab", "F(ab')2")):
            cfg["cl"] = pick(st, "Light chain constant region", CL_OPTS, "ab_cl")
        if f.startswith("Bis"):
            l1, l2, _l3 = st.columns(3)
            cfg["cl1"] = pick(l1, "Light chain 1 (LC1) constant region", CL_OPTS, "ab_cl1")
            cfg["cl2"] = pick(l2, "Light chain 2 (LC2) constant region", CL_OPTS, "ab_cl2")
        if f in ("scFv", "scFv-Fc"):
            cfg["vf"] = ori_pick(c2 if f == "scFv" else c3, "scFv orientation", "ab_o")
            cfg["linker"] = linker_seq("ab")
        if f.startswith("F(ab')2"):
            notes.append("F(ab')2 retains two Fab' arms linked by hinge disulfide bonds without the Fc (CH2–CH3) effector region.")
        rows, default, sub = ab_rows(cfg), f.split(" (")[0], f

    if cfg.get("iso"):
        notes.append(ISO_NOTE)
    name = st.text_input("Construct name", value=default, key=f"name_{mod}_{default}")

    with st.expander("Edit domain lengths or paste sequences (optional)"):
        for r in rows:
            st.markdown(f"**{r['title']}**")
            for d in r["doms"]:
                a, b, s_ = st.columns([2, 1, 4])
                a.write(d["label"])
                dn, ds = d["n"], d["seq"]
                d["n"] = b.number_input("aa", 0, 5000, dn, key=f"len_{mod}_{d['id']}_{dn}", label_visibility="collapsed")
                d["seq"] = clean_seq(s_.text_input("seq", value=ds, key=f"seq_{mod}_{d['id']}_{ds}", label_visibility="collapsed",
                                                   placeholder="Paste verified sequence (optional)"))
                d["lib"] = bool(d.get("lib")) and d["seq"] == ds
                d["rec"] = bool(d.get("rec")) and d["seq"] == ds
                if d["seq"]:
                    d["n"] = len(d["seq"])
    for r in rows:
        r["doms"] = [d for d in r["doms"] if d["n"] > 0]
    rows = [r for r in rows if r["doms"]]
    if not rows:
        st.warning("All domains have zero length.")
        return

    report_imgs, fasta_blocks = [], []

    def show(title, fig, fname):
        png, svg = fig_bytes(fig, "png"), fig_bytes(fig, "svg")
        plt.close(fig)
        report_imgs.append((title, png))
        st.subheader(title)
        st.image(png)
        a, b, _ = st.columns([1, 1, 5])
        a.download_button("Download PNG", png, f"{fname}.png", "image/png", key=f"p_{title}")
        b.download_button("Download SVG", svg, f"{fname}.svg", "image/svg+xml", key=f"s_{title}")

    show("Schematic (domain map)", draw_linear(rows, f"{name}: {sub}"), f"{name}_map")
    if mod == "CAR" and cfg.get("multi"):
        show("Membrane view (receptors embedded in the T-cell membrane)", receptors_cartoon(cfg), f"{name}_membrane")
    elif mod == "CAR":
        show("Membrane view (CAR embedded in the T-cell membrane)", car_cartoon(cfg), f"{name}_membrane")
    elif mod == "T cell engager":
        show("Structure view (molecule schematic)", tce_structure(cfg), f"{name}_structure")
    else:
        show("Structure view (molecule schematic)", ab_structure(cfg), f"{name}_structure")

    rec_labels = sorted({d["label"] for r in rows for d in r["doms"] if d.get("rec") and d.get("lib")})
    if rec_labels:
        notes.append("Pre-filled from memory and NOT cross-checked against a source (verify against UniProt before use): "
                     + ", ".join(rec_labels) + ".")
    if "T cell" in mod:
        notes.append("CD3ε binder VH/VL sequences come from your sequence file; choose Custom… in the CD3ε binder list to enter your own.")
    multi = bool(cfg.get("multi"))
    core = rows[:1] if (mod == "CAR" and not multi) else rows
    aa = sum(sum(d["n"] for d in r["doms"]) * r["copies"] for r in core)
    st.subheader("Summary")
    m1, m2, m3 = st.columns(3)
    lab1 = "Amino acids" + (" (all receptors)" if multi else "" if mod == "CAR" else " (all chains)")
    m1.metric(lab1, aa)
    m2.metric("Approx. mass", f"{aa * KDA:.1f} kDa")
    summ_lines = [f"{lab1}: {aa}", f"Approx. mass: {aa * KDA:.1f} kDa"]
    orf = aa * 3 + 3
    if mod == "CAR":
        if multi:
            orf = max(sum(d["n"] for d in r["doms"]) for r in rows) * 3 + 3
        lab3 = "Longest receptor ORF incl. stop" if multi else "CAR ORF incl. stop"
        m3.metric(lab3, f"{orf / 1000:.2f} kb")
        summ_lines.append(f"{lab3}: {orf / 1000:.2f} kb")
        if orf > LONG_ORF:
            st.warning("This ORF is long for lentiviral or retroviral packaging. Consider a shorter hinge or binder.")
    else:
        m3.metric("Polypeptide chains", sum(r["copies"] for r in rows))
        summ_lines.append(f"Polypeptide chains: {sum(r['copies'] for r in rows)}")
        notes.append("Mass excludes glycosylation.")
    for n in notes:
        st.caption(n)

    st.subheader("FASTA")
    plain, shown = [], False
    for r in rows:
        have = [d for d in r["doms"] if d["seq"]]
        if not have:
            continue
        pos, ann = 0, []
        for d in have:
            ann.append(f"{d['label']}:{pos + 1}-{pos + len(d['seq'])}")
            pos += len(d["seq"])
        seq = "".join(d["seq"] for d in have)
        part = "" if len(have) == len(r["doms"]) else " | PARTIAL (domains without sequence omitted)"
        head = f"{name} | {r['title']} | {len(seq)} aa | " + "; ".join(ann) + part
        plain.append(">" + head + "\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)))
        st.markdown(fasta_html(head, r["doms"]), unsafe_allow_html=True)
        fasta_blocks.append((head, r["doms"]))
        shown = True
    if shown:
        fa = "\n".join(plain) + "\n"
        with st.expander("Plain FASTA (to copy)"):
            st.code(fa, language=None)
        st.download_button("Download FASTA", fa, f"{name}.fasta", "text/plain")
    else:
        st.info("Paste sequences into the domains above to generate a FASTA with domain boundaries.")

    snap = dict(name=name, type=sub, mod=mod, aa=aa, kda=round(aa * KDA, 1), saved=datetime.date.today().isoformat(),
                rows=[dict(title=r["title"], copies=r["copies"],
                           doms=[{k_: d[k_] for k_ in ("short", "label", "n", "seq", "color", "lib", "rec")} for d in r["doms"]]) for r in rows])

    st.subheader("Saved constructs and comparison")
    saved = load_saved()
    st.caption(f"Saved constructs are kept in a file next to the app: {os.path.basename(SAVE_PATH)} (folder: {os.path.dirname(SAVE_PATH)})")
    s1, s2 = st.columns([1, 4])
    if s1.button("Save this construct"):
        saved[name] = snap
        if write_saved(saved):
            s2.success(f"Saved “{name}”. Saving again with the same name overwrites it.")
        else:
            s2.error("Could not write the save file (check folder permissions).")
        saved = load_saved()

    def add_cmp(e):
        ss["cmp"] = [x for x in ss["cmp"] if x["name"] != e["name"]] + [e]

    pick_saved = st.multiselect("Add saved constructs to the comparison", list(saved), key="cmp_sel")
    b1, b2, b3, _ = st.columns([1, 1.4, 1, 3])
    if b1.button("Add selected") and pick_saved:
        for n_ in pick_saved:
            add_cmp(saved[n_])
    if b2.button("Add current construct (unsaved)"):
        add_cmp(snap)
    if b3.button("Clear comparison"):
        ss["cmp"] = []
    if ss["cmp"]:
        st.dataframe([cmp_row(e) for e in ss["cmp"]], use_container_width=True, hide_index=True)
        st.caption("Flags (H / M / L) are the counts of High / Medium / Low developability flags for the pasted sequences.")
    else:
        st.caption("Add saved constructs, or the construct currently on screen, to line them up.")
    if saved:
        with st.expander("Manage saved constructs"):
            gone = st.multiselect("Delete saved constructs", list(saved), key="cmp_del")
            if st.button("Delete selected") and gone:
                for n_ in gone:
                    saved.pop(n_, None)
                write_saved(saved)
                ss["cmp"] = [e for e in ss["cmp"] if e["name"] not in gone]
                st.rerun()

    st.caption("Verify every domain length and sequence against UniProt or your lab's validated constructs before cloning. "
               "This is a visualization and bookkeeping aid, not a performance predictor.")

    st.subheader("Developability flags (sequence-based)")
    st.caption("Heuristic motif and property scan of the sequences you pasted. CDRs are not annotated, so variable domains "
               "(VH, VL, VHH) are treated as higher-risk throughout. It does not replace experimental assessment.")
    summ, flags = analyze(rows)
    if not summ:
        st.info("Paste sequences into the domains above to run the developability scan.")
    else:
        st.dataframe(summ, use_container_width=True, hide_index=True)
        k1, k2, k3 = st.columns(3)
        for col, sev in zip((k1, k2, k3), ("High", "Medium", "Low")):
            col.metric(f"{sev} flags", sum(f["Severity"] == sev for f in flags))
        if flags:
            st.dataframe(flags, use_container_width=True, hide_index=True)
        else:
            st.success("No motif or property flags were raised for the pasted sequences.")
        if any(len([d for d in r["doms"] if d["seq"]]) < len(r["doms"]) for r in rows):
            st.caption("Some domains have no sequence, so chain-level values (pI, charge, mass) cover only the pasted parts.")

    st.subheader("Report")
    try:
        pdf_bytes = build_report(dict(name=name, sub=sub, mod=mod), report_imgs, fasta_blocks, notes, summ_lines, summ, flags,
                                 [cmp_row(e_) for e_ in ss["cmp"]], rows)
        st.download_button("Download full report (PDF)", pdf_bytes, f"{name}_report.pdf", "application/pdf")
    except Exception as e_:
        st.error(f"Could not build the PDF report: {e_}")

