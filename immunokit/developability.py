"""Sequence-based heuristic developability scanner (not an experimental assay)."""
import re

import numpy as np

KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
      "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}
MASS = {"A": 71.08, "R": 156.19, "N": 114.10, "D": 115.09, "C": 103.14, "E": 129.12, "Q": 128.13, "G": 57.05,
        "H": 137.14, "I": 113.16, "L": 113.16, "K": 128.17, "M": 131.19, "F": 147.18, "P": 97.12, "S": 87.08,
        "T": 101.10, "W": 186.21, "Y": 163.18, "V": 99.13}
PKA = dict(Nt=8.6, Ct=3.6, K=10.8, R=12.5, H=6.5, D=3.9, E=4.1, C=8.5, Y=10.1)
DEAM = {"NG": ("High", "Medium"), "NS": ("Medium", "Low"), "NH": ("Medium", "Low"), "NN": ("Low", None), "NT": ("Low", None)}
ISOM = {"DG": ("High", "Medium"), "DS": ("Medium", "Low"), "DT": ("Medium", "Low"), "DD": ("Low", None), "DH": ("Low", None)}
SEV = {"High": 0, "Medium": 1, "Low": 2}


def net_charge(s, ph):
    q = 1 / (1 + 10 ** (ph - PKA["Nt"])) - 1 / (1 + 10 ** (PKA["Ct"] - ph))
    for a in "KRH":
        q += s.count(a) / (1 + 10 ** (ph - PKA[a]))
    for a in "DECY":
        q -= s.count(a) / (1 + 10 ** (PKA[a] - ph))
    return q


def calc_pi(s):
    lo, hi = 0.0, 14.0
    for _ in range(40):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if net_charge(s, mid) > 0 else (lo, mid)
    return (lo + hi) / 2


def analyze(rows):
    """Heuristic liability scan of pasted sequences. Returns (chain summary rows, flag rows)."""
    flags, summ = [], []
    for r in rows:
        have = [d for d in r["doms"] if d["seq"]]
        if not have:
            continue
        pos, chain = 0, ""
        for di, d in enumerate(have):
            s, short = d["seq"], d["short"]
            if d.get("lib"):          # standard library sequence: counted in chain properties, not scanned for liabilities
                chain += s
                pos += len(s)
                continue
            var, skip = short in ("VH", "VL", "VHH"), short in ("TM", "SP")
            base = pos

            def add(sev, issue, motif, i, note):
                flags.append({"Severity": sev, "Chain": r["title"], "Domain": d["label"], "Issue": issue, "Motif": motif,
                              "Pos (domain)": i + 1, "Pos (chain)": base + i + 1, "Note": note})

            bad = sorted(set(s) - set(KD))
            if bad:
                add("High", "Non-standard residue", "".join(bad), 0, "Letters outside the 20 standard amino acids.")
            if not skip or short == "TM":
                for m in re.finditer(r"(?=(N[^P][ST]))", s):
                    if short == "SP":
                        continue
                    add("High" if var else "Medium", "N-glycosylation motif (N-X-S/T)", m.group(1), m.start(),
                        "In variable domains this can cause heterogeneity or affect binding; in native extracellular "
                        "hinge/linker regions it may be expected.")
            if short != "SP":
                for pat, (sv, so) in DEAM.items():
                    sev = sv if var else so
                    for m in re.finditer(f"(?={pat})", s):
                        if sev:
                            add(sev, "Deamidation hotspot", pat, m.start(), "Asn deamidation can alter charge and potency.")
                for pat, (sv, so) in ISOM.items():
                    sev = sv if var else so
                    for m in re.finditer(f"(?={pat})", s):
                        if sev:
                            add(sev, "Isomerization hotspot", pat, m.start(), "Asp isomerization can alter structure and potency.")
                for m in re.finditer("(?=DP)", s):
                    add("Medium" if var else "Low", "Acid-labile bond (DP)", "DP", m.start(), "Can fragment under low pH.")
            if var:
                for m in re.finditer("M", s):
                    add("Low", "Methionine (oxidation-prone)", "M", m.start(), "Risk is higher if solvent-exposed or in a CDR.")
                c = s.count("C")
                if c % 2:
                    add("High", "Odd number of Cys (possible free thiol)", f"{c} Cys", 0, "Variable domains normally have 2 (VHH may have 4).")
                elif c not in (2, 4) or (c == 4 and short != "VHH"):
                    add("Medium", "Unusual Cys count", f"{c} Cys", 0, "Check disulfide pairing; canonical V domains have 2.")
                p = calc_pi(s)
                if p > 9.0 or p < 5.0:
                    add("Low", "Extreme domain pI", f"pI {p:.1f}", 0, "Very basic or acidic variable domains may raise nonspecific binding or clearance risk.")
            if not skip and len(s) >= 9:
                sc = [np.mean([KD[a] for a in s[i:i + 9] if a in KD] or [0]) for i in range(len(s) - 8)]
                i = 0
                while i < len(sc):
                    if sc[i] >= 1.6:
                        j = i
                        while j + 1 < len(sc) and sc[j + 1] >= 1.6:
                            j += 1
                        add("Medium" if var else "Low", "Hydrophobic stretch", s[i:j + 9], i,
                            "Possible aggregation or self-association risk (Kyte-Doolittle window of 9).")
                        i = j + 1
                    else:
                        i += 1
            if di == 0 and short != "SP" and s[0] in "QE":
                add("Low", "N-terminal Gln/Glu", s[0], 0, "Can cyclize to pyroglutamate (charge heterogeneity).")
            chain += s
            pos += len(s)
        ok = [a for a in chain if a in MASS]
        summ.append({"Chain": r["title"], "Domains with sequence": f"{len(have)} of {len(r['doms'])}", "Residues": len(chain),
                     "Mass (kDa)": round((sum(MASS[a] for a in ok) + 18.02) / 1000, 1), "pI": round(calc_pi(chain), 1),
                     "Net charge (pH 7.4)": round(net_charge(chain, 7.4), 1), "Cys": chain.count("C"),
                     "Mean hydropathy": round(float(np.mean([KD.get(a, 0) for a in chain])), 2)})
    flags.sort(key=lambda f: (SEV[f["Severity"]], f["Chain"], f["Pos (chain)"]))
    return summ, flags

