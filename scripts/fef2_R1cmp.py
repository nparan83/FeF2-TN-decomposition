# fef2_R1cmp.py - R1 items 2-3: exchange constants of the 8-configuration subset under numerical and lattice
# changes, against the production-setting subset (v3_U4.51/jsub_B_sub8.txt). Run in the FeF2 root (login node).
#   J(S=2) and the FM-AFM energy of every control directory, differences to the reference, the EFT Neel
#   temperature with D = 0.82 meV (fef2_eft.py tn_eft) and its shift; dlnJ/dlna, dlnJ/dlnc (central differences
#   from a x 0.99/1.01 and c x 0.99/1.01). Missing directories are reported and skipped.
# Usage: python3 fef2_R1cmp.py > R1_J_ozet.txt          ASCII only. numpy.
import os, re, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fef2_eft import tn_eft
NAMES = ("J1", "J2", "J3", "J4", "J7")
SETS = [("ref", "v3_U4.51", "jsub_B_sub8.txt", "production 90/1080 Ry, 6x6x8, a 4.6974, c 3.3082"),
        ("e110", "v8_e110", "jsub_B.txt", "110/1320 Ry"), ("k81012", "v8_k81012", "jsub_B.txt", "8x8x12 mesh"),
        ("a099", "v8_a099", "jsub_B.txt", "a x 0.99"), ("a101", "v8_a101", "jsub_B.txt", "a x 1.01"),
        ("c099", "v7_c099", "jsub_B.txt", "c x 0.99"), ("c101", "v7_c101", "jsub_B.txt", "c x 1.01")]

def jsub(fn):
    t = open(fn).read()
    J = {m.group(1): float(m.group(3)) for m in re.finditer(r"^\s+(J\d)\s+J\*S\^2 =\s+(\S+) \+- \S+ meV\s+J\(S=2\) =\s+(\S+) meV", t, re.M)}
    h = re.search(r"rms=(\S+) max=(\S+) meV/Fe\s+min overlap (\S+)", t)
    return J, (h.groups() if h else ("-", "-", "-"))

def fa(d):
    f = os.path.join(d, "jsub_FA.txt")
    if d == "v3_U4.51" or not os.path.exists(f):
        f = os.path.join(d, "c111_uu.out")
        if not os.path.exists(f): return None
        e = [float(re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)", open(os.path.join(d, n + ".out")).read(), re.M)[-1]) for n in ("c111_uu", "c111_ud")]
        return (e[0] - e[1]) * 13605.693122994 / 2
    m = re.search(r"= (\S+) meV/Fe", open(f).read()); return float(m.group(1)) if m else None

R = {}
print("# fef2_R1cmp.py  8-configuration subset (J S^2 fit, E0 + J1 J2 J3 J4 J7), J(S=2) in meV, J > 0 AFM")
print("# T_EFT: Blume-Capel S=2, D = 0.82 meV, fef2_eft.py tn_eft (tol 0.01 K)")
print("%-7s %-46s %9s %9s %9s %9s %9s %10s %9s  %s" % ("set", "what", "J1", "J2", "J3", "J4", "J7", "FA meV/Fe", "T_EFT K", "fit rms/max meV/Fe, min overlap"))
for key, d, f, what in SETS:
    fn = os.path.join(d, f)
    if not os.path.exists(fn): print("%-7s %-46s (yok: %s)" % (key, what, fn)); continue
    J, h = jsub(fn)
    if any(n not in J for n in NAMES): print("%-7s %-46s (eksik J: %s)" % (key, what, fn)); continue
    T = tn_eft(J, 0.82, tol=0.01); F = fa(d); R[key] = (J, T, F)
    print("%-7s %-46s %9.5f %9.5f %9.5f %9.5f %9.5f %10s %9.2f  %s/%s, %s" % (key, what, *[J[n] for n in NAMES], "%.4f" % F if F is not None else "-", T, *h))
if "ref" in R:
    J0, T0, F0 = R["ref"]
    print("\n# difference to ref: dJ in meV (relative in % for J2, J4, J7), dT_EFT in K and %")
    for key in ("e110", "k81012"):
        if key not in R: continue
        J, T, F = R[key]
        print("%-7s " % key + " ".join("%s %+.5f" % (n, J[n] - J0[n]) + (" (%+.2f%%)" % (100 * (J[n] / J0[n] - 1)) if n in ("J2", "J4", "J7") else "") for n in NAMES)
              + "   dFA %s   dT_EFT %+.2f K (%+.2f%%)" % ("%+.4f meV/Fe" % (F - F0) if (F is not None and F0 is not None) else "-", T - T0, 100 * (T / T0 - 1)))
    print("\n# lattice derivatives (central differences, +-1 %); J1, J3 are small: their derivatives as dJ/dln(x) in meV")
    for x, lo, hi in (("a", "a099", "a101"), ("c", "c099", "c101")):
        if lo not in R or hi not in R: print("d/dln%s: eksik" % x); continue
        Jl, Tl, _ = R[lo]; Jh, Th, _ = R[hi]
        s = []
        for n in NAMES:
            dd = (Jh[n] - Jl[n]) / 0.02
            s.append("%s %s" % (n, ("dlnJ/dln%s %+.2f" % (x, dd / J0[n])) if n in ("J2", "J4", "J7") else ("dJ/dln%s %+.4f meV" % (x, dd))))
        print("d/dln%s: " % x + "   ".join(s) + "   dlnT_EFT/dln%s %+.2f" % (x, (Th - Tl) / 0.02 / T0))
