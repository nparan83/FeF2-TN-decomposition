# fef2_R1mc.py - R1 items 6-7: Blume-Capel S=2 Neel temperature as a function of D at fixed exchange
# (neutron set; U_LR = 4.51 eV set): MC (FSS) next to EFT and single-site MFA from the same parameters.
# Run inside mcB/ after:  python3 fef2_fss.py bc mcB_R1d.dat > fss_R1d.txt
# Inputs: fss_R1d.txt (new sets, L = 12/16/24), fss_bc.txt (D = 0.82, L = 16/24/32), fss_syn_all.txt (neu_Dp,
#   syn_Dlow, syn_Dhigh, L = 12/16/24); parameters from mcB_R1d.txt, mcB_focus.txt, mcB_syn.txt.
# Output (stdout, also R1_TND.txt for plotting): family set D D/J2 sizes T_MC err T_EFT T_MFA EFT/MC MFA/MC
# ASCII only. numpy.
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fef2_eft import tn_eft, tn_mfa
USE = {"fss_R1d.txt": None, "fss_bc.txt": ("neutron", "dft_U4.51_B14"), "fss_syn_all.txt": ("neu_Dp", "syn_Dlow", "syn_Dhigh")}
PAR = {}
for jf in ("mcB_R1d.txt", "mcB_focus.txt", "mcB_syn.txt"):
    if not os.path.exists(jf): continue
    for l in open(jf):
        w = l.split()
        if not w or l.startswith("#"): continue
        PAR[w[0]] = (float(w[3]), dict(zip(("J1", "J2", "J3", "J4", "J7"), map(float, w[4:9]))))
rows = []
for fn, keep in USE.items():
    if not os.path.exists(fn): print("# yok: %s" % fn); continue
    for l in open(fn):
        if l.startswith("#"): continue
        w = l.split()
        if len(w) < 7 or (keep and w[0] not in keep) or w[0] not in PAR: continue
        try: tc, err = float(w[3]), float(w[6])
        except ValueError: print("# %s: %s" % (fn, l.strip())); continue
        D, J = PAR[w[0]]
        fam = "neutron" if abs(J["J2"] - 0.46) < 1e-6 else ("U4.51" if abs(J["J2"] - 0.67741) < 1e-6 else "other")
        if fam == "other": continue
        te = tn_eft(J, D, tol=0.002); tm = tn_mfa(J, D)[1]
        rows.append((fam, D, w[0], w[2], tc, err, te, tm, J["J2"]))
rows.sort()
hd = "# %-8s %-14s %7s %6s %-9s %9s %6s %9s %9s %7s %7s" % ("family", "set", "D", "D/J2", "sizes", "T_MC", "err", "T_EFT", "T_MFA", "EFT/MC", "MFA/MC")
out = ["# fef2_R1mc.py: Blume-Capel S=2, T in K, D and J in meV; MC = FSS fit (nu = 0.63)", hd]
for fam, D, s, L, tc, err, te, tm, j2 in rows:
    out.append("  %-8s %-14s %7.3f %6.2f %-9s %9.3f %6.3f %9.2f %9.2f %7.4f %7.4f" % (fam, s, D, D / j2, L, tc, err, te, tm, te / tc, tm / tc))
open("R1_TND.txt", "w").write("\n".join(out) + "\n"); print("\n".join(out))
