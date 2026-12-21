# EFT and MFA Neel temperatures of the S = 2 Blume-Capel model as a function of D at fixed exchange (Fig. 7 curves).
# Run from anywhere:  python3 scripts/fef2_R1_eftcurve.py   -> data/fef2_R1_EFTcurve.csv
# Exchange sets: neutron (Sears et al., PRL 136, 226701 (2026)) and PBE+U at U_LR = 4.51 eV (data/fef2_J.dat, set B / 4).
import os, csv, numpy as np
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
src = open(os.path.join(REPO, 'mcB', 'fef2_eft.py')).read().split('if __name__')[0]
exec(src)                                                       # defines tn_eft, tn_mfa
NE = {"J1": -0.030, "J2": 0.46, "J3": 0.0, "J4": 0.005, "J7": 0.011}
LR = {"J1": 0.05893, "J2": 0.67741, "J3": 0.0005675, "J4": 0.0154225, "J7": 0.01585}
Ds = np.unique(np.r_[0.0, np.geomspace(0.1, 20, 22), 0.41, 0.82, 1.64, 3.28, 6.56])
out = os.path.join(REPO, 'data', 'fef2_R1_EFTcurve.csv')
with open(out, 'w', newline='') as f:
    w = csv.writer(f); w.writerow(["family", "D_meV", "D_over_J2", "T_EFT_K", "T_MFA_K"])
    for fam, J in (("neutron", NE), ("U4.51", LR)):
        for D in Ds:
            te = tn_eft(J, float(D), tol=0.01); tm = tn_mfa(J, float(D))[1]
            w.writerow([fam, f"{D:.4f}", f"{D / J['J2']:.4f}", f"{te:.3f}", f"{tm:.3f}"])
print('written', out)
