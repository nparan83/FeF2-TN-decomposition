# Fig. 7 of the revised paper: Blume-Capel T_N as a function of D at fixed exchange; (a) MC, EFT, MFA; (b) EFT/MC and MFA/MC.
# Run from anywhere:  python3 figures/fig7_TN_vs_D.py   (reads data/fef2_R1_EFTcurve.csv and mcB/R1_TND.txt; writes figures/output/)
# Hard-coded reference values: measured T_N = 78.4 K (Belanger & Yoshizawa 1987), neutron D = 0.82 meV (Sears et al. 2026),
# spin-1/2 Ising ratios on the bcc lattice EFT/exact = 1.111 and MFA/exact = 1.259 (Strecka & Jascur, Acta Phys. Slovaca 65 (2015) 235).
import os, csv, matplotlib
matplotlib.use(os.environ.get('MPLBACKEND', 'Agg'))
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(REPO, 'figures', 'output'); os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9, 'legend.fontsize': 7, 'xtick.labelsize': 7,
                     'ytick.labelsize': 7, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
                     'axes.titlelocation': 'left', 'savefig.dpi': 400, 'savefig.bbox': 'tight'})
cur = {}
for r in csv.DictReader(open(os.path.join(REPO, 'data', 'fef2_R1_EFTcurve.csv'))):
    cur.setdefault(r['family'], []).append((float(r['D_meV']), float(r['T_EFT_K']), float(r['T_MFA_K'])))
mc = {}
for l in open(os.path.join(REPO, 'mcB', 'R1_TND.txt')):
    if l.startswith('#') or not l.strip(): continue
    w = l.split()
    mc.setdefault(w[0], []).append((float(w[2]), float(w[3]), float(w[5]), float(w[6]), float(w[9]), float(w[10])))
COL = {"U4.51": "#1b6fb3", "neutron": "#3d3d3d"}; MK = {"U4.51": "s", "neutron": "o"}
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={"wspace": 0.30})
for fam in ("U4.51", "neutron"):
    c = sorted(cur[fam]); m = sorted(mc[fam])
    a.plot([x[0] for x in c], [x[2] for x in c], color=COL[fam], lw=0.9, ls="--")
    a.plot([x[0] for x in c], [x[1] for x in c], color=COL[fam], lw=1.1)
    a.errorbar([x[0] for x in m], [x[2] for x in m], yerr=[x[3] for x in m], fmt=MK[fam], color=COL[fam], ms=4.5,
               mfc="white", mew=1.1, lw=0, elinewidth=0.8)
    b.plot([x[1] for x in m], [x[5] for x in m], MK[fam], color=COL[fam], ms=4.5, mfc="white", mew=1.1, ls="none")
    b.plot([x[1] for x in m], [x[4] for x in m], MK[fam], color=COL[fam], ms=4.5, ls="none")
a.axhline(78.4, color="#8a8a8a", lw=0.7, ls=":"); a.text(20, 75.5, "measured $T_N$", fontsize=7, color="#5a5a5a", ha="right", va="top")
a.axvline(0.82, color="#8a8a8a", lw=0.7, ls=":")
a.set_xscale("symlog", linthresh=0.3, linscale=0.6); a.set_xlim(-0.02, 21); a.set_ylim(62, 236)
a.set_xticks([0, 0.3, 1, 3, 10, 20]); a.set_xticklabels(["0", "0.3", "1", "3", "10", "20"])
a.set_xlabel("Single-ion anisotropy $D$ (meV)"); a.set_ylabel("$T_N$ (K)")
a.set_title("$T_N$ rises with $D$ at fixed exchange")
a.legend(handles=[Line2D([], [], color=COL["U4.51"], marker="s", mfc="white", lw=1.1, ms=4.5, label="DFT+U, $U_\\mathrm{LR}$"),
                  Line2D([], [], color=COL["neutron"], marker="o", mfc="white", lw=1.1, ms=4.5, label="neutron exchange"),
                  Line2D([], [], marker="o", color="#6b6b6b", mfc="white", ls="none", ms=4.5, label="Monte Carlo"),
                  Line2D([], [], color="#6b6b6b", lw=1.1, label="EFT"), Line2D([], [], color="#6b6b6b", lw=0.9, ls="--", label="MFA")],
         loc="upper left", handlelength=2.0)
for y, t in ((1.111, "bcc spin-½ Ising, EFT"), (1.259, "bcc spin-½ Ising, MFA")):
    b.axhline(y, color="#8a8a8a", lw=0.7, ls=":"); b.text(0.4, y + 0.003, t, fontsize=7, color="#5a5a5a", va="bottom")
b.set_xscale("symlog", linthresh=0.3, linscale=0.6); b.set_xlim(-0.03, 50)
b.set_xticks([0, 0.3, 1, 3, 10, 40]); b.set_xticklabels(["0", "0.3", "1", "3", "10", "40"])
b.set_ylim(1.05, 1.29); b.set_xlabel("$D/J_2$"); b.set_ylabel("$T_N$ / $T_N^\\mathrm{MC}$")
b.set_title("Ratios reach the bcc Ising values at large $D$")
b.legend(handles=[Line2D([], [], marker="o", color="k", ls="none", ms=4.5, label="EFT / MC"),
                  Line2D([], [], marker="o", color="k", mfc="white", ls="none", ms=4.5, label="MFA / MC")],
         loc="center", bbox_to_anchor=(0.45, 0.37), ncol=2, handlelength=1.0, columnspacing=1.2)
for ax, s in ((a, "a"), (b, "b")): ax.text(-0.18, 1.02, s, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")
fig.savefig(os.path.join(OUT, "fig7_TN_vs_D.png")); fig.savefig(os.path.join(OUT, "fig7_TN_vs_D.pdf"))
print('written', os.path.join(OUT, "fig7_TN_vs_D.png"))
