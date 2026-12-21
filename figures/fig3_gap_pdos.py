# Fig. 3 of the revised paper: (a) spin-resolved PDOS of AFM FeF2 at U_LR = 4.51 eV; (b) indirect band gap versus U.
# Run from the repository root after extracting calc/R1_gap.tar.gz:  python3 figures/fig3_gap_pdos.py
# Reads v8_gap_U*/gap.pdos_atm#* (projwfc.x) and data/R1_gap_ozet.txt (fef2_gap.py); writes figures/output/.
# Hard-coded reference value: 3.4 eV thin-film gap (Santos-Ortiz et al., ACS Appl. Mater. Interfaces 5 (2013) 2387).
import os, glob, numpy as np, matplotlib
matplotlib.use(os.environ.get('MPLBACKEND', 'Agg'))
import matplotlib.pyplot as plt
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(REPO, 'figures', 'output'); os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9, 'legend.fontsize': 7, 'xtick.labelsize': 7,
                     'ytick.labelsize': 7, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
                     'axes.titlelocation': 'left', 'savefig.dpi': 400, 'savefig.bbox': 'tight'})
def rd(U, pat, col):
    s = e = None
    for f in glob.glob(os.path.join(REPO, f"v8_gap_U{U}", f"gap.pdos_atm#{pat}")):
        A = np.loadtxt(f); s = A[:, col] if s is None else s + A[:, col]; e = A[:, 0]
    return e, s
gaps = {}
for l in open(os.path.join(REPO, 'data', 'R1_gap_ozet.txt')):
    if l.startswith("GAP"):
        w = l.split(); gaps[float(w[1].split("=")[1])] = (float(w[2]), float(w[5].strip(",")))
vbm = gaps[4.51][1]; gap = gaps[4.51][0]
e, d_up = rd("4.51", "1(Fe1)_wfc#*(d)", 1); _, d_dw = rd("4.51", "1(Fe1)_wfc#*(d)", 2)
_, s_up = rd("4.51", "[12](Fe*)_wfc#*(s)", 1); _, s_dw = rd("4.51", "[12](Fe*)_wfc#*(s)", 2)
_, p_up = rd("4.51", "*(F)_wfc#*(p)", 1); _, p_dw = rd("4.51", "*(F)_wfc#*(p)", 2)
x = e - vbm; m = (x > -8) & (x < 6); YL = 8
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.8), gridspec_kw={"width_ratios": [1.9, 1], "wspace": 0.38})
cd, cs, cp = "#1b6fb3", "#c2410c", "#4d4d4d"
for sgn, yd in ((1, d_up), (-1, d_dw)):
    a.fill_between(x, 0, sgn * np.clip(yd, 0, YL), color=cd, alpha=0.25, lw=0)
    a.plot(x, sgn * np.clip(yd, 0, YL), color=cd, lw=1.0, label="Fe1 3d" if sgn > 0 else None)
a.plot(x, p_up / 4, color=cp, lw=0.9, ls="--", label="F 2p (per F)"); a.plot(x, -p_dw / 4, color=cp, lw=0.9, ls="--")
a.plot(x, 10 * s_up / 2, color=cs, lw=0.9, ls=":", label="Fe s (per Fe, ×10)"); a.plot(x, -10 * s_dw / 2, color=cs, lw=0.9, ls=":")
a.axhline(0, color="k", lw=0.5)
for xv in (0, gap): a.axvline(xv, color="#8a8a8a", lw=0.5)
pk = float(x[m][np.argmax(d_dw[m])])
a.annotate(f"peak {d_dw[m].max():.0f}", (pk, -YL), xytext=(pk + 0.6, -YL + 0.6), fontsize=7, arrowprops=dict(arrowstyle="-", lw=0.6))
a.set_xlim(-8, 6); a.set_ylim(-YL - 0.5, YL + 0.5)
a.set_xlabel("Energy relative to VBM (eV)"); a.set_ylabel("PDOS (states/eV)")
a.set_title(f"$U_\\mathrm{{LR}}$ = 4.51 eV: indirect gap {gap:.2f} eV")
a.text(1.75, YL - 0.3, "spin ↑", ha="center", va="top", fontsize=7); a.text(1.75, -YL / 2, "spin ↓", ha="center", va="center", fontsize=7)
a.legend(loc="lower left", handlelength=1.8, bbox_to_anchor=(0.0, 0.02))
Us = sorted(gaps); g = [gaps[u][0] for u in Us]
b.axhline(3.4, color="#6b6b6b", lw=0.8, ls="--"); b.text(7.0, 3.32, "exp. 3.4 eV (film)", ha="right", va="top", fontsize=7, color="#6b6b6b")
b.plot(Us, g, "o-", color=cd, ms=4, lw=1.0)
b.plot([4.51], [gap], "o", ms=7, mfc="none", mec="k", mew=1.0)
b.annotate("$U_\\mathrm{LR}$", (4.51, gap), xytext=(3.9, 4.2), fontsize=7, arrowprops=dict(arrowstyle="-", lw=0.6))
b.set_xlabel("$U$ (eV)"); b.set_ylabel("Band gap (eV)"); b.set_title("Gap rises with $U$"); b.margins(0.06)
for ax, s, dx in ((a, "a", -0.18), (b, "b", -0.32)): ax.text(dx, 1.02, s, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")
fig.savefig(os.path.join(OUT, "fig3_gap_pdos.png")); fig.savefig(os.path.join(OUT, "fig3_gap_pdos.pdf"))
print('written', os.path.join(OUT, "fig3_gap_pdos.png"))
