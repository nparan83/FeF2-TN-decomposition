# fef2_gap.py - band gap and band-edge character of the AFM unit cell from the nscf run (R1, item 1).
# Usage (inside v8_gap_U<U>): python3 ../fef2_gap.py DIR U
#   gap   : nscf XML (tmp_gap/gap.save/data-file-schema.xml, 12x12x16 mesh); occupied bands per spin from
#           nelec and the total magnetization (AFM: nelec/2 each); VBM/CBM per spin and overall, k in 2pi/a
#   edges : PDOS (projwfc.x, tetrahedra) integrated over 1 eV below the VBM and 1 eV above the CBM:
#           shares of Fe-3d and F-2p in pdos_tot (both spins) -> Mott-Hubbard vs charge-transfer character
# ASCII only. numpy.
import sys, os, glob, re
import xml.etree.ElementTree as ET
import numpy as np
trap = lambda y, x: float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))
HA = 27.211386245988
d, U = sys.argv[1], sys.argv[2]
x = ET.parse(os.path.join(d, "tmp_gap", "gap.save", "data-file-schema.xml")).getroot()
bs = x.find("output/band_structure")
nup, ndw = int(bs.find("nbnd_up").text), int(bs.find("nbnd_dw").text)
nel = float(bs.find("nelec").text)
mt = x.find("output/magnetization/total")
M = float(mt.text) if mt is not None else 0.0
oup, odw = int(round((nel + M) / 2)), int(round((nel - M) / 2))
ks = bs.findall("ks_energies")
K = np.array([[float(v) for v in k.find("k_point").text.split()] for k in ks])
E = np.array([[float(v) for v in k.find("eigenvalues").text.split()] for k in ks]) * HA
Eu, Ed = E[:, :nup], E[:, nup:nup + ndw]
ef = bs.find("fermi_energy")
rows = []
for lab, B, no in (("up", Eu, oup), ("dw", Ed, odw)):
    iv, ic = int(np.argmax(B[:, no - 1])), int(np.argmin(B[:, no]))
    rows.append((lab, B[iv, no - 1], B[ic, no], K[iv], K[ic]))
vbm = max(r[1] for r in rows); cbm = min(r[2] for r in rows)
print("# U = %s eV  nscf %d k  nelec %.1f  M_tot %.3f  occ up/dw %d/%d  E_F %s eV" % (
    U, len(ks), nel, M, oup, odw, "%.4f" % (float(ef.text) * HA) if ef is not None else "-"))
for lab, v, c, kv, kc in rows:
    print("spin %s  VBM %8.4f eV at k=(%s)  CBM %8.4f eV at k=(%s)  gap %.4f eV" % (
        lab, v, " ".join("%.3f" % q for q in kv), c, " ".join("%.3f" % q for q in kc), c - v))
print("GAP U=%s  %.4f eV  (VBM %.4f, CBM %.4f)" % (U, cbm - vbm, vbm, cbm))
tot = glob.glob(os.path.join(d, "gap.pdos_tot"))
if tot:
    T = np.loadtxt(tot[0]); e = T[:, 0]; pt = T[:, 3] + T[:, 4]          # nspin=2: E dosup dosdw pdosup pdosdw
    def part(pat):
        s = np.zeros_like(e)
        for f in glob.glob(os.path.join(d, "gap.pdos_atm#*" + pat)):
            A = np.loadtxt(f); s += A[:, 1] + A[:, 2]
        return s
    fd, fp = part("(Fe*)_wfc#*(d)"), part("(F)_wfc#*(p)")
    for lab, lo, hi in (("valence top", vbm - 1.0, vbm + 1e-6), ("conduction bottom", cbm - 1e-6, cbm + 1.0)):
        m = (e >= lo) & (e <= hi); w = trap(pt[m], e[m])
        print("edge %-17s [%.2f, %.2f] eV: Fe-3d %.2f  F-2p %.2f  (of pdos_tot)" % (
            lab, lo, hi, trap(fd[m], e[m]) / w, trap(fp[m], e[m]) / w))
