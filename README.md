# FeF2-TN-decomposition

[![DOI](https://zenodo.org/badge/1456473878.svg)](https://doi.org/10.5281/zenodo.24361610)

Data and code for

> N. Paran, *Separating the errors of a first-principles Néel temperature: DFT+U exchange, effective-field theory and Monte Carlo for FeF₂*, submitted to Computational Materials Science (revised version, COMMAT-D-26-05231).

**Version 1.1.0** adds the calculations of the revision: band gap and projected densities of states at U = 3–7 eV, cutoff and k-mesh convergence of all exchange constants, exchange constants with a scaled by ±1%, and the Néel temperature as a function of the single-ion anisotropy D (Section "Revision (v1.1.0)" below). Table and figure numbers below refer to the revised article.

Every number in the tables and figures of the article is produced from the files in this repository by the scripts listed below. The DFT calculations were run with Quantum ESPRESSO 7.2 on the TRUBA cluster (TÜBİTAK ULAKBİM); the Monte Carlo and EFT codes need only Python 3 with NumPy, and the figure scripts also need Matplotlib.

## Layout

| Folder | Contents |
|---|---|
| `calc/` | One compressed archive per calculation directory, with every Quantum ESPRESSO input (`*.in`) and output (`*.out`) and the small text files written next to them (orbital targets, configuration lists, fit results). Wavefunctions, charge densities and scratch directories are not included. Extract all archives in the repository root with `for f in calc/*.tar.gz; do tar xzf "$f"; done`. |
| `scripts/` | DFT input generation, orbital control, fitting, quality control, Monte Carlo (stage-3 runs) and EFT codes, and the SLURM job scripts. |
| `data/` | Derived data: fitted exchange constants, fit logs, EFT/MFA table, stage-3 Monte Carlo data and summaries, linear-response U, convergence and quality-control tables. |
| `mcB/` | Final Monte Carlo analysis: job files, raw Binder-cumulant data, finite-size-scaling (FSS) fits, autocorrelation times, validation, synthetic test sets and the script that prints Tables 3–4 and Section 3.4–3.5 numbers. |
| `mcDC/` | Heisenberg runs with the anisotropy mapped as D → 0.875 D (Section 3.5). |
| `figures/` | Scripts for Figs. 1–7 and the graphical abstract (output in `figures/output/`). |
| `MANIFEST.txt` | MD5 checksums of all files. |

Pseudopotentials are not included: `Fe.pbe-spn-kjpaw_psl.0.2.1.UPF` and `F.pbe-n-kjpaw_psl.0.1.UPF` from PSlibrary (`scripts/fef2_setup.sh` downloads them).

## Calculation directories (`calc/`)

| Archive | Article | Contents |
|---|---|---|
| `S1` | Sections 2.1, 3.1 | AFM unit cell relaxed at U = 4 eV from the five minority-orbital starting points; `S1/orb_relax.dat` lists energy, orbital and u of each solution. The lowest one gives the common geometry, `data/u_relaxed_v3.txt` (u = 0.3008929724). |
| `CV3` | Section 2.1 | Cut-off and k-mesh convergence and supercell consistency in the target orbital state; summary `data/conv_CV3.txt`. |
| `geomchk` | Section 3.4 | Relaxation of u at U_LR; with `geom_dj` outputs in `top_level` (`fef2_gdj_*.out`): change of FM−AFM energy (−0.19%). |
| `v3_U3.0` … `v3_U7.0`, `v3_U4.51` | Sections 2.2–2.3, 3.1–3.2, Table 1, Fig. 4 | Production energy mapping: 14 collinear configurations per U in 1×1×1, 1×1×2, 2×1×1, 2×1×2 and 2×2×1 cells (`configs.dat`), the c111_ud orbital scans (`*_m1` … `*_m5`), the per-Fe orbital probes and `orb_target.dat`. |
| `hp_U5.00`, `hp_U4.44`, `hp_U4.53` | Section 2.4 | Self-consistent DFPT (hp.x) iterations for U with ortho-atomic projectors; summary `data/hp_scf.dat` (U_LR = 4.51 eV). |
| `atom` | Section 2.4, 3.2, Tables 1–2 | Same with non-orthogonalized atomic projectors (`atom/hp_scf.dat`, U = 2.91 eV) and the eight-configuration fit at that U (`atom/v7a_U2.91/jsub_B.txt`). |
| `v7_113` | Section 2.3, Table 2 | 1×1×3 cell: J₂ and J₅ separately, J₁ + 4J₄ + J₆ (`v7_113/jsub_113.txt`). |
| `v7_c099`, `v7_c101` (+ `_fft`) | Section 3.2, Table 2 | Eight-configuration fits with c scaled by 0.99 and 1.01 (`jsub_B.txt`); `_fft` = FFT-grid probes. |
| `v7_lat_SR`, `v7_lat_BK` | Section 2.1, Table 2 | FM−AFM with the lattice constants of Stout & Reed and of Baur & Khan (`jsub_FA.txt`). |
| `sub_test` | Section 2.3 | Configuration-subset (selection-bias) test of the U = 3 eV fit (`sub_test/sub_fit.log`). |
| `top_level` | — | Job logs and calculations run in the top directory. |

The superseded first production rounds (directories S0 and U3.0–U7.0, run before per-Fe orbital control in a metastable orbital state) are not part of the article and are not included.

## Where each result comes from

| Article item | Data file(s) | Produced by |
|---|---|---|
| Fig. 1 | — (geometry of Section 2.1) | `figures/fig1_structure.py` |
| Exchange constants, Table 1, Fig. 4 | `data/fit_v4b.log` (U = 3–7 eV), `data/fit_uhp.log` (U_LR), collected in `data/fef2_J.dat` (J·S², set B = J₁–J₄ + J₇) | `scripts/fef2_fit.py` on the outputs in `calc/v3_U*` |
| Orbital control and quality checks (Section 2.2: overlaps, moments, −TS) | `data/qcB_summary.txt`, `data/qcB_energies.txt`, `data/runs_v3*.log` | `scripts/fef2_orbfix.py`, `scripts/fef2_pa.py`, `scripts/fef2_qcB.py` |
| Control calculations (Section 2.3, Table 2) | `jsub_*.txt` in `calc/v7_*`, `calc/atom`, `v3_U4.51/jsub_B_sub8.txt` | `scripts/fef2_genB.py`, `scripts/fef2_jsub.py`, `scripts/fef2_dftB.sh` |
| U_LR (Section 2.4) | `data/hp_scf.dat`, `atom/hp_scf.dat` (in `calc/atom`) | `scripts/fef2_hp.sh` |
| MFA and EFT T_N (Tables 3–4) | `data/fef2_eft.txt`, `mcB/fef2_eftB.txt` | `scripts/fef2_eft.py`, `mcB/fef2_mkjobsB.py` |
| Monte Carlo raw data | `data/fef2_mcfine.dat` (stage 3), `mcB/mcB_*.dat` (final runs), `mcDC/fef2_mcfine.dat` | `scripts/fef2_mc.py`, `scripts/fef2_mcfine.py`, `mcB/fef2_mcB.py` |
| Monte Carlo T_N by finite-size scaling (Tables 3–4, Fig. 5) | `mcB/fss_bc.txt`, `mcB/fss_syn_all.txt`, `mcB/fss_heis082.txt`, `mcB/fss_heisDC.txt`, `mcB/fss_d0.txt`, `mcB/fss_val.txt` | `mcB/fef2_fss.py` |
| Autocorrelation times (Section 2.6) | `mcB/tau.dat`, `mcB/tau_sum.txt` | `mcB/fef2_tau.py` |
| Tables 3–4, decomposition and neutron-parameter errors (Section 3.4), Section 3.5, bcc Ising validation | `mcB/tabB.txt` | `mcB/fef2_tabB.py` |
| Figs. 2, 4, 5, 6 and the decomposition printout | `data/`, `mcB/fss_bc.txt` | `figures/figs2_4_S1.py` (written for the first version, where these were Figs. S1, 2, 3 and 4) |
| Graphical abstract | `data/fef2_eft.txt`, `mcB/fss_bc.txt` | `figures/graphical_abstract.py` |

Older fit logs in `data/` (`fit_v3*.log`, `fit_v4.log`) are intermediate rounds before all configurations were in the target orbital state; the article uses `fit_v4b.log` and `fit_uhp.log` only. The neutron parameters (Sears et al., Phys. Rev. Lett. 136, 226701 (2026)) and the experimental T_N = 78.418 K (Belanger & Yoshizawa, Phys. Rev. B 35, 4823 (1987)) are the only numbers entered by hand; they appear in `scripts/fef2_mcrun.py`, `scripts/fef2_eft.py` and the figure scripts.

The out-of-sample test of Section 2.3 uses configurations computed for a separate study that is not yet published; their energies are available from the author on request.

## Reproducing

```bash
python3 figures/fig1_structure.py
python3 figures/figs2_4_S1.py          # prints MFA/EFT/MC T_N and the factorization 1.520 = 1.342 x 1.079 x 1.050
python3 figures/graphical_abstract.py
for f in calc/*.tar.gz; do tar xzf "$f"; done
cd mcB && python3 fef2_tabB.py          # reproduces mcB/tabB.txt
```

`fef2_tabB.py` needs the extracted `calc/` archives only for its sections 7–8 (control calculations); sections 1–6 run from `mcB/` alone.

## How to cite

Data set (Zenodo): N. Paran, *Data and code for: Separating the errors of a first-principles Néel temperature: DFT+U exchange, effective-field theory and Monte Carlo for FeF2*, Zenodo, https://doi.org/10.5281/zenodo.24361610 (all versions); v1.0.0, the version submitted with the article: https://doi.org/10.5281/zenodo.24361611.

## License

MIT (see `LICENSE`).

## Revision (v1.1.0)

All jobs were submitted together on TRUBA with `scripts/fef2_R1_gonder.sh`; `scripts/fef2_R1_oku.sh` collects the summaries. Production settings are unchanged (QE 7.2, PBE+U with ortho-atomic projectors, 90/1080 Ry, 6×6×8 k-mesh, room-temperature lattice).

| Archive / file | Article | Contents |
|---|---|---|
| `calc/R1_gap.tar.gz` (`v8_gap_U3.0` … `v8_gap_U7.0`) | Section 3.1, Fig. 3, Table 5 | AFM unit cell: scf with the production input, then nscf on a Γ-centred 12×12×16 mesh (tetrahedron method), `dos.x` and `projwfc.x`; summary `data/R1_gap_ozet.txt` (gap, band-edge positions and characters) from `scripts/fef2_gap.py`. |
| `calc/R1_conv.tar.gz` (`v8_e110`, `v8_k81012`) | Section 2.1, Table 2 | Eight-configuration set at U_LR with 110/1320 Ry and with an 8×8×12 k-mesh (`jsub_B.txt`, `jsub_FA.txt`). |
| `calc/R1_alat.tar.gz` (`v8_a099`, `v8_a101`) | Sections 2.5, 3.2, Table 2 | Eight-configuration set with a scaled by 0.99 and 1.01 at fixed c. |
| `data/R1_J_ozet.txt` | Table 2, Sections 2.5 and 3.2 | Control table, EFT shifts, d ln J/d ln a and d ln J/d ln c, from `scripts/fef2_R1cmp.py`. |
| `mcB/mcB_R1d.txt`, `mcB/mcB_R1d.dat`, `mcB/fss_R1d.txt`, `mcB/R1_TND.txt` | Section 3.4, Section 4.1, Fig. 7 | Monte Carlo T_N(D) for the neutron and U_LR sets (L = 12/16/24, 4 replicas, 1332 runs), finite-size-scaling fits (`mcB/fef2_fss.py`) and the T_N(D) table with EFT and MFA ratios (`mcB/fef2_R1mc.py`). |
| `data/fef2_R1_EFTcurve.csv` | Fig. 7 | EFT and MFA T_N on 28 values of D per set, from `scripts/fef2_R1_eftcurve.py`. |
| `data/fef2_dftR1_R1_*.out`, `mcB/fef2_mcB_R1d_*.out` | — | SLURM job logs. |

Figures: `figures/fig3_gap_pdos.py` (Fig. 3; run after extracting `calc/R1_gap.tar.gz` in the repository root) and `figures/fig7_TN_vs_D.py` (Fig. 7).

Changed scripts: `scripts/fef2_run.sh` and `scripts/fef2_pa.py` now delete only wavefunction files after a converged run (inputs, logs, XML and charge densities are kept; nothing is deleted after a failed run). `scripts/fef2_fit.py` rounds the supercell size to an integer when assigning sublattices; with a scaled by 0.99 the old line assigned some Fe of doubled cells to the wrong sublattice. At the production lattice the ratio is already an integer, so all earlier fits are unchanged.
