#!/bin/bash
#SBATCH -J fef2_dftR1
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=1-00:00:00
#SBATCH --output=fef2_dftR1_%x_%j.out
# R1 (CMS COMMAT-D-26-05231, reviewer 1) DFT controls. U = 4.51 eV unless stated, v3 geometry, production
# settings (90/1080 Ry, 6x6x8, conv 1e-10, MV 0.005 Ry), per-Fe orbital control. Resumable: resubmit the same
# command. Submit from the FeF2 root (all four at once: bash fef2_R1_gonder.sh):
#   sbatch -J R1_<mode> --export=ALL,MODE=<mode> fef2_dftR1.sh
#   MODE=gap   item 1: band gap and PDOS of the AFM unit cell at U = 3.0 4.0 4.51 5.0 6.0 7.0 (v8_gap_U<U>):
#              scf from the production input of the target orbital (v3_U<U>/c111_ud_m<M>.in; energy must equal
#              v3_U<U>/c111_ud.out), nscf 12x12x16 tetrahedra_opt (nbnd 48), dos.x, projwfc.x
#   MODE=ecut  item 3: J1..J7 from the 8-configuration subset at 110/1320 Ry (v8_e110; FFT grid from a probe)
#   MODE=kpt   item 3: same subset with the 8x8x12 mesh of the 6-atom cell at 90/1080 Ry (v8_k81012)
#   MODE=alat  item 2: same subset at a x 0.99 and a x 1.01, c fixed (v8_a099, v8_a101): with v7_c099/c101
#              this gives dlnJ/dlna and dlnJ/dlnc for any measured low-temperature lattice
# Reference for ecut/kpt/alat: v3_U4.51/jsub_B_sub8.txt (same 8 configurations, production settings).
# Cleanup: fef2_run.sh v2 (only wavefunctions are deleted, and only after convergence / the last step using them).
export OMP_NUM_THREADS=1
if [ -z "$LOCALTEST" ]; then
module purge
module load comp/oneapi/2023
module load lib/hdf5/1.14.3-oneapi-2023.0
module load apps/espresso/7.2-oneapi-2023.0
fi
cd ${SLURM_SUBMIT_DIR:-.}
. ./fef2_run.sh
type wfc_clean > /dev/null 2>&1 || { echo "### fef2_run.sh v2 degil (wfc_clean yok)"; exit 1; }
python3 -c "import numpy" || { echo "### NUMPY YOK"; exit 1; }
[ -s u_relaxed_v3.txt ] || { echo "### u_relaxed_v3.txt YOK"; exit 1; }
UF=$(cat u_relaxed_v3.txt)
# SUB, GAPU, GAPK, FEF2_TESTCUT, LOCALTEST: local tests only (fef2_R1_gonder.sh unsets them)
SUB=${SUB:-"c111_uu c111_ud c112_uudd c112_uuud c211_uudd c211_uuud c212_uudddduu c221_uudddduu"}
target_dir () {      # inside a config dir: c111_ud m-scan -> orb_target.dat (skipped if present)
  [ -s orb_target.dat ] && return 0
  [ -f c111_ud_m1.in ] || python3 ../fef2_orbfix.py plan
  for m in 1 2 3 4 5; do run_one c111_ud_m$m; done
  python3 ../fef2_orbfix.py target > orb_target.log || { echo "### TARGET YOK $(pwd)"; return 1; }
}
do_list () {         # inside a config dir: every config -> check, else per-Fe probe search
  for f in "$@"; do
    if python3 ../fef2_orbfix.py check $f; then echo "ok   $f"; continue; fi
    python3 ../fef2_pa.py search $f
  done
}
fftprobe () {        # $1 = probe dir, $2 = fft_base file; env FEF2_A/FEF2_C, ECW, ECR
  [ -s $2 ] && return 0
  FEF2_FFTBASE=none python3 fef2_genB.py 4.51 $UF $ECW $ECR $1 c111_ud > /dev/null
  ( cd $1 && sed 's/electron_maxstep = 300/electron_maxstep = 1/' c111_ud.in > p.in && $MPIRUN pw.x -nk $NK -in p.in > p.out 2>&1; wfc_clean tmp_* )
  python3 - $1/p.out $2 $ECW $ECR << 'PY'
import re, sys
t = open(sys.argv[1]).read()
d = re.search(r"Dense\s+grid:.*?FFT dimensions:\s*\(\s*(\d+),\s*(\d+),\s*(\d+)\)", t)
s = re.search(r"Smooth\s+grid:.*?FFT dimensions:\s*\(\s*(\d+),\s*(\d+),\s*(\d+)\)", t) or d
if not d: sys.exit("### FFT boyutu bulunamadi: " + sys.argv[1])
open(sys.argv[2], "w").write("%s %s %s %s %s %s %s %s\n" % ((sys.argv[3], sys.argv[4]) + d.groups() + s.groups()))
print("fft_base", sys.argv[2], open(sys.argv[2]).read().strip())
PY
}
subset () {          # $1 = dir (inputs already written): orbital target, configs, fit
  ( cd $1 && target_dir && do_list $SUB && python3 ../fef2_jsub.py B $SUB | tee jsub_B.txt && python3 ../fef2_jsub.py FA | tee jsub_FA.txt )
}
gap_one () {         # inside v8_gap_U<U>: $1 = U, $2 = target m
  run_one scf || return 1
  python3 - ../v3_U$1/c111_ud.out scf.out << 'PY' || { echo "### U=$1: scf enerjisi uretimden farkli (orbital durumu?)"; return 1; }
import re, sys
e = [float(re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)", open(f).read(), re.M)[-1]) for f in sys.argv[1:3]]
d = (e[1] - e[0]) * 13605.693122994 / 2
print("dE(scf - production c111_ud) = %.5f meV/Fe" % d); sys.exit(0 if abs(d) < 0.01 else 1)
PY
  [ -s scf_data-file-schema.xml ] || cp tmp_gap/gap.save/data-file-schema.xml scf_data-file-schema.xml
  if ! grep -q "JOB DONE" nscf.out 2> /dev/null; then
    python3 - << 'PY' || return 1
import re, os
t = open("scf.in").read()
t = t.replace("calculation = 'scf'", "calculation = 'nscf'")
t, n1 = re.subn(r"\n  starting_ns_eigenvalue\([^\n]*", "", t)
t, n2 = re.subn(r"  occupations = 'smearing'\n  smearing = 'mv'\n  degauss = [^\n]*\n", "  occupations = 'tetrahedra_opt'\n  nbnd = 48\n", t)
t, n3 = re.subn(r"K_POINTS automatic\n[^\n]*", "K_POINTS automatic\n%s 0 0 0" % os.environ.get("GAPK", "12 12 16"), t)
assert n1 == 10 and n2 == 1 and n3 == 1, ("nscf.in", n1, n2, n3)
open("nscf.in", "w").write(t)
PY
    $MPIRUN pw.x -nk $NK -in nscf.in > nscf.out 2>&1
    grep -q "JOB DONE" nscf.out || { echo "### U=$1: nscf bitmedi (outdir korundu)"; return 1; }
  fi
  printf "&DOS\n  prefix = 'gap'\n  outdir = './tmp_gap'\n  fildos = 'gap.dos'\n  Emin = -30.0\n  Emax = 20.0\n  DeltaE = 0.01\n/\n" > dos.in
  printf "&PROJWFC\n  prefix = 'gap'\n  outdir = './tmp_gap'\n  filpdos = 'gap'\n  Emin = -30.0\n  Emax = 20.0\n  DeltaE = 0.01\n/\n" > projwfc.in
  grep -q "JOB DONE" dos.out 2> /dev/null || $MPIRUN -np 1 dos.x -in dos.in > dos.out 2>&1
  grep -q "JOB DONE" projwfc.out 2> /dev/null || $MPIRUN projwfc.x -nk $NK -in projwfc.in > projwfc.out 2>&1
  grep -q "JOB DONE" projwfc.out || { echo "### U=$1: projwfc bitmedi (outdir korundu)"; return 1; }
  wfc_clean tmp_gap
  python3 ../fef2_gap.py . $1 | tee gap_ozet.txt
}
case $MODE in
gap)
  for U in ${GAPU:-3.0 4.0 4.51 5.0 6.0 7.0}; do
    S=v3_U$U; D=v8_gap_U$U
    [ -s $S/orb_target.dat ] || { echo "### $S/orb_target.dat YOK"; continue; }
    M=$(sed -n 's/.*(m=\([0-9]\)).*/\1/p' $S/orb_target.dat | head -1)
    mkdir -p $D
    [ -f $D/scf.in ] || sed "s/^  prefix = .*/  prefix = 'gap'/; s#^  outdir = .*#  outdir = './tmp_gap'#" $S/c111_ud_m$M.in > $D/scf.in
    echo "== gap U=$U (target m=$M)"; ( cd $D && gap_one $U $M )
  done ;;
ecut)
  export ECW=110 ECR=1320; D=v8_e110
  fftprobe ${D}_fft ${D}_fft_base.txt || exit 1
  [ -d $D ] || FEF2_FFTBASE=${D}_fft_base.txt python3 fef2_genB.py 4.51 $UF $ECW $ECR $D $SUB
  subset $D ;;
kpt)
  export ECW=90 ECR=1080; D=v8_k81012
  [ -s ${D}_fft_base.txt ] || python3 - v3_U4.51/c111_ud.in ${D}_fft_base.txt << 'PY' || exit 1
import re, sys
t = open(sys.argv[1]).read(); g = dict(re.findall(r"^\s*(nr[123]s?)\s*=\s*(\d+)", t, re.M))
open(sys.argv[2], "w").write("90 1080 " + " ".join(g[k] for k in ("nr1", "nr2", "nr3", "nr1s", "nr2s", "nr3s")) + "\n")
print("fft_base (production)", open(sys.argv[2]).read().strip())
PY
  [ -d $D ] || FEF2_KBASE=8,8,12 FEF2_FFTBASE=${D}_fft_base.txt python3 fef2_genB.py 4.51 $UF $ECW $ECR $D $SUB
  subset $D ;;
alat)
  export ECW=90 ECR=1080
  for X in "a099 0.99" "a101 1.01"; do
    set -- $X; D=v8_$1; AA=$(python3 -c "print('%.6f' % (4.6974 * $2))")
    export FEF2_A=$AA
    fftprobe ${D}_fft ${D}_fft_base.txt || exit 1
    [ -d $D ] || FEF2_FFTBASE=${D}_fft_base.txt python3 fef2_genB.py 4.51 $UF $ECW $ECR $D $SUB
    unset FEF2_A
    subset $D
  done ;;
*) echo "### MODE = gap | ecut | kpt | alat"; exit 1 ;;
esac
echo "### DFTR1 $MODE TAMAM $(date)"
