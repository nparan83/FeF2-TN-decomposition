#!/bin/bash
# fef2_R1_gonder.sh - R1 (CMS reviewer 1): pre-flight check, then submit ALL R1 jobs at once (4 DFT + 1 MC).
# Run in the FeF2 root after extracting fef2_R1_paket.tar.gz:   bash fef2_R1_gonder.sh
# Nothing is submitted if a required file is missing. Re-running resubmits (every job is resumable).
cd "$(dirname "$(readlink -f "$0")")" || exit 1
unset SUB GAPU GAPK FEF2_TESTCUT LOCALTEST KEEPWFC FEF2_KBASE FEF2_A FEF2_C FEF2_FFTBASE FEF2_CELLS FEF2_PROJ MPIRUN NK ECW ECR
bad=0
need () { for f in "$@"; do [ -e "$f" ] || { echo "### EKSIK: $f"; bad=1; }; done; }
need u_relaxed_v3.txt fef2_gen.py fef2_genB.py fef2_orbfix.py fef2_jsub.py fef2_fit.py fef2_pa.py fef2_eft.py \
     fef2_run.sh fef2_dftR1.sh fef2_gap.py fef2_R1cmp.py fef2_R1_oku.sh \
     pseudo/Fe.pbe-spn-kjpaw_psl.0.2.1.UPF pseudo/F.pbe-n-kjpaw_psl.0.1.UPF \
     v3_U4.51/c111_ud.in v3_U4.51/jsub_B_sub8.txt v7_c099/jsub_B.txt v7_c101/jsub_B.txt \
     mcB/fef2_mcB.sh mcB/fef2_mcB.py mcB/fef2_mc.py mcB/fef2_fss.py mcB/fef2_eft.py mcB/mcB_R1d.txt mcB/fef2_R1mc.py
for U in 3.0 4.0 4.51 5.0 6.0 7.0; do
  need v3_U$U/orb_target.dat v3_U$U/c111_ud.out
  M=$(sed -n 's/.*(m=\([0-9]\)).*/\1/p' v3_U$U/orb_target.dat 2> /dev/null | head -1)
  need v3_U$U/c111_ud_m${M:-X}.in
done
grep -q "wfc_clean" fef2_run.sh || { echo "### fef2_run.sh v2 degil"; bad=1; }
grep -q "wfc_clean tmp_%s_U" fef2_pa.py || { echo "### fef2_pa.py yamasi yok"; bad=1; }
grep -q "nx = round(" fef2_fit.py || { echo "### fef2_fit.py yamasi yok"; bad=1; }
python3 -m py_compile fef2_gap.py fef2_R1cmp.py fef2_pa.py fef2_fit.py mcB/fef2_R1mc.py || { echo "### python soz dizimi hatasi"; bad=1; }
bash -n fef2_dftR1.sh && bash -n fef2_run.sh || bad=1
if [ -d yedek_R1 ]; then
  echo "== yedekle fark (beklenen: fef2_run.sh v2, fef2_pa.py 1 satir + 2 yorum, fef2_fit.py 1 satir)"
  for f in fef2_run.sh fef2_pa.py fef2_fit.py; do echo "-- $f"; diff yedek_R1/$f $f | grep "^[<>]" | head -40; done
fi
[ $bad = 0 ] || { echo "### HICBIR IS GONDERILMEDI"; exit 1; }
echo "== gonderiliyor"
sbatch -J R1_gap  -t 0-06:00:00 --export=ALL,MODE=gap  fef2_dftR1.sh
sbatch -J R1_ecut -t 1-00:00:00 --export=ALL,MODE=ecut fef2_dftR1.sh
sbatch -J R1_kpt  -t 1-12:00:00 --export=ALL,MODE=kpt  fef2_dftR1.sh
sbatch -J R1_alat -t 1-00:00:00 --export=ALL,MODE=alat fef2_dftR1.sh
( cd mcB && sbatch -J R1d -t 0-08:00:00 --export=ALL,JOB=R1d fef2_mcB.sh )
sleep 2; squeue -u $USER -o "%.10i %.10j %.8T %.12l %.20S"
