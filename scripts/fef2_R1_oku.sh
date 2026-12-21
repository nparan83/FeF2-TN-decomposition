#!/bin/bash
# fef2_R1_oku.sh - R1 results: job status, summaries (gap, J controls, T_N(D)) and one archive for Colab.
# Run in the FeF2 root on the login node when the jobs have finished (~2 min):   bash fef2_R1_oku.sh
# Writes R1_gap_ozet.txt, R1_J_ozet.txt, mcB/fss_R1d.txt, mcB/R1_TND.txt and R1_sonuc.tar.gz (to PC -> Drive).
cd "$(dirname "$(readlink -f "$0")")" || exit 1
echo "== kuyruk"; squeue -u $USER -o "%.10i %.10j %.8T %.10M %.12l" | grep -E "JOBID|R1" || true
echo "== is sonlari (TAMAM / ### satirlari)"
grep -h "TAMAM\|^###\|FAIL\|dE(scf" fef2_dftR1_R1_*.out mcB/fef2_mcB_R1d_*.out 2> /dev/null
echo; echo "== 1) bant araligi (v8_gap_U*/gap_ozet.txt)"
for d in v8_gap_U*; do [ -s $d/gap_ozet.txt ] && { echo "# $d"; cat $d/gap_ozet.txt; } || echo "# $d: gap_ozet yok"; done | tee R1_gap_ozet.txt
echo; echo "== 2-3) J kontrolleri"
grep -l "PA_FAIL" v8_*/pa_*.log 2> /dev/null | sed 's/^/### PA_FAIL: /'
python3 fef2_R1cmp.py | tee R1_J_ozet.txt
echo; echo "== 6-7) T_N(D), Monte Carlo"
if [ -s mcB/mcB_R1d.dat ]; then
  ( cd mcB && echo "satir: $(grep -vc '^#' mcB_R1d.dat) / 1332" && python3 fef2_fss.py bc mcB_R1d.dat > fss_R1d.txt && cat fss_R1d.txt && python3 fef2_R1mc.py )
else echo "mcB/mcB_R1d.dat yok"; fi
L=$(ls -d R1_gap_ozet.txt R1_J_ozet.txt mcB/fss_R1d.txt mcB/R1_TND.txt mcB/mcB_R1d.dat mcB/mcB_R1d.txt \
     v8_gap_U*/gap_ozet.txt v8_gap_U*/gap.dos v8_gap_U*/gap.pdos_* v8_gap_U*/scf.out v8_gap_U*/nscf.out \
     v8_*/jsub_*.txt v8_*/genB_info.txt v8_*/orb_target.dat v8_*/pa_*.log v8_*_fft_base.txt \
     fef2_dftR1_R1_*.out mcB/fef2_mcB_R1d_*.out 2> /dev/null)
tar czf R1_sonuc.tar.gz $L && echo && echo "== R1_sonuc.tar.gz: $(du -h R1_sonuc.tar.gz | cut -f1), $(echo $L | wc -w) dosya, md5 $(md5sum R1_sonuc.tar.gz | cut -c1-12)"
