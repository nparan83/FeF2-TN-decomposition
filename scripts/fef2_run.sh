# fef2_run.sh - common functions (sourced by job scripts). ASCII only.
# v2 (R1, 20.12.2026) - cleanup rule: after a converged run (convergence + JOB DONE) only the wavefunction
#   files are deleted (*.wfc*, *.mix*, *.hub* in outdir and prefix.save/wfc*); inputs, logs, XML and the
#   charge density stay. A run that did not converge keeps its whole outdir (restart files).
#   v1 (production) deleted the whole outdir; the energies and outputs are unaffected by this change.
#   KEEPWFC=1 keeps the wavefunctions of a converged run as well.
MPIRUN=${MPIRUN:-"mpirun"}
NK=${NK:-4}
wfc_clean () {   # $@ = outdirs (glob patterns allowed by the caller)
  local d
  for d in "$@"; do
    [ -d "$d" ] || continue
    find "$d" -maxdepth 1 -type f \( -name "*.wfc*" -o -name "*.mix*" -o -name "*.hub*" \) -delete
    find "$d" -mindepth 2 -maxdepth 2 -type f -path "*.save/wfc*" -delete
  done
}
outdir_of () { sed -n "s/^ *outdir *= *'\(.*\)'.*/\1/p" $1 | head -1; }
run_one () {   # $1 = input name without .in ; skips finished runs, retries once with cg, beta 0.2, ndim 12
  local n=$1 od
  od=$(outdir_of $n.in)
  if [ -f $n.out ] && grep -q "JOB DONE" $n.out && grep -q "convergence has been achieved" $n.out; then
    echo "skip $n"; return 0; fi
  echo "run  $n  $(date +%H:%M:%S)"
  $MPIRUN pw.x -nk $NK -in $n.in > $n.out 2>&1
  if ! grep -q "convergence has been achieved" $n.out || ! grep -q "JOB DONE" $n.out; then
    echo "   retry $n with cg"
    mv $n.out ${n}_david_fail.out
    sed "s/^&ELECTRONS/\&ELECTRONS\n  diagonalization = 'cg'\n  mixing_ndim = 12/; s/mixing_beta = 0.3/mixing_beta = 0.2/; s/electron_maxstep = 300/electron_maxstep = 500/" $n.in > ${n}_cg.in
    $MPIRUN pw.x -nk $NK -in ${n}_cg.in > $n.out 2>&1
  fi
  if grep -q "convergence has been achieved" $n.out && grep -q "JOB DONE" $n.out; then
    [ -n "$KEEPWFC" ] || wfc_clean $od
    return 0
  fi
  echo "   FAIL $n (outdir kept: $od)"; return 1
}
