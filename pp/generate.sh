#!/usr/bin/env bash
set -eo pipefail
cd "$(dirname "$0")"
[[ -f elements.txt ]] || { echo "Use bash generate.sh inside work dir (Slurm --wrap)"; exit 1; }
if [[ -n ${CASTEP_ENV:-} ]]; then source "$CASTEP_ENV"; fi
set -u
exe=${CASTEP_EXE:-${MS_INSTALL_ROOT:-}/bin/castepexe.exe}
exe=$(command -v "$exe") || { echo "Set CASTEP_EXE to an executable" >&2; exit 1; }
exe=$(realpath "$exe")
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
while read -r el; do
  [[ $el =~ ^[A-Z][a-z]?$ ]] || exit 1
  for stage in atoms native_core; do
    (
      cd "$stage/$el"
      [[ ! -e run.log ]] || { echo "Use a fresh work directory"; exit 1; }
      echo "$stage/$el"
      "$exe" -dryrun "$el" >run.log 2>&1 || { if [[ $el =~ ^(N|Mo|S|O)$ && $stage == native_core && ${ALLOW_CORE_EXPORT:-0} == 1 ]] && grep -q ion_atom_pseudo_scf_test ./*.err && grep -Eq "ion_atom_resolve_pseudo_cfg:|ion_atom_ps_diag: DSYGV: not converged" ./*.err; then echo "WARNING: exported core only $el"; else tail -20 run.log; exit 1; fi; }
      files=("$el.castep" "${el}_OTF.pwave")
      if [[ $stage == atoms ]];then files+=("${el}_OTF.usp" "${el}_OTF.beta");fi
      for f in "${files[@]}"; do [[ -s "$f" ]] || { echo "Missing $PWD/$f"; exit 1; }; done
    )
  done
done < elements.txt
