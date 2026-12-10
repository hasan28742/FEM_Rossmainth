#!/usr/bin/env bash
# run_v3.sh: Example 4, Run 03. Thesis case T45S05 run exactly as in the thesis
# (inputs byte-identical to mowry-cdm-czm/inputs/sweep/theta45/ss5; Simo-Ju CDM bulk,
# undrained Biot, Camanho CZM + contact + friction on the 45 deg fracture).
# Executable: thesis app (mowry-cdm-czm/app, unchanged) built against MOOSE configured
# with --with-derivative-size=200 (/home/hasan/projects/moose_ad200).
# Change vs v2: runs the _v2 inputs (minimum_projection_angle added to the tangential
#               mortar constraints, required by MOOSE 2026-08)
# (v2 vs v1: nounset paused during conda activate)
# Usage: ./run_v3.sh        (MOOSE=/path/to/exe, NPROC=n to override)
set -euo pipefail
cd "$(dirname "$0")/theta45/ss5"
source ~/miniforge/etc/profile.d/conda.sh
set +u; conda activate moose-build; set -u   # activation script reads unset vars
MOOSE=${MOOSE:-/home/hasan/projects/first_sm_ad200/first_sm-opt}
NPROC=${NPROC:-6}
mpiexec -n "$NPROC" "$MOOSE" -i step1_confinement_v2.i > step1_confinement.log 2>&1
mpiexec -n "$NPROC" "$MOOSE" -i step2_deviatoric_v2.i > step2_deviatoric.log 2>&1
echo "done: theta45/ss5/step2_deviatoric.csv, step2_deviatoric.e"
