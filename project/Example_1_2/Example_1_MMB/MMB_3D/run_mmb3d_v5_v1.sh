#!/bin/bash
# run_mmb3d_v5_v1.sh
# Purpose : run the 3D MMB (half width, mmb3d_v5.i, N = S = 25 MPa) on 8 MPI ranks (about 33 min).
# Outputs : mmb3d_v5_out.csv, mmb3d_v5_exo.e, run_v5.log
# Changes : first version.
source ~/miniforge/etc/profile.d/conda.sh
conda activate moose
mpiexec -n 8 moose -i mmb3d_v5.i > run_v5.log 2>&1
echo "steps $(grep -c 'Solve Converged' run_v5.log), cutbacks $(grep -c 'Did NOT' run_v5.log)"
