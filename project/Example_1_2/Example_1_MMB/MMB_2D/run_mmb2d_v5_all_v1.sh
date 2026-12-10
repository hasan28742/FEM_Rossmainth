#!/bin/bash
# run_mmb2d_v5_all_v1.sh
# Purpose : run the 2D MMB input mmb2d_v5.i (time step capped) for N = S = 100, 50, 25, 10 MPa in
#           parallel, serial MOOSE each.
# Outputs : mmb2d_v5_N<N>.csv, mmb2d_v5_N<N>.e (every 3rd step), mmb2d_v5_N<N>.log
# Changes : first version.
source ~/miniforge/etc/profile.d/conda.sh
conda activate moose
for N in 100 50 25 10; do
  moose -i mmb2d_v5.i N=$N Outputs/file_base=mmb2d_v5_N$N > mmb2d_v5_N$N.log 2>&1 &
done
wait
for N in 100 50 25 10; do echo "N$N: steps $(grep -c 'Solve Converged' mmb2d_v5_N$N.log), cutbacks $(grep -c 'Did NOT' mmb2d_v5_N$N.log)"; done
