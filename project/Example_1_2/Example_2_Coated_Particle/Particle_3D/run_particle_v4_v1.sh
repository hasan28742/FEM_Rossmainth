#!/bin/bash
# run_particle_v4_v1.sh
# Purpose : run particle_v4.i (coated-particle debonding, Camanho law in MOOSE); about 2 h 8 min on 8 ranks.
# Run     : ./run_particle_v4_v1.sh   (from this folder; writes particle_v4_out.csv / .e and run_particle_v4.log)
source ~/miniforge/etc/profile.d/conda.sh
conda activate moose
if [ 8 -gt 1 ]; then
  mpiexec -n 8 moose -i particle_v4.i > run_particle_v4.log 2>&1
else
  moose -i particle_v4.i > run_particle_v4.log 2>&1
fi
echo "exit code $?; see run_particle_v4.log"
