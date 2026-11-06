#!/bin/bash
#SBATCH --account=bebamath
#SBATCH --nodes=1
#SBATCH --ntasks=10                    # 3 parallel tasks
#SBATCH --cpus-per-task=8            # Each task uses 8 CPUs
#SBATCH --output=contact.%j.out
#SBATCH --error=contacts.%j.err
#SBATCH --time=12:00:00
#SBATCH --partition=cpu-genoa

BIN=/scratch/usr/bebamath/sda_flex-7test/bin
export BIN
for i in {1..20};do
       $BIN/trajectory2dcd traj_sim$i traj_sim$i.dcd -input sda_nc52_2.in -gen_initial_pdb traj_sim$i.pdb
       python write_chains.py -in traj_sim$i.pdb -out mod_sim$i.pdb
       python convert2xtc.py -top mod_sim$i.pdb -traj traj_sim$i.dcd -out new_sim$i.xtc
       rm traj_sim$i.dcd
       rm traj_sim$i.pdb
done

# Load Conda environment
echo "Script started at: $(date)"
conda activate mdanalysis

# Run scripts in parallel with 8 CPUs each

for i in {1..20}; do
    srun --exclusive \
         --ntasks=1 \
         --cpus-per-task=8 \
         python contact_calculation.py \
         --topology mod_sim${i}.pdb \
         --trajectory new_sim${i}.xtc \
         --traj_number ${i} &

    # After launching 10 jobs, wait for them all
    if (( i % 10 == 0 )); then
        echo "Waiting for batch $((i/10))..."
        wait
        echo "Batch $((i/10)) finished at: $(date)"
    fi
done

# Wait for any remaining jobs if total isn't a multiple of 10
wait

echo "All simulations finished at: $(date)"

