#!/bin/bash
#SBATCH -p compute
#SBATCH --mem=200G
#SBATCH --job-name=CR_ref
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --time=24:00:00
#SBATCH --mail-type=ALL

source ~/mendel-nas1/programs/bashrc_files/visium.bashrc
cd $SLURM_SUBMIT_DIR # the current working directory where job was submitting

PBS_NODEFILE=$(/usr/bin/generate_pbs_nodefile)
NPROCS=`wc -l < $PBS_NODEFILE`
NNODES=`uniq $PBS_NODEFILE | wc -l`

# Run spaceranger mkref
spaceranger mkref \
            --genome Bste_1_3_Oct2026 \
            --fasta /home/rlopez-anido/mendel-nas1/bsgenome/Bste_1.3/mit_revised/bste_nuclear_mito.fasta \
            --genes /home/rlopez-anido/mendel-nas1/bsgenome/Bste_1.3/mit_revised/bste_extended_isoquant_filtered.gtf \
            --nthreads 24 \
            --memgb 700 \
