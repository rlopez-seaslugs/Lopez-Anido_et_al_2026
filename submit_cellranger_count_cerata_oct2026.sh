#!/bin/bash
#SBATCH -p compute
#SBATCH --job-name=CR_count_visium
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --time=12:00:00
#SBATCH --mem=130G
#SBATCH --error=%x-%J.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=rlopez-anido@amnh.org

source ~/mendel-nas1/programs/bashrc_files/sc.bashrc
cd $SLURM_SUBMIT_DIR # the current working directory where job was submitting 

PBS_NODEFILE=$(/usr/bin/generate_pbs_nodefile)
NPROCS=`wc -l < $PBS_NODEFILE`
NNODES=`uniq $PBS_NODEFILE | wc -l`

date

# Run cell ranger count
cellranger count --id=bssc_cerata_ste_1_3_Oct2026 \
           --description="Cerata Berghia stephanieae" \
           --transcriptome=../references/Bste_1_3_Oct2026 \
           --fastqs=../data/FASTQ \
           --sample=L128_2231 \
           --create-bam=true \
           --localcores=8 \
           --localmem=64
date

