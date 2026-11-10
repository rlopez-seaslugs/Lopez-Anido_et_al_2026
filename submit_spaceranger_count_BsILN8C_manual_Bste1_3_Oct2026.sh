#!/bin/bash
#SBATCH -p  bigmem
#SBATCH --job-name=SR_visium_10B
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --time=12:00:00
#SBATCH --mem=130G
#SBATCH --error=%x-%J.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=rlopez-anido@amnh.org

source ~/mendel-nas1/programs/bashrc_files/visium.bashrc 
cd $SLURM_SUBMIT_DIR # the current working directory where job was submitting 

PBS_NODEFILE=$(/usr/bin/generate_pbs_nodefile)
NPROCS=`wc -l < $PBS_NODEFILE`
NNODES=`uniq $PBS_NODEFILE | wc -l`

date

# Run spaceranger count
spaceranger count --id=BsILN8C_manual_Bste_1_3_Oct2026 --description="Berghia stephanieae whole adult BsILN8C" --transcriptome=../references/Bste_1_3_Oct2026 --create-bam=true --fastqs=../data/usftp21.novogene.com/01.RawData/BsILN8C --image=../data/images/BsILN8C_stitched.tif --loupe-alignment ../data/images/BsILN8C_V13Y24-282-C1.json  --slide=V13Y24-282 --area=C1 --localcores=16 --localmem=128
date
