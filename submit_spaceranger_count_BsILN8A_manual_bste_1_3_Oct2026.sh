#!/bin/bash
#SBATCH -p bigmem
#SBATCH --job-name=SR_visium
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --time=12:00:00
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
spaceranger count --id=BsILN8A_manual_Bste1_3_Oct2026 --description="Berghia stephanieae whole adult BsILN8A" --transcriptome=../references/Bste_1_3_Oct2026 --create-bam=true --fastqs=../data/usftp21.novogene.com/01.RawData/BsILN8A --image=../data/images/BsILN8A_stitched.tif --loupe-alignment ../data/images/BsILN8A_V13Y24-282-A1.json  --slide=V13Y24-282 --area=A1 --localcores=16 --localmem=128

date
