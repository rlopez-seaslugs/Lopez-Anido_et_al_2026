#!/bin/bash
#SBATCH -p compute
#SBATCH --job-name=SR_visium
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --mem=130G
#SBATCH --time=15:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=rlopez-anido@amnh.org

source ~/mendel-nas1/programs/bashrc_files/visium.bashrc 
cd $SLURM_SUBMIT_DIR # the current working directory where job was submitting 

PBS_NODEFILE=$(/usr/bin/generate_pbs_nodefile)
NPROCS=`wc -l < $PBS_NODEFILE`
NNODES=`uniq $PBS_NODEFILE | wc -l`

date

# Run spaceranger count
spaceranger count --id=BsILN10A_manual_Bste_1_3_Oct2026 --description="Berghia stephanieae cerata BsILN10A" --transcriptome=../references/Bste_1_3_Oct2026 --fastqs=../data/usftp21.novogene.com/01.RawData/BsILN10A --create-bam=true --image=../data/images/BsILN10A_stitched.tif --slide=V13Y24-279 --area=A1 --loupe-alignment=../data/images/BsILN10A_V13Y24-279-A1.json  --localcores=16 --localmem=128

date
