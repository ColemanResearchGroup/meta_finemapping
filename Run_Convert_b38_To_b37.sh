#!/bin/bash -l
#SBATCH --time=0-48:00
#SBATCH --mail-user=john.p.vincent@kcl.ac.uk
#SBATCH --mail-type=ALL
#SBATCH --mem-per-cpu=1G

#$ -V

### Load R

module add r/4.1.3-gcc-10.3.0-withx-rmath-standalone-python3+-chk-version

### Run script

bcor=$1
Hg38=/scratch/prj/sgdp_coleman/MDD_Finemapping/Variant_file_Hg38_Filtered
Hg37=/scratch/prj/sgdp_coleman/MDD_Finemapping/Variant_file_Hg37_Filtered
output=$2

Rscript /scratch/prj/sgdp_coleman/MDD_Finemapping/meta_finemapping/Convert_b38_To_b37.R \
    $bcor \
    $Hg38 \
    $Hg37 \
    $output
