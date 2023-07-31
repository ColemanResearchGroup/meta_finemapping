#!/bin/bash -l
#SBATCH --time=0-48:00
#SBATCH --mail-user=john.p.vincent@kcl.ac.uk
#SBATCH --mail-type=ALL
#SBATCH --mem-per-cpu=64G
#$ -l h_vmem=4G 
#$ -V

bash \
/users/k2260831/meta_finemapping/MakeMergedCor.bash \
--rpath=/software/spackages_prod/apps/linux-ubuntu20.04-zen2/gcc-10.3.0/r-4.1.3-2auxvcz2kb57quffzg23qlb4qmiz4onp/bin \
--weights="17813 2857 215644 6660 24807 9555 5623 41864 32480 21687 5086 2651 126774 26718 41349" \
--bcors="/scratch/prj/sgdp_coleman/vincent/bcor_files_by_cohort/Hg37/summaryLD_Airwave/Airwave_chr$chromosome\_$startvalue\_$endvalue \
/scratch/prj/sgdp_coleman/vincent/bcor_files_by_cohort/Hg37/summaryLD_BASIC/BASIC_LD_chr$chromosome\_$startvalue\_$endvalue \
/scratch/prj/sgdp_coleman/vincent/bcor_files_by_cohort/Hg37/summaryLD_FinnGen/FinnGen_chr$chromosome\_$startvalue\_$endvalue \
/scratch/prj/sgdp_coleman/vincent/bcor_files_by_cohort/Hg37/summaryLD_GenScot/GenScot_chr$chromosome\_$startvalue\_$endvalue \
/scratch/prj/sgdp_coleman/vincent/bcor_files_by_cohort/Hg37/summaryLD_QIMR_AGDS/PGC_MDD_QIMR_AGDS_LD_chr$chromosome\_$startvalue\_$endvalue \
/scratch/prj/sgdp_coleman/vincent/bcor_files_by_cohort/Hg37/summaryLD_STR-STAGE/STR-STAGE_chr$chromosome\_$startvalue\_$endvalue \
/scratch/prj/sgdp_coleman/vincent/bcor_files_by_cohort/Hg37/summaryLD_iCBT/iCBT_chr$chromosome\_$startvalue\_$endvalue \
/scratch/prj/sgdp_coleman/vincent/bcor_files_by_cohort/Hg37/summaryLD_iPSYCH_MDD/iPSYCH_MDD_chr$chromosome\_$startvalue\_$endvalue \
/scratch/prj/sgdp_coleman/vincent/bcor_files_by_cohort/Hg37/summaryLD_BioVU_2/mdd_case_control_noFilter_ld_matrix_chr$chromosome\_$startvalue\_$endvalue \
/scratch/prj/sgdp_coleman/vincent/bcor_files_by_cohort/Hg37/summaryLD_mgb/mgb_chr$chromosome\_$startvalue\_$endvalue \
/scratch/prj/sgdp_coleman/vincent/bcor_files_by_cohort/Hg37/summaryLD_PREFECT_2/prefect_lj230417_chr$chromosome\_$startvalue\_$endvalue \
/scratch/prj/sgdp_coleman/vincent/bcor_files_by_cohort/Hg37/summaryLD_EXCEED/EXCEED_chr$chromosome\_$startvalue\_$endvalue \
/scratch/prj/sgdp_coleman/vincent/bcor_files_by_cohort/Hg37/summaryLD_EstBB/EstBB_chr$chromosome\_$startvalue\_$endvalue \
/scratch/prj/sgdp_coleman/vincent/bcor_files_by_cohort/Hg37/summaryLD_MOBA/MOBA_chr$chromosome\_$startvalue\_$endvalue \
/scratch/prj/sgdp_coleman/vincent/bcor_files_by_cohort/Hg37/summaryLD_MDD26/MDD26_chr$chromosome\_$startvalue\_$endvalue" \
--output=/scratch/prj/sgdp_coleman/vincent/merged_bcors_for_fine-mapping/MDD26_PLUS14_NoMVP_chr$chromosome\_$startvalue\_$endvalue \
--na2zero=TRUE \
--b37=/users/k2260831/variant_files/Variant_file_Hg37_Filtered


