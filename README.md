# meta_finemapping
Code for conducting multi-variant fine-mapping on meta-analysed data, using multiple summary LD files 

## Background

TODO

## Dependencies

This pipeline depends on (PolyFun)[], (SuSie)[], and (LDStore)[] 

### SetUp - Mostly done previously when testing PolyFun on PGC BIP data (commands copied below)

```{sh SetUp_Folder}

cd /home/coleman/MDD

mkdir PolyFun_By_Cohort_By_Cohort

cd PolyFun_By_Cohort_By_Cohort

## Adapt this markdown from summary-stat markdown
cp ../PolyFun_Susie_1/MDD_Commands.Rmd By_Cohort_Commands.Rmd

## Initialise R as below

module add 2019
module add R/3.5.1-foss-2019b

## Path to POLYFUN folder

POLYFUN=/home/coleman/Tools/polyfun/

```

