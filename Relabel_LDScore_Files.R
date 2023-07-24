### Run as Rscript Relabel_LDScore_Files.R [ldscore file] [Hg37 file]

### Install packages - unhash if needed

install.packages("arrow")
install.packages("data.table")
install.packages("dplyr")

### Load libraries

library(arrow)
library(data.table)
library(dplyr)

### Get command line args

args <- commandArgs(trailingOnly=TRUE)

print(args)

### Read in ld score file

LDScore <- read_parquet(args[1])

### Read in build 37 file

Hg37 <- fread(args[2], data.table=F)

## Relabel Hg37 columns for merge with LDScore

~ TODO - check that these are correct – you want ONLY the BP column to have the same name across the two data tables

names(Hg37)[names(Hg37) == "CHR"] <- "chromosome"
names(Hg37)[names(Hg37) == "SNP"] <- "HG37_SNP"
names(Hg37)[names(Hg37) == "A1"] <- "HG37_A1"
names(Hg37)[names(Hg37) == "A2"] <- "HG37_A2"

### Merge LDScore with Hg37 by chromosome and position

LDScore_Hg37 <- left_join(LDScore, Hg37)

### Check all alleles are consistent

LDScore_Hg37$Check <- with(LDScore_Hg37, ifelse(is.na(A1), "MissingFirst",
                                         ifelse(is.na(HG37_A1), "MissingSecond",
                                         ifelse(A1 == HG37_A1 & A2 == HG37_A2, "Match",
                                         ifelse(A1 == HG37_A2 & A2 == HG37_A1, "A1A2Switch",
                                         ifelse(((A1 == "A" & HG37_A1 == "T") |
                                                 (A1 == "C" & HG37_A1 == "G") |
                                                 (A1 == "G" & HG37_A1 == "C") |
                                                 (A1 == "T" & HG37_A1 == "A")) &
                                                ((A2 == "A" & HG37_A2 == "T") |
                                                 (A2 == "C" & HG37_A2 == "G") |
                                                 (A2 == "G" & HG37_A2 == "C") |
                                                 (A2 == "T" & HG37_A2 == "A")), "Flip",
                                         ifelse(((A1 == "A" & HG37_A2 == "T") |
                                                 (A1 == "C" & HG37_A2 == "G") |
                                                 (A1 == "G" & HG37_A2 == "C") |
                                                 (A1 == "T" & HG37_A2 == "A")) &
                                                ((A2 == "A" & HG37_A1 == "T") |
                                                 (A2 == "C" & HG37_A1 == "G") |
                                                 (A2 == "G" & HG37_A1 == "C") |
                                                 (A2 == "T" & HG37_A1 == "A")), "FlipSwitch", "Other")))))))

## Change SNP names if needed:
# If HG37_A1 is absent, there is no entry for that SNP in Hg37 so we can skip it
# If Check == "Other" (or NA, but that shouldn't happen), alleles don't align and we don't want to change SNP name
# If SNP == HG37_SNP, no change needs to be made
# Otherwise, change SNP name

LDScore_Hg37$SNP <- with(LDScore_Hg37, ifelse(is.na(Check) | Check == "MissingSecond" | Check == "Other" | SNP == HG37_SNP, SNP, HG37_SNP))

## Filter to original column names

LDScore <- LDScore_Hg37[,names(LDScore)]

## Filter to unique rows

LDScore <- unique(LDScore)

### Write output
### !!! NOTE THAT THIS IS DESTRUCTIVE AND OVERWRITES THE ORIGINAL FILE !!!

~~ TODO: Check that the column names are needed in both file types - if not, need to have an extra argument for file type and different code as needed.

write.table(LDScore, file=args[1], col.names=T, row.names=F, quote=F)
