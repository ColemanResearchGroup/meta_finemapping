### Run as Rscript Make_Duplicates_Unique.R [Combined .snps file] [Hg37 file]

### Load libraries

library(data.table)
library(dplyr)

### Get command line args

args <- commandArgs(trailingOnly=TRUE)

print(args)


### Read in .snps, inherit names from BCor_Identifiers

SNPs <- fread(args[1], data.table=F, head=F)
names(SNPs) <- c("rsid", "position", "chromosome", "allele1", "allele2", "LBlock", "Zline", "Lrsid", "Lchr", "La1", "La2")

## Chromosome is character

SNPs$chromosome <- as.character(SNPs$chromosome)


### Read in build 37 file

Hg37 <- fread(args[2], data.table=F)

## Relabel columns for merge with BCor_Identifiers

names(Hg37)[names(Hg37) == "CHR"] <- "chromosome"
names(Hg37)[names(Hg37) == "BP"] <- "position"

## Chromosome is character

Hg37$chromosome <- as.character(Hg37$chromosome)


### Merge SNPs with Hg37 by chromosome and position

SNPs_Hg37 <- left_join(SNPs, Hg37)


### Check all entries in SNPs_Hg37 have a SNP name

if(sum(is.na(SNPs_Hg37$SNP)) > 0){

    print("Entries in BCor not present in variant list!")

}


### Check all alleles are consistent

SNPs_Hg37$Check <- with(SNPs_Hg37, ifelse(is.na(allele1), "MissingFirst",
                                                           ifelse(is.na(A1), "MissingSecond",
                                                           ifelse(allele1 == A1 & allele2 == A2, "Match",
                                                           ifelse(allele1 == A2 & allele2 == A1, "A1A2Switch",
                                                           ifelse(((allele1 == "A" & A1 == "T") |
                                                                   (allele1 == "C" & A1 == "G") |
                                                                   (allele1 == "G" & A1 == "C") |
                                                                   (allele1 == "T" & A1 == "A")) &
                                                                  ((allele2 == "A" & A2 == "T") |
                                                                   (allele2 == "C" & A2 == "G") |
                                                                   (allele2 == "G" & A2 == "C") |
                                                                   (allele2 == "T" & A2 == "A")), "Flip",
                                                           ifelse(((allele1 == "A" & A2 == "T") |
                                                                   (allele1 == "C" & A2 == "G") |
                                                                   (allele1 == "G" & A2 == "C") |
                                                                   (allele1 == "T" & A2 == "A")) &
                                                                  ((allele2 == "A" & A1 == "T") |
                                                                   (allele2 == "C" & A1 == "G") |
                                                                   (allele2 == "G" & A1 == "C") |
                                                                   (allele2 == "T" & A1 == "A")), "FlipSwitch", "Other")))))))

## If alleles are inconsistent, set chromosome to 0 (if 1-9) or 00 (if 10-22)

SNPs_Hg37$chromosome <- ifelse(is.na(SNPs_Hg37$Check) | SNPs_Hg37$Check == "Other" | SNPs_Hg37$Check == "MissingSecond",
				           ifelse(as.numeric(SNPs_Hg37$chromosome) < 10,
					          "0",
						  "00"),
				           SNPs_Hg37$chromosome)

## Some positions have multiple duplicates - need to replace the "0" with another non-chromosome value

for(baseposition in SNPs_Hg37$position[duplicated(SNPs_Hg37$position)]){
    if(as.numeric(SNPs_Hg37$chromosome[1]) < 10 & dim(SNPs_Hg37[SNPs_Hg37$position == baseposition, ])[1] > 10){
        stop("Too many duplicates in one position")
    }
    if(as.numeric(SNPs_Hg37$chromosome[1]) > 9 & dim(SNPs_Hg37[SNPs_Hg37$position == baseposition, ])[1] > 91){
        stop("Too many duplicates in one position")
    }
    if(as.numeric(SNPs_Hg37$chromosome[1]) < 10){
        Chromosome_Replacement <- seq(from=1, to=9, length.out = dim(SNPs_Hg37[SNPs_Hg37$position == baseposition & SNPs_Hg37$chromosome == "0", ])[1])
	for(i in 1:length(Chromosome_Replacement)){
	    Chromosome_Replacement[i] <- ifelse(Chromosome_Replacement[i] == as.numeric(SNPs_Hg37[1, "chromosome"]), 0, Chromosome_Replacement[i])
	}
        SNPs_Hg37[SNPs_Hg37$position == baseposition & SNPs_Hg37$chromosome == "0", "chromosome"] <- as.character(Chromosome_Replacement)
    }
    if(as.numeric(SNPs_Hg37$chromosome[1]) > 10){
        Chromosome_Replacement <- as.character(seq(from=10, to=99, length.out = dim(SNPs_Hg37[SNPs_Hg37$position == baseposition & SNPs_Hg37$chromosome == "00", ])[1]))
	for(i in 1:length(Chromosome_Replacement)){
	    Chromosome_Replacement[i] <- ifelse(Chromosome_Replacement[i] == SNPs_Hg37[1, "chromosome"], "00", Chromosome_Replacement[i])
	}
        SNPs_Hg37[SNPs_Hg37$position == baseposition & SNPs_Hg37$chromosome == "00", "chromosome"] <- Chromosome_Replacement
    }
}

SNPs <- SNPs_Hg37[,names(SNPs)]

write.table(SNPs, file=args[1], col.names=F, row.names=F, quote=F)
