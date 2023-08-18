### Run as Rscript GetSNPs.R [1st .bcor] [Hg37 file] [Output.snps]

### Load libraries

library(data.table)
library(dplyr)

### Get command line args

args <- commandArgs(trailingOnly=TRUE)

print(args)

### Read in .bcor

to.read <- file(args[1], "rb")

## Get header as http://www.christianbenner.com/bcor_v1.1.html
# Get raw magic number, and convert to character (for some reason, direct read to character doesn't work)

MagicNum <- rawToChar(readBin(to.read, size = 1, n = 7, what=raw(), endian="little"))

print("MagicNum 1")
print(MagicNum)

# Get size (SBCOR_file) of the BCOR file in bytes

SBCOR_file <- readBin(to.read, size = 8, what=integer(), endian="little")

print("SBCOR_file 1")
print(SBCOR_file)

# Get number of samples (NSamples) used to compute SNP correlations

NSamples <- readBin(to.read, size = 4, what=integer(), endian="little")

print("NSamples 1")
print(NSamples)

# Get number of SNPs (NSNPs) for which correlations are available

NSNPs <- readBin(to.read, size = 4, what=integer(), endian="little")

print("NSNPs 1")
print(NSNPs)

# Get compression level (Clevel), where
#     Clevel = 0 indicates 2 bytes
#     Clevel = 1 indicates 4 bytes
#     Clevel = 2 indicates 8 bytes
#     Clevel = 3 indicates 1 bytes

Clevel <- readBin(to.read, size = 1, what=integer(), endian="little")

print("Clevel 1")
print(Clevel)

# Get start position of the SNP correlations (SNPStart)

SNPStart <- readBin(to.read, size = 8, what=integer(), endian="little")

print("SNPStart 1")
print(SNPStart)

## Make meta data (SNPS, alleles etc)

BCor_Identifiers <- data.frame(rsid = NA, position = integer(NSNPs), chromosome = NA, allele1 = NA, allele2 = NA)

for(i in 1:NSNPs){
    BCor_Identifiers$LBlock[i] <- readBin(to.read, size = 4, what=integer(), endian="little")
    BCor_Identifiers$Zline[i] <- readBin(to.read, size = 4, what=integer(), endian="little")
    BCor_Identifiers$Lrsid[i] <- readBin(to.read, size = 2, what=integer(), endian="little")
    BCor_Identifiers$rsid[i] <- rawToChar(readBin(to.read, size = 1, n = BCor_Identifiers$Lrsid[i], what=raw(), endian="little"))
    BCor_Identifiers$position[i] <- readBin(to.read, size = 4, what=integer(), endian="little")
    BCor_Identifiers$Lchr[i] <- readBin(to.read, size = 2, what=integer(), endian="little")
    BCor_Identifiers$chromosome[i] <- rawToChar(readBin(to.read, size = 1, n = BCor_Identifiers$Lchr[i], what=raw(), endian="little"))
    BCor_Identifiers$La1[i] <- readBin(to.read, size = 4, what=integer(), endian="little")
    BCor_Identifiers$allele1[i] <- rawToChar(readBin(to.read, size = 1, n = BCor_Identifiers$La1[i], what=raw(), endian="little"))
    BCor_Identifiers$La2[i] <- readBin(to.read, size = 4, what=integer(), endian="little")
    BCor_Identifiers$allele2[i] <- rawToChar(readBin(to.read, size = 1, n = BCor_Identifiers$La2[i], what=raw(), endian="little"))
}

print("BCor_Identifiers 1")
print(head(BCor_Identifiers))

### Relabel indels to PGC format

for(i in 1:NSNPs){
    if(with(BCor_Identifiers, (La1[i] > 1 | La2[i] > 1) & (allele1[i] != "D" & allele2[i] != "D"))){
        BCor_Identifiers$allele1[i] <- with(BCor_Identifiers, ifelse(La1[i] > 1, paste("I",La1[i],sep=""), "D"))
        BCor_Identifiers$allele2[i] <- with(BCor_Identifiers, ifelse(La2[i] > 1, paste("I",La2[i],sep=""), "D"))
        BCor_Identifiers$rsid[i] <- with(BCor_Identifiers, ifelse(La1[i] > 1, paste("chr",chromosome[i],"_",position[i],"_I",sep=""), paste("chr",chromosome[i],"_",position[i],"_D",sep="")))
    }
}

### Read in build 37 file

Hg37 <- fread(args[2], data.table=F)

## Relabel columns for merge with BCor_Identifiers

names(Hg37)[names(Hg37) == "CHR"] <- "chromosome"
names(Hg37)[names(Hg37) == "BP"] <- "position"

## Chromosome is character

Hg37$chromosome <- as.character(Hg37$chromosome)

### Merge BCor_Identifiers with Hg37 by chromosome and position

BCor_Identifiers_Hg37 <- left_join(BCor_Identifiers, Hg37)

### Check all entries in BCor_Identifiers_Hg37 have a SNP name

if(sum(is.na(BCor_Identifiers_Hg37$SNP)) > 0){

    print("Entries in BCor not present in variant list!")

}

### Check all alleles are consistent

BCor_Identifiers_Hg37$Check <- with(BCor_Identifiers_Hg37, ifelse(is.na(allele1), "MissingFirst",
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

BCor_Identifiers_Hg37$chromosome <- ifelse(is.na(BCor_Identifiers_Hg37$Check) | BCor_Identifiers_Hg37$Check == "Other" | BCor_Identifiers_Hg37$Check == "MissingSecond",
				           ifelse(as.numeric(BCor_Identifiers_Hg37$chromosome) < 10,
					          "0",
						  "00"),
				           BCor_Identifiers_Hg37$chromosome)

## Some inconsistent alleles have positions that are missing because they are in Hg38 files but not Hg37 ones. These can be duplicates. Replace NAs with 999999999 - duplication is dealt with next

BCor_Identifiers_Hg37$position <- ifelse(is.na(BCor_Identifiers_Hg37$position), 999999999, BCor_Identifiers_Hg37$position)

## Some positions have multiple duplicates - need to replace the "0" with another non-chromosome value

for(baseposition in BCor_Identifiers_Hg37$position[duplicated(BCor_Identifiers_Hg37$position)]){
    if(as.numeric(BCor_Identifiers_Hg37$chromosome[1]) < 10 & dim(BCor_Identifiers_Hg37[BCor_Identifiers_Hg37$position == baseposition, ])[1] > 10){
        print("Too many duplicates in one position")
    }
    if(as.numeric(BCor_Identifiers_Hg37$chromosome[1]) > 9 & dim(BCor_Identifiers_Hg37[BCor_Identifiers_Hg37$position == baseposition, ])[1] > 91){
        print("Too many duplicates in one position")
    }
    if(as.numeric(BCor_Identifiers_Hg37$chromosome[1]) < 10){
        Chromosome_Replacement <- seq(from=1, to=9, length.out = dim(BCor_Identifiers_Hg37[BCor_Identifiers_Hg37$position == baseposition & BCor_Identifiers_Hg37$chromosome == "0", ])[1])
	for(i in 1:length(Chromosome_Replacement)){
	    Chromosome_Replacement[i] <- ifelse(Chromosome_Replacement[i] == as.numeric(BCor_Identifiers_Hg37[1, "chromosome"]), 0, Chromosome_Replacement[i])
	}
        BCor_Identifiers_Hg37[BCor_Identifiers_Hg37$position == baseposition & BCor_Identifiers_Hg37$chromosome == "0", "chromosome"] <- as.character(Chromosome_Replacement)
    }
    if(as.numeric(BCor_Identifiers_Hg37$chromosome[1]) > 10){
        Chromosome_Replacement <- as.character(seq(from=10, to=99, length.out = dim(BCor_Identifiers_Hg37[BCor_Identifiers_Hg37$position == baseposition & BCor_Identifiers_Hg37$chromosome == "00", ])[1]))
	for(i in 1:length(Chromosome_Replacement)){
	    Chromosome_Replacement[i] <- ifelse(Chromosome_Replacement[i] == BCor_Identifiers_Hg37[1, "chromosome"], "00", Chromosome_Replacement[i])
	}
        BCor_Identifiers_Hg37[BCor_Identifiers_Hg37$position == baseposition & BCor_Identifiers_Hg37$chromosome == "00", "chromosome"] <- Chromosome_Replacement
    }
}

BCor_Identifiers <- BCor_Identifiers_Hg37[,names(BCor_Identifiers)]

write.table(BCor_Identifiers, file=args[3], col.names=F, row.names=F, quote=F)
