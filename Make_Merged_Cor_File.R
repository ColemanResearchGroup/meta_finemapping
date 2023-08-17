### Run as Rscript Make_Merged_Cor_File \
### [1st .bcor] \
### [Lower diagonal names of 1st .bcor] \
### [2nd .bcor] \
### [Lower diagonal names of 2nd .bcor] \
### [Weight for 1st .bcor] \
### [Weight for 2nd .bcor] \
### [Lower diagonal names of bcors combined] \
### [outname] \
### [outname for weight of output .bcor] 
### [hg37 variant file]

### Install data.table and dplyr if needed

# install.packages("data.table")
# install.packages("dplyr")

### Load libraries

library(data.table)
library(dplyr)

### Get command line args

args <- commandArgs(trailingOnly=TRUE)

print(args)

### Read in 1st .bcor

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

print("Weight 1")
print(args[5])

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

BCor_Identifiers$chromosome <- as.character(as.numeric(BCor_Identifiers$chromosome))

### Relabel indels to PGC format

for(i in 1:NSNPs){
    if(with(BCor_Identifiers, (La1[i] > 1 | La2[i] > 1) & (allele1[i] != "D" & allele2[i] != "D"))){
        BCor_Identifiers$allele1[i] <- with(BCor_Identifiers, ifelse(La1[i] > 1, paste("I",La1[i],sep=""), "D"))
        BCor_Identifiers$allele2[i] <- with(BCor_Identifiers, ifelse(La2[i] > 1, paste("I",La2[i],sep=""), "D"))
        BCor_Identifiers$rsid[i] <- with(BCor_Identifiers, ifelse(La1[i] > 1, paste("chr",chromosome[i],"_",position[i],"_I",sep=""), paste("chr",chromosome[i],"_",position[i],"_D",sep="")))
    }
}

### MODIFICATION 2023-07-18 – Match to b37 reference

### Read in build 37 file

Hg37 <- fread(args[10], data.table=F)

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

### MODIFICATION 2023-04-20 – Move rsID to CHR_POS

BCor_Identifiers$rsid <- paste(BCor_Identifiers$chromosome, BCor_Identifiers$position, sep="_")

print("BCor_Identifiers 1")
print(head(BCor_Identifiers))

if(Clevel == 3){

    ##  Store correlations in vector

    Cors <- readBin(to.read, size = 1, n = NSNPs * (1 + NSNPs) / 2 - NSNPs, what=integer(), endian="little")

    print("Cors 1")
    print(head(Cors))
    print(length(Cors))

    ## Set missing code to NA - this includes the missing code specified in http://www.christianbenner.com/bcor_v1.1.html
    ## Certain chunks seem to generate a unusually large number of -0.25s that don't correlate with PLINK - this may be a side effect of the abs() set below. Set the values that without abs() -> -1.75 to NA
    
    Cors[Cors == 208 ] <- NA
    Cors[Cors == -48 ] <- NA

    ## Convert to float format

    Cors_Float <- 2 ^ (2 - 8) * abs(Cors) - 1
}

if(Clevel == 2){

    ##  Store correlations in vector

    Cors <- readBin(to.read, size = 8, n = NSNPs * (1 + NSNPs) / 2 - NSNPs, what=integer(), endian="little")

    print("Cors 1")
    print(head(Cors))
    print(length(Cors))

    ## Set missing code to NA - this includes the missing code specified in http://www.christianbenner.com/bcor_v1.1.html
    ## Certain chunks seem to generate a unusually large number of -0.25s that don't correlate with PLINK - this may be a side effect of the abs() set below. Set the values that without abs() -> -1.75 to NA
    
    Cors[Cors == 14987979559889010688 ] <- NA
    Cors[Cors == -3458764513820540928 ] <- NA
    
    ## Convert to float format

    Cors_Float <- 2 ^ (2 - 64) * abs(Cors) - 1
}

if(Clevel == 1){

    ##  Store correlations in vector

    Cors <- readBin(to.read, size = 4, n = NSNPs * (1 + NSNPs) / 2 - NSNPs, what=integer(), endian="little")

    print("Cors 1")
    print(head(Cors))
    print(length(Cors))

    ## Set missing code to NA - this includes the missing code specified in http://www.christianbenner.com/bcor_v1.1.html
    ## Certain chunks seem to generate a unusually large number of -0.25s that don't correlate with PLINK - this may be a side effect of the abs() set below. Set the values that without abs() -> -1.75 to NA
    
    Cors[Cors == 3489660928 ] <- NA
    Cors[Cors == -805306368 ] <- NA
    
    ## Convert to float format

    Cors_Float <- 2 ^ (2 - 32) * abs(Cors) - 1
}

if(Clevel == 0){

    ##  Store correlations in vector

    Cors <- readBin(to.read, size = 2, n = NSNPs * (1 + NSNPs) / 2 - NSNPs, what=integer(), endian="little")

    print("Cors 1")
    print(head(Cors))
    print(length(Cors))

    ## Set missing code to NA - this includes the missing code specified in http://www.christianbenner.com/bcor_v1.1.html
    ## Certain chunks seem to generate a unusually large number of -0.25s that don't correlate with PLINK - this may be a side effect of the abs() set below. Set the values that without abs() -> -1.75 to NA

    Cors[Cors == 53248 ] <- NA
    Cors[Cors == -12288 ] <- NA
    
    ## Convert to float format

    Cors_Float <- 2 ^ (2 - 16) * abs(Cors) - 1
}

print("Cors Float 1")
print(head(Cors_Float))

## If don't use abs(), there are two out-of-range negative values (-3, -1.75) for non-trivial amounts of correlations of values...
## Converted to lower triangle matrix - checks against LD LINK suggest this is the correct conversion
# mat <- matrix(nrow=NSNPs, ncol=NSNPs, NA)
# mat[lower.tri(mat,diag=F)] <- Cors_Float
# rownames(mat) <- colnames(mat) <- BCor_Identifiers$rsid

## Get row names for correlations

Cors_Float_DF <- fread(args[2], data.table=F, head=F)
names(Cors_Float_DF) <- c("SNP1", "SNP2")

## Add cors to DF

Cors_Float_DF$cor <- Cors_Float

print("Cors_Float_DF 1")
print(head(Cors_Float_DF))

### Read in 2nd .bcor

to.read.2 <- file(args[3], "rb")

## Get header as http://www.christianbenner.com/bcor_v1.1.html
# Get raw magic number, and convert to character (for some reason, direct read to character doesn't work)

SecondMagicNum <- rawToChar(readBin(to.read.2, size = 1, n = 7, what=raw(), endian="little"))

print("MagicNum 2")
print(SecondMagicNum)

# Get size (SBCOR_file) of the BCOR file in bytes

Second_SBCOR_file <- readBin(to.read.2, size = 8, what=integer(), endian="little")

print("SBCOR_file 2")
print(Second_SBCOR_file)

# Get number of samples (NSamples) used to compute SNP correlations

Second_NSamples <- readBin(to.read.2, size = 4, what=integer(), endian="little")

print("NSamples 2")
print(Second_NSamples)

print("Weight 2")
print(args[6])

# Get number of SNPs (NSNPs) for which correlations are available

Second_NSNPs <- readBin(to.read.2, size = 4, what=integer(), endian="little")

print("NSNPs 2")
print(Second_NSNPs)

# Get compression level (Clevel), where

Second_Clevel <- readBin(to.read.2, size = 1, what=integer(), endian="little")

print("Clevel 2")
print(Second_Clevel)

# Get start position of the SNP correlations (SNPStart)

Second_SNPStart <- readBin(to.read.2, size = 8, what=integer(), endian="little")

print("SNPStart 2")
print(Second_SNPStart)

## Make meta data (SNPS, alleles etc)

Second_BCor_Identifiers <- data.frame(rsid = NA, position = integer(Second_NSNPs), chromosome = NA, Second_allele1 = NA, Second_allele2 = NA)

for(i in 1:Second_NSNPs){
    Second_BCor_Identifiers$Second_LBlock[i] <- readBin(to.read.2, size = 4, what=integer(), endian="little")
    Second_BCor_Identifiers$Second_Zline[i] <- readBin(to.read.2, size = 4, what=integer(), endian="little")
    Second_BCor_Identifiers$Second_Lrsid[i] <- readBin(to.read.2, size = 2, what=integer(), endian="little")
    Second_BCor_Identifiers$rsid[i] <- rawToChar(readBin(to.read.2, size = 1, n = Second_BCor_Identifiers$Second_Lrsid[i], what=raw(), endian="little"))
    Second_BCor_Identifiers$position[i] <- readBin(to.read.2, size = 4, what=integer(), endian="little")
    Second_BCor_Identifiers$Second_Lchr[i] <- readBin(to.read.2, size = 2, what=integer(), endian="little")
    Second_BCor_Identifiers$chromosome[i] <- rawToChar(readBin(to.read.2, size = 1, n = Second_BCor_Identifiers$Second_Lchr[i], what=raw(), endian="little"))
    Second_BCor_Identifiers$Second_La1[i] <- readBin(to.read.2, size = 4, what=integer(), endian="little")
    Second_BCor_Identifiers$Second_allele1[i] <- rawToChar(readBin(to.read.2, size = 1, n = Second_BCor_Identifiers$Second_La1[i], what=raw(), endian="little"))
    Second_BCor_Identifiers$Second_La2[i] <- readBin(to.read.2, size = 4, what=integer(), endian="little")
    Second_BCor_Identifiers$Second_allele2[i] <- rawToChar(readBin(to.read.2, size = 1, n = Second_BCor_Identifiers$Second_La2[i], what=raw(), endian="little"))
}

Second_BCor_Identifiers$chromosome <- as.character(as.numeric(Second_BCor_Identifiers$chromosome))

### Relabel indels to PGC format

for(i in 1:Second_NSNPs){
    if(with(Second_BCor_Identifiers, (Second_La1[i] > 1 | Second_La2[i] > 1) & (Second_allele1[i] != "D" & Second_allele2[i] != "D"))){
        Second_BCor_Identifiers$Second_allele1[i] <- with(Second_BCor_Identifiers, ifelse(Second_La1[i] > 1, paste("I",Second_La1[i],sep=""), "D"))
        Second_BCor_Identifiers$Second_allele2[i] <- with(Second_BCor_Identifiers, ifelse(Second_La2[i] > 1, paste("I",Second_La2[i],sep=""), "D"))
	Second_BCor_Identifiers$rsid[i] <- with(Second_BCor_Identifiers, ifelse(Second_La1[i] > 1, paste("chr",chromosome[i],"_",position[i],"_I",sep=""), paste("chr",chromosome[i],"_",position[i],"_D",sep="")))
    }
}

### MODIFICATION 2023-07-18 – Match to b37 reference

### Merge Second_BCor_Identifiers with Hg37 by chromosome and position

Second_BCor_Identifiers_Hg37 <- left_join(Second_BCor_Identifiers, Hg37)


### Check all entries in Second_BCor_Identifiers_Hg37 have a SNP name

if(sum(is.na(Second_BCor_Identifiers_Hg37$SNP)) > 0){

    print("Entries in BCor not present in variant list!")

}


### Check all alleles are consistent

Second_BCor_Identifiers_Hg37$Check <- with(Second_BCor_Identifiers_Hg37, ifelse(is.na(Second_allele1), "MissingFirst",
                                                           ifelse(is.na(A1), "MissingSecond",
                                                           ifelse(Second_allele1 == A1 & Second_allele2 == A2, "Match",
                                                           ifelse(Second_allele1 == A2 & Second_allele2 == A1, "A1A2Switch",
                                                           ifelse(((Second_allele1 == "A" & A1 == "T") |
                                                                   (Second_allele1 == "C" & A1 == "G") |
                                                                   (Second_allele1 == "G" & A1 == "C") |
                                                                   (Second_allele1 == "T" & A1 == "A")) &
                                                                  ((Second_allele2 == "A" & A2 == "T") |
                                                                   (Second_allele2 == "C" & A2 == "G") |
                                                                   (Second_allele2 == "G" & A2 == "C") |
                                                                   (Second_allele2 == "T" & A2 == "A")), "Flip",
                                                           ifelse(((Second_allele1 == "A" & A2 == "T") |
                                                                   (Second_allele1 == "C" & A2 == "G") |
                                                                   (Second_allele1 == "G" & A2 == "C") |
                                                                   (Second_allele1 == "T" & A2 == "A")) &
                                                                  ((Second_allele2 == "A" & A1 == "T") |
                                                                   (Second_allele2 == "C" & A1 == "G") |
                                                                   (Second_allele2 == "G" & A1 == "C") |
                                                                   (Second_allele2 == "T" & A1 == "A")), "FlipSwitch", "Other")))))))

## If alleles are inconsistent, set chromosome to 0 (if 1-9) or 00 (if 10-22)

Second_BCor_Identifiers_Hg37$chromosome <- ifelse(is.na(Second_BCor_Identifiers_Hg37$Check) | Second_BCor_Identifiers_Hg37$Check == "Other" | Second_BCor_Identifiers_Hg37$Check == "MissingSecond",
				           ifelse(as.numeric(Second_BCor_Identifiers_Hg37$chromosome) < 10,
					          "0",
						  "00"),
				           Second_BCor_Identifiers_Hg37$chromosome)

## Some positions have multiple duplicates - need to replace the "0" with another non-chromosome value

for(baseposition in Second_BCor_Identifiers_Hg37$position[duplicated(Second_BCor_Identifiers_Hg37$position)]){
    if(as.numeric(Second_BCor_Identifiers_Hg37$chromosome[1]) < 10 & dim(Second_BCor_Identifiers_Hg37[Second_BCor_Identifiers_Hg37$position == baseposition, ])[1] > 10){
	print("Too many duplicates in one position")
    }
    if(as.numeric(Second_BCor_Identifiers_Hg37$chromosome[1]) > 9 & dim(Second_BCor_Identifiers_Hg37[Second_BCor_Identifiers_Hg37$position == baseposition, ])[1] > 91){
        print("Too many duplicates in one position")
    }
    if(as.numeric(Second_BCor_Identifiers_Hg37$chromosome[1]) < 10){
        Chromosome_Replacement <- seq(from=1, to=9, length.out = dim(Second_BCor_Identifiers_Hg37[Second_BCor_Identifiers_Hg37$position == baseposition & Second_BCor_Identifiers_Hg37$chromosome == "0", ])[1])
	for(i in 1:length(Chromosome_Replacement)){
            Chromosome_Replacement[i] <- ifelse(Chromosome_Replacement[i] == as.numeric(Second_BCor_Identifiers_Hg37[1, "chromosome"]), 0, Chromosome_Replacement[i])
	}
        Second_BCor_Identifiers_Hg37[Second_BCor_Identifiers_Hg37$position == baseposition & Second_BCor_Identifiers_Hg37$chromosome == "0", "chromosome"] <- as.character(Chromosome_Replacement)
    }
    if(as.numeric(Second_BCor_Identifiers_Hg37$chromosome[1]) > 10){
        Chromosome_Replacement <- as.character(seq(from=10, to=99, length.out = dim(Second_BCor_Identifiers_Hg37[Second_BCor_Identifiers_Hg37$position == baseposition & Second_BCor_Identifiers_Hg37$chromosome == "00", ])[1]))
	for(i in 1:length(Chromosome_Replacement)){
            Chromosome_Replacement[i] <- ifelse(Chromosome_Replacement[i] == Second_BCor_Identifiers_Hg37[1, "chromosome"], "00", Chromosome_Replacement[i])
        }
        Second_BCor_Identifiers_Hg37[Second_BCor_Identifiers_Hg37$position == baseposition & Second_BCor_Identifiers_Hg37$chromosome == "00", "chromosome"] <- Chromosome_Replacement
    }
}

Second_BCor_Identifiers <- Second_BCor_Identifiers_Hg37[,names(Second_BCor_Identifiers)]

### MODIFICATION 2023-04-20

Second_BCor_Identifiers$rsid <- paste(Second_BCor_Identifiers$chromosome, Second_BCor_Identifiers$position, sep="_")

print("BCor_Identifiers 2")
print(head(Second_BCor_Identifiers))

if(Clevel == 3){

    ##  Store correlations in vector

    Second_Cors <- readBin(to.read.2, size = 1, n = Second_NSNPs * (1 + Second_NSNPs) / 2 - Second_NSNPs, what=integer(), endian="little")

    print("Cors 2")
    print(head(Second_Cors))
    print(length(Second_Cors))

    ## Set missing code to NA - this includes the missing code specified in http://www.christianbenner.com/bcor_v1.1.html
    ## Certain chunks seem to generate a unusually large number of -0.25s that don't correlate with PLINK - this may be a side effect of the abs() set below. Set the values that without abs() -> -1.75 to NA
    
    Second_Cors[Second_Cors == 208 ] <- NA
    Second_Cors[Second_Cors == -48 ] <- NA
    
    ## Convert to float format

    Second_Cors_Float <- 2 ^ (2 - 8) * abs(Second_Cors) - 1
}

if(Clevel == 2){

    ##  Store correlations in vector

    Second_Cors <- readBin(to.read.2, size = 8, n = Second_NSNPs * (1 + Second_NSNPs) / 2 - Second_NSNPs, what=integer(), endian="little")

    print("Cors 2")
    print(head(Second_Cors))
    print(length(Second_Cors))

    ## Set missing code to NA - this includes the missing code specified in http://www.christianbenner.com/bcor_v1.1.html
    ## Certain chunks seem to generate a unusually large number of -0.25s that don't correlate with PLINK - this may be a side effect of the abs() set below. Set the values that without abs() -> -1.75 to NA
    
    Second_Cors[Second_Cors == 14987979559889010688 ] <- NA
    Second_Cors[Second_Cors == -3458764513820540928 ] <- NA

    ## Convert to float format

    Second_Cors_Float <- 2 ^ (2 - 64) * abs(Second_Cors) - 1
}

if(Clevel == 1){

    ##  Store correlations in vector

    Second_Cors <- readBin(to.read.2, size = 4, n = Second_NSNPs * (1 + Second_NSNPs) / 2 - Second_NSNPs, what=integer(), endian="little")

    print("Cors 2")
    print(head(Second_Cors))
    print(length(Second_Cors))

    ## Set missing code to NA - this includes the missing code specified in http://www.christianbenner.com/bcor_v1.1.html
    ## Certain chunks seem to generate a unusually large number of -0.25s that don't correlate with PLINK - this may be a side effect of the abs() set below. Set the values that without abs() -> -1.75 to NA
    
    Second_Cors[Second_Cors == 3489660928 ] <- NA
    Second_Cors[Second_Cors == -805306368 ] <- NA
    
    ## Convert to float format

    Second_Cors_Float <- 2 ^ (2 - 32) * abs(Second_Cors) - 1
}

if(Clevel == 0){

    ##  Store correlations in vector

    Second_Cors <- readBin(to.read.2, size = 2, n = Second_NSNPs * (1 + Second_NSNPs) / 2 - Second_NSNPs, what=integer(), endian="little")

    print("Cors 2")
    print(head(Second_Cors))
    print(length(Second_Cors))

    ## Set missing code to NA - this includes the missing code specified in http://www.christianbenner.com/bcor_v1.1.html
    ## Certain chunks seem to generate a unusually large number of -0.25s that don't correlate with PLINK - this may be a side effect of the abs() set below. Set the values that without abs() -> -1.75 to NA
    
    Second_Cors[Second_Cors == 53248 ] <- NA
    Second_Cors[Second_Cors == -12288 ] <- NA
    
    ## Convert to float format

    Second_Cors_Float <- 2 ^ (2 - 16) * abs(Second_Cors) - 1
}

print("Cors_Float 2")
print(head(Second_Cors_Float))

### Merge BCor_Identifiers - assumes data is on the same build, which is a necessary assumption for the whole approach.
### Join results in all variants in both sets, with alleles NA if not present in a set

## Relabel second SNP if same position and alleles in first with different name

for(i in 1:Second_NSNPs){
    j <- match(Second_BCor_Identifiers$position[i], BCor_Identifiers$position)
    if(!is.na(j) & Second_BCor_Identifiers$position[i] == BCor_Identifiers$position[j] & Second_BCor_Identifiers$rsid[i] != BCor_Identifiers$rsid[j]){
        if((Second_BCor_Identifiers$Second_allele1[i] == BCor_Identifiers$allele1[j] & Second_BCor_Identifiers$Second_allele2[i] == BCor_Identifiers$allele2[j]) |
           (Second_BCor_Identifiers$Second_allele1[i] == BCor_Identifiers$allele2[j] & Second_BCor_Identifiers$Second_allele2[i] == BCor_Identifiers$allele1[j]) |
           (((Second_BCor_Identifiers$Second_allele1[i] == "A" & BCor_Identifiers$allele1[j] == "T") |
             (Second_BCor_Identifiers$Second_allele1[i] == "C" & BCor_Identifiers$allele1[j] == "G") |
             (Second_BCor_Identifiers$Second_allele1[i] == "G" & BCor_Identifiers$allele1[j] == "C") |
             (Second_BCor_Identifiers$Second_allele1[i] == "T" & BCor_Identifiers$allele1[j] == "A")) &
            ((Second_BCor_Identifiers$Second_allele2[i] == "A" & BCor_Identifiers$allele2[j] == "T") |
             (Second_BCor_Identifiers$Second_allele2[i] == "C" & BCor_Identifiers$allele2[j] == "G") |
             (Second_BCor_Identifiers$Second_allele2[i] == "G" & BCor_Identifiers$allele2[j] == "C") |
             (Second_BCor_Identifiers$Second_allele2[i] == "T" & BCor_Identifiers$allele2[j] == "A"))) |
           (((Second_BCor_Identifiers$Second_allele1[i] == "A" & BCor_Identifiers$allele2[j] == "T") |
             (Second_BCor_Identifiers$Second_allele1[i] == "C" & BCor_Identifiers$allele2[j] == "G") |
             (Second_BCor_Identifiers$Second_allele1[i] == "G" & BCor_Identifiers$allele2[j] == "C") |
             (Second_BCor_Identifiers$Second_allele1[i] == "T" & BCor_Identifiers$allele2[j] == "A")) &
            ((Second_BCor_Identifiers$Second_allele2[i] == "A" & BCor_Identifiers$allele1[j] == "T") |
             (Second_BCor_Identifiers$Second_allele2[i] == "C" & BCor_Identifiers$allele1[j] == "G") |
             (Second_BCor_Identifiers$Second_allele2[i] == "G" & BCor_Identifiers$allele1[j] == "C") |
             (Second_BCor_Identifiers$Second_allele2[i] == "T" & BCor_Identifiers$allele1[j] == "A")))){
            Second_BCor_Identifiers$rsid[i] <- BCor_Identifiers$rsid[j]
        }
    }
}

BCor_Identifiers$chromosome <- as.numeric(BCor_Identifiers$chromosome)
Second_BCor_Identifiers$chromosome <- as.numeric(Second_BCor_Identifiers$chromosome)

Joined_BCor_Identifiers <- full_join(BCor_Identifiers, Second_BCor_Identifiers)

### Need to sort by position!

Joined_BCor_Identifiers <- Joined_BCor_Identifiers[order(Joined_BCor_Identifiers$position), ]

Joined_BCor_Identifiers$Check <- with(Joined_BCor_Identifiers, ifelse(is.na(allele1), "MissingFirst",
							       ifelse(is.na(Second_allele1), "MissingSecond",
			      	 			       ifelse(allele1 == Second_allele1 & allele2 == Second_allele2, "Match",
			      	 			       ifelse(allele1 == Second_allele2 & allele2 == Second_allele1, "A1A2Switch",
							       ifelse(((allele1 == "A" & Second_allele1 == "T") |
							       	       (allele1 == "C" & Second_allele1 == "G") |
								       (allele1 == "G" & Second_allele1 == "C") |
								       (allele1 == "T" & Second_allele1 == "A")) &
								      ((allele2 == "A" & Second_allele2 == "T") |
							       	       (allele2 == "C" & Second_allele2 == "G") |
								       (allele2 == "G" & Second_allele2 == "C") |
								       (allele2 == "T" & Second_allele2 == "A")), "Flip",
							       ifelse(((allele1 == "A" & Second_allele2 == "T") |
							       	       (allele1 == "C" & Second_allele2 == "G") |
								       (allele1 == "G" & Second_allele2 == "C") |
								       (allele1 == "T" & Second_allele2 == "A")) &
								      ((allele2 == "A" & Second_allele1 == "T") |
							       	       (allele2 == "C" & Second_allele1 == "G") |
								       (allele2 == "G" & Second_allele1 == "C") |
								       (allele2 == "T" & Second_allele1 == "A")), "FlipSwitch", "Other")))))))

print("Joined_BCor_Identifiers")
print(head(Joined_BCor_Identifiers))

### Update 2nd bgen cors, aligning to 1st bgen

## Get second corrs IDs and add cors

Second_Cors_Float_DF <- fread(args[4], data.table=F, head=F)
names(Second_Cors_Float_DF) <- c("SNP1", "SNP2")

Second_Cors_Float_DF$cor <- Second_Cors_Float

## Get row names for correlations - don't add correlations yet

First_And_Second_Cors_Float_DF <- fread(args[7], data.table=F, head=F)
names(First_And_Second_Cors_Float_DF) <- c("SNP1", "SNP2")

### Merge cor_float DF - values present only in Second... are NA for now, all cors are from Cors_Float_DF

Joined_Cors_Float_DF <- left_join(First_And_Second_Cors_Float_DF, Cors_Float_DF)

print("Joined_Cors before update")
print(dim(Joined_Cors_Float_DF)[1])

## Update cors

for(snp in Joined_BCor_Identifiers$rsid){

        ## Can ignore snps not in Second_Cors_Float, and no need for update if snp not in Cors_Float (i.e. not in first bgen), if alleles match, or if they are flipped

        if(Joined_BCor_Identifiers[Joined_BCor_Identifiers$rsid == snp, "Check"] == "MissingFirst" |
	   Joined_BCor_Identifiers[Joined_BCor_Identifiers$rsid == snp, "Check"] == "MissingSecond" |
	   Joined_BCor_Identifiers[Joined_BCor_Identifiers$rsid == snp, "Check"] == "Match" |
	   Joined_BCor_Identifiers[Joined_BCor_Identifiers$rsid == snp, "Check"] == "Flip"){
	   
	    next
	    
	}

        ## If allele 1 and two are switched (with or without a flip), reverse sign of correlation

        if(Joined_BCor_Identifiers[Joined_BCor_Identifiers$rsid == snp, "Check"] == "A1A2Switch" |
	   Joined_BCor_Identifiers[Joined_BCor_Identifiers$rsid == snp, "Check"] == "FlipSwitch"){
	   
            Second_Cors_Float_DF[Second_Cors_Float_DF$SNP1 == snp | Second_Cors_Float_DF$SNP2 == snp, "cor"] <- -1 * Second_Cors_Float_DF[Second_Cors_Float_DF$SNP1 == snp | Second_Cors_Float_DF$SNP2 == snp, "cor"]

        }

        #### DEPRECATED CODE 2021-02-19
        ## Otherwise, set to NA and set ref to NA
	######################################
	### CONSIDER THE IMPACT OF THIS!!! ###
	######################################

	## if(Joined_BCor_Identifiers[Joined_BCor_Identifiers$rsid == snp, "Check"] == "Other"){

        ##     Second_Cors_Float_DF[Second_Cors_Float_DF$SNP1 == snp | Second_Cors_Float_DF$SNP2 == snp, "cor"] <- NA
	##     Joined_Cors_Float_DF[Joined_Cors_Float_DF$SNP1 == snp | Joined_Cors_Float_DF$SNP2 == snp, "cor"] <- NA

	## }

        ## Otherwise, delete all entries for that SNP from both

	if(Joined_BCor_Identifiers[Joined_BCor_Identifiers$rsid == snp, "Check"] == "Other"){
	    Second_Cors_Float_DF <- Second_Cors_Float_DF[Second_Cors_Float_DF$SNP1 != snp & Second_Cors_Float_DF$SNP2 != snp, ]
	    Joined_Cors_Float_DF <- Joined_Cors_Float_DF[Joined_Cors_Float_DF$SNP1 != snp & Joined_Cors_Float_DF$SNP2 != snp, ]
	}

}

print("Joined_Cors NAs after update")
print(sum(is.na(Joined_Cors_Float_DF$cor)))

print("Joined_Cors length after update")
print(dim(Joined_Cors_Float_DF)[1])

### Meta analyse cors

## Rename second cor 

names(Second_Cors_Float_DF)[names(Second_Cors_Float_DF) == "cor"] <- "Second_cor"

## Remerge Joined_Cors_Float_DF

Joined_Cors_Float_DF <- left_join(Joined_Cors_Float_DF, Second_Cors_Float_DF)

## Meta to single cor

Weight1 <- as.numeric(args[5])
Weight2 <- as.numeric(args[6])

OutputWeight <- Weight1 + Weight2

Joined_Cors_Float_DF$meta_cor <- ifelse(is.na(Joined_Cors_Float_DF$cor) & is.na(Joined_Cors_Float_DF$Second_cor), NA, 
			         ifelse(is.na(Joined_Cors_Float_DF$Second_cor), Joined_Cors_Float_DF$cor,
				 ifelse(is.na(Joined_Cors_Float_DF$cor), Joined_Cors_Float_DF$Second_cor,
				 ((Joined_Cors_Float_DF$cor * Weight1) + (Joined_Cors_Float_DF$Second_cor * Weight2)) / OutputWeight)))

print("Meta cor")
print(head(Joined_Cors_Float_DF))

# Write output weight to file

write.table(OutputWeight, args[9], col.names=F, row.names=F, quote=F)

# Reformat to rename meta_cor to cor

Joined_Cors_Float_DF <- Joined_Cors_Float_DF[, c("SNP1","SNP2","meta_cor")]
names(Joined_Cors_Float_DF)[3]<-"cor"

print("Joined_Cors length after update")
print(dim(Joined_Cors_Float_DF)[1])

## Merge Joined_BCor_Identifiers to a single format

# Replace missing alleles from first bcor with alleles from second bcor, otherwise keep first bcor alleles

Joined_BCor_Identifiers$meta_allele1 <- ifelse(is.na(Joined_BCor_Identifiers$allele1), Joined_BCor_Identifiers$Second_allele1, Joined_BCor_Identifiers$allele1)
Joined_BCor_Identifiers$meta_allele2 <- ifelse(is.na(Joined_BCor_Identifiers$allele2), Joined_BCor_Identifiers$Second_allele2, Joined_BCor_Identifiers$allele2)

# Reformat to rename meta_alleles to alleles

Joined_BCor_Identifiers <- Joined_BCor_Identifiers[,c("rsid", "position", "chromosome", "meta_allele1", "meta_allele2")]
names(Joined_BCor_Identifiers)[4] <- "allele1"
names(Joined_BCor_Identifiers)[5] <- "allele2"

## Output table

write.table(Joined_BCor_Identifiers, file=paste(args[8],".z",sep=""), col.names=T, row.names=F, quote=F)

print("Joined_BCor_Identifiers")
print(dim(Joined_BCor_Identifiers))

### Convert new data back to bcor format

# Write number of SNPs - this is the length of Joined_BCor_Identifiers

Joined_NSNPs <- dim(Joined_BCor_Identifiers)[1]

print("Joined_NSNPs")
print(Joined_NSNPs)

# Write SNP start point - this is the total bytes before the correlations

Joined_LBlock <- NA

for(i in 1:Joined_NSNPs){
    Joined_LBlock[i] <-as.integer(20 +
              nchar(Joined_BCor_Identifiers$rsid[i]) +
              nchar(Joined_BCor_Identifiers$chromosome[i]) +
              nchar(Joined_BCor_Identifiers$allele1[i]) +
              nchar(Joined_BCor_Identifiers$allele2[i]))
}

Joined_SNPStart <- as.integer(7 + 8 + 4 + 4 + 1 + 8 + sum(Joined_LBlock) + (4*Joined_NSNPs))

print("Joined_SNPStart")
print(Joined_SNPStart)

# Write file size - this is Joined_SNPStart + the number of cors * bytes per cor

if(Clevel == 3){
    Joined_SBCOR_file <- as.integer(Joined_SNPStart + (1*dim(Joined_Cors_Float_DF)[1]))
}

if(Clevel == 2){
    Joined_SBCOR_file <- as.integer(Joined_SNPStart + (8*dim(Joined_Cors_Float_DF)[1]))
}

if(Clevel == 1){
    Joined_SBCOR_file <- as.integer(Joined_SNPStart + (4*dim(Joined_Cors_Float_DF)[1]))
}

if(Clevel == 0){
    Joined_SBCOR_file <- as.integer(Joined_SNPStart + (2*dim(Joined_Cors_Float_DF)[1]))
}

print("Joined_SBCOR_file")
print(Joined_SBCOR_file)

## Initiate output
to.write <- file(args[8], "wb")

# Write magic number - always the same, so can use the first bcor one
writeBin(charToRaw(MagicNum), to.write, size = 1, endian="little", useBytes=TRUE)

print("MagicNum out")
print(MagicNum)

# Write Bcor size - this is Joined_SBCOR_file
writeBin(Joined_SBCOR_file, to.write, size = 8, endian="little")

print("Joined_SBCOR_file out")
print(Joined_SBCOR_file)

# Write number of samples - this is NSamples + Second_NSamples
writeBin(as.integer(NSamples + Second_NSamples), to.write, size = 4, endian="little")

print("NSamples out")
print(as.integer(NSamples + Second_NSamples))

print("Weight out")
print(OutputWeight)

# Write number of SNPs - this is Joined_NSNPs

Joined_NSNPs <- dim(Joined_BCor_Identifiers)[1]

print("NSNPs out")
print(Joined_NSNPs)

writeBin(as.integer(Joined_NSNPs), to.write, size = 4, endian="little")

# Write compression level - always the same, so can use the first bcor one
writeBin(Clevel, to.write, size = 1, endian="little")

print("Clevel out")
print(Clevel)

# Write SNP start point - Joined_SNPStart from above

writeBin(Joined_SNPStart, to.write, size = 8, endian="little")

print("SNPStart out")
print(Joined_SNPStart)

# Write metadata out
for(i in 1:Joined_NSNPs){
    LBlockOut <- as.integer(20 +               
              nchar(Joined_BCor_Identifiers$rsid[i]) + 
              nchar(Joined_BCor_Identifiers$chromosome[i]) + 
              nchar(Joined_BCor_Identifiers$allele1[i]) + 
              nchar(Joined_BCor_Identifiers$allele2[i]))
    writeBin(LBlockOut, to.write, size = 4, endian="little")
    writeBin(as.integer(i - 1), to.write, size = 4, endian="little")
    writeBin(nchar(Joined_BCor_Identifiers$rsid[i]), to.write, size = 2, endian="little")
    writeBin(charToRaw(Joined_BCor_Identifiers$rsid[i]), to.write, size = 1, endian="little", useBytes=TRUE)
    writeBin(Joined_BCor_Identifiers$position[i], to.write, size = 4, endian="little")
    writeBin(nchar(Joined_BCor_Identifiers$chromosome[i]), to.write, size = 2, endian="little")
    writeBin(charToRaw(as.character(Joined_BCor_Identifiers$chromosome[i])), to.write, size = 1, endian="little", useBytes=TRUE)
    writeBin(nchar(Joined_BCor_Identifiers$allele1[i]), to.write, size = 4, endian="little")
    writeBin(charToRaw(Joined_BCor_Identifiers$allele1[i]), to.write, size = 1, endian="little", useBytes=TRUE)
    writeBin(nchar(Joined_BCor_Identifiers$allele2[i]), to.write, size = 4, endian="little")
    writeBin(charToRaw(Joined_BCor_Identifiers$allele2[i]), to.write, size = 1, endian="little", useBytes=TRUE)
}


## Write correlations out - need to convert from float, and reset NAs -> 208

if(Clevel == 3){

    Joined_Cors <- ifelse(is.na(Joined_Cors_Float_DF$cor), NA, as.integer((Joined_Cors_Float_DF$cor + 1) / (2 ^ (2 - 8))))
    Joined_Cors[is.na(Joined_Cors)] <- as.integer(208)

    writeBin(Joined_Cors, to.write, size = 1, endian="little")

}

if(Clevel == 2){

    Joined_Cors <- ifelse(is.na(Joined_Cors_Float_DF$cor), NA, as.integer((Joined_Cors_Float_DF$cor + 1) / (2 ^ (2 - 64))))
    Joined_Cors[is.na(Joined_Cors)] <- as.integer(14987979559889010688)

    writeBin(Joined_Cors, to.write, size = 8, endian="little")

}

if(Clevel == 1){

    Joined_Cors <- ifelse(is.na(Joined_Cors_Float_DF$cor), NA, as.integer((Joined_Cors_Float_DF$cor + 1) / (2 ^ (2 - 32))))
    Joined_Cors[is.na(Joined_Cors)] <- as.integer(3489660928)

    writeBin(Joined_Cors, to.write, size = 4, endian="little")

}

if(Clevel == 0){

    Joined_Cors <- ifelse(is.na(Joined_Cors_Float_DF$cor), NA, as.integer((Joined_Cors_Float_DF$cor + 1) / (2 ^ (2 - 16))))
    Joined_Cors[is.na(Joined_Cors)] <- as.integer(53248)

    writeBin(Joined_Cors, to.write, size = 2, endian="little")

}


close(to.write)

print("Cors out")
print(length(Joined_Cors))
