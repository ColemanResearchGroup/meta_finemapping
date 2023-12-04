### Run as Rscript Purge_SNPs_Not_In_Variant_List.R \
### [.bcor] \
### [hg37 positions file] \
### [.lower.diag file] \
### [output.bcor]

### Get command line args

args <- commandArgs(trailingOnly=TRUE)

print(args)

### Install data.table and dplyr if necessary

# install.packages("data.table")
# install.packages("dplyr")

### Load data.table

library(data.table)
library(dplyr)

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

BCor_Identifiers$chromosome <- as.character(as.numeric(BCor_Identifiers$chromosome))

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

### Remove non-reference SNPs
### Hg37_Positions is a file containing all the SNPs in the BCor with the columns "CHR SNP BP" (can contain other columns)

Hg37_Positions <- fread(args[2], data.table=F)

## Rename CHR and BP to match BCor_Identifiers

names(Hg37_Positions)[names(Hg37_Positions) == "CHR"] <- "chromosome"
names(Hg37_Positions)[names(Hg37_Positions) == "BP"] <- "position"

## Join BCor_Identifiers with the HG37_Positions, just keeping the same variants as in BCor_Identifiers

## Chromosome is character

Hg37_Positions$chromosome <- as.character(Hg37_Positions$chromosome)

### Merge BCor_Identifiers with Hg37 by chromosome and position

BCor_Identifiers_Hg37 <- left_join(BCor_Identifiers, Hg37_Positions)

### Check all entries in BCor_Identifiers_Hg37 have a SNP name

if(sum(is.na(BCor_Identifiers_Hg37$SNP)) > 0){

    print("Entries in BCor not present in variant list!")

}

# Check all alleles are consistent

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

## If alleles are inconsistent, set SNP to NA and set chromosome to 0

BCor_Identifiers_Hg37$SNP <- ifelse(is.na(BCor_Identifiers_Hg37$Check) | BCor_Identifiers_Hg37$Check == "Other" | BCor_Identifiers_Hg37$Check == "MissingSecond", NA, BCor_Identifiers_Hg37$SNP)

BCor_Identifiers_Hg37$chromosome <- ifelse(is.na(BCor_Identifiers_Hg37$Check) | BCor_Identifiers_Hg37$Check == "Other" | BCor_Identifiers_Hg37$Check == "MissingSecond",
                                           ifelse(as.numeric(BCor_Identifiers_Hg37$chromosome) < 10,
                                                  "0",
                                                  "00"),
                                           BCor_Identifiers_Hg37$chromosome)

## Some inconsistent alleles have positions that are missing because they are in Hg38 files but not Hg37 ones. These can be duplicates. Replace NAs with 999999999 - duplication is dealt with next

BCor_Identifiers_Hg37$position <- as.integer(ifelse(is.na(BCor_Identifiers_Hg37$position), 999999999, BCor_Identifiers_Hg37$position))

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

# Set BCor_Identifiers to be CHR_BP

BCor_Identifiers_Hg37$rsid <- paste(BCor_Identifiers_Hg37$chromosome, BCor_Identifiers_Hg37$position, sep="_")

print("Non-reference variants in BCor_Identifiers")
print(sum(is.na(BCor_Identifiers_Hg37$SNP)))

### Trim non-reference variants

## From BCor_Identifiers

SNPs_To_Remove <- BCor_Identifiers_Hg37[is.na(BCor_Identifiers_Hg37$SNP), "rsid"]

print("BCor_Identifiers dimensions before removal")
print(dim(BCor_Identifiers_Hg37))

BCor_Identifiers_Hg37_No_Mismatch <- BCor_Identifiers_Hg37[!is.na(BCor_Identifiers_Hg37$SNP),]

print("BCor_Identifiers dimensions after removal")
print(dim(BCor_Identifiers_Hg37_No_Mismatch))

BCor_Identifiers <- BCor_Identifiers_Hg37_No_Mismatch[,c("LBlock", "Zline", "Lrsid", "rsid", "position", "Lchr", "chromosome", "La1", "allele1", "La2", "allele2")]

print("BCor_Identifiers 1")
print(head(BCor_Identifiers))

## From correlations

Cor_DF <- fread(args[3], data.table=F, head=F)

Cor_DF$Cors <- Cors_Float

print("Cors before drop")
print(length(Cors_Float))

if(length(SNPs_To_Remove) > 0){

    Cor_DF <- Cor_DF[-c(which(Cor_DF$V1 %in% SNPs_To_Remove), which(Cor_DF$V2 %in% SNPs_To_Remove)), ]

    Cors_Float <- Cor_DF$Cors

}

print("Cors after drop")
print(length(Cors_Float))

### Convert back to bcor format

### Convert new data back to bcor format

# Write number of SNPs - this is the length of BCor_Identifiers

NSNPs <- dim(BCor_Identifiers)[1]

print("NSNPs")
print(NSNPs)

# Write SNP start point - this is the total bytes before the correlations

LBlock <- NA

for(i in 1:NSNPs){
    LBlock[i] <-as.integer(20 +
              nchar(BCor_Identifiers$rsid[i]) +
              nchar(BCor_Identifiers$chromosome[i]) +
              nchar(BCor_Identifiers$allele1[i]) +
              nchar(BCor_Identifiers$allele2[i]))
}

SNPStart <- as.integer(7 + 8 + 4 + 4 + 1 + 8 + sum(LBlock) + (4*NSNPs))

print("SNPStart")
print(SNPStart)

# Write file size - this is Joined_SNPStart + the number of cors * bytes per cor

if(Clevel == 3){
    SBCOR_file <- as.integer(SNPStart + (1*length(Cors_Float)))
}

if(Clevel == 2){
    SBCOR_file <- as.integer(SNPStart + (8*length(Cors_Float)))
}

if(Clevel == 1){
    SBCOR_file <- as.integer(SNPStart + (4*length(Cors_Float)))
}

if(Clevel == 0){
    SBCOR_file <- as.integer(SNPStart + (2*length(Cors_Float)))
}

print("SBCOR_file")
print(SBCOR_file)

## Initiate output
to.write <- file(args[4], "wb")

# Write magic number 
writeBin(charToRaw(MagicNum), to.write, size = 1, endian="little", useBytes=TRUE)

print("MagicNum out")
print(MagicNum)

# Write Bcor size - this is SBCOR_file
writeBin(SBCOR_file, to.write, size = 8, endian="little")

print("SBCOR_file out")
print(SBCOR_file)

# Write number of samples 
writeBin(as.integer(NSamples), to.write, size = 4, endian="little")

print("NSamples out")
print(as.integer(NSamples))

# Write number of SNPs

writeBin(as.integer(NSNPs), to.write, size = 4, endian="little")

print("NSNPs out")
print(NSNPs)

# Write compression level - always the same, so can use the first bcor one
writeBin(Clevel, to.write, size = 1, endian="little")

print("Clevel out")
print(Clevel)

# Write SNP start point

writeBin(SNPStart, to.write, size = 8, endian="little")

print("SNPStart out")
print(SNPStart)

# Write metadata out
for(i in 1:NSNPs){
    LBlockOut <- as.integer(20 +               
              nchar(BCor_Identifiers$rsid[i]) + 
              nchar(BCor_Identifiers$chromosome[i]) + 
              nchar(BCor_Identifiers$allele1[i]) + 
              nchar(BCor_Identifiers$allele2[i]))
    writeBin(LBlockOut, to.write, size = 4, endian="little")
    writeBin(as.integer(i - 1), to.write, size = 4, endian="little")
    writeBin(nchar(BCor_Identifiers$rsid[i]), to.write, size = 2, endian="little")
    writeBin(charToRaw(BCor_Identifiers$rsid[i]), to.write, size = 1, endian="little", useBytes=TRUE)
    writeBin(BCor_Identifiers$position[i], to.write, size = 4, endian="little")
    writeBin(nchar(BCor_Identifiers$chromosome[i]), to.write, size = 2, endian="little")
    writeBin(charToRaw(as.character(BCor_Identifiers$chromosome[i])), to.write, size = 1, endian="little", useBytes=TRUE)
    writeBin(nchar(BCor_Identifiers$allele1[i]), to.write, size = 4, endian="little")
    writeBin(charToRaw(BCor_Identifiers$allele1[i]), to.write, size = 1, endian="little", useBytes=TRUE)
    writeBin(nchar(BCor_Identifiers$allele2[i]), to.write, size = 4, endian="little")
    writeBin(charToRaw(BCor_Identifiers$allele2[i]), to.write, size = 1, endian="little", useBytes=TRUE)
}


## Write correlations out - need to convert from float, and reset NAs -> 208

if(Clevel == 3){

    Cors <- ifelse(is.na(Cors_Float), NA, as.integer((Cors_Float + 1) / (2 ^ (2 - 8))))
    Cors[is.na(Cors)] <- as.integer(208)

    writeBin(Cors, to.write, size = 1, endian="little")

}

if(Clevel == 2){

    Cors <- ifelse(is.na(Cors_Float), NA, as.integer((Cors_Float + 1) / (2 ^ (2 - 64))))
    Cors[is.na(Cors)] <- as.integer(14987979559889010688)

    writeBin(Cors, to.write, size = 8, endian="little")

}

if(Clevel == 1){

    Cors <- ifelse(is.na(Cors_Float), NA, as.integer((Cors_Float + 1) / (2 ^ (2 - 32))))
    Cors[is.na(Cors)] <- as.integer(3489660928)

    writeBin(Cors, to.write, size = 4, endian="little")

}

if(Clevel == 0){

    Cors <- ifelse(is.na(Cors_Float), NA, as.integer((Cors_Float + 1) / (2 ^ (2 - 16))))
    Cors[is.na(Cors)] <- as.integer(53248)

    writeBin(Cors, to.write, size = 2, endian="little")

}

close(to.write)

print("Cors out")
print(length(Cors))
