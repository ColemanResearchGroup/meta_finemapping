### Run as Rscript Convert_b38_To_b37.R \
### [Input.bcor] \
### [b38.Positions.txt] \
### [b37.Positions.txt] \
### [Output.bcor]

### Get command line args

args <- commandArgs(trailingOnly=TRUE)

print(args)

### Get data.table and dplyr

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

### Convert b38 positions to b37 positions

## File headers look like:
# CHR BP SNP A1 A2

b38 <- fread(args[2], data.table=F)
b37 <- fread(args[3], data.table=F)

## Rename b37 for simplicity

names(b37) <- paste(names(b37), "_b37", sep="") 
names(b37)[names(b37) == "SNP_b37"] <- "SNP"

## Merge by SNP

# This is a full join, so variants only present in b37 will be included [and only present in b38] with NAs in some columns 
# The header is now:
# SNP CHR BP A1 A2 CHR_b37 BP_b37 A1_b37 A2_b37

b38_b37 <- full_join(b38,b37)

## Confirm allele and chromosome concordance

# Chromosomes should be the same - if not, exit the script because something is wrong

b38_b37$CHR_Concordance <- ifelse(is.na(b38_b37$CHR), "MissingInb38",
                               ifelse(is.na(b38_b37$CHR_b37), "MissingInb37", 
                                   ifelse(b38_b37$CHR == b38_b37$CHR_b37, "Same", NA)
                               )
                           )

if(sum(is.na(b38_b37$CHR_Concordance)) > 0){
    stop("Positions on b37 and b38 are on different chromosomes!")
}

# Alleles should be the same, but are allowed to be swapped or strand flips - if not, exit the script because something is wrong

b38_b37$Allele_Concordance <- ifelse(is.na(b38_b37$A1), "MissingInb38",
                                  ifelse(is.na(b38_b37$A1_b37), "MissingInb37",
                                      ifelse(b38_b37$A1 == b38_b37$A1_b37 & b38_b37$A2 == b38_b37$A2_b37, "Same",
                                          ifelse(b38_b37$A1 == b38_b37$A2_b37 & b38_b37$A2 == b38_b37$A1_b37, "A1A2Swap", 
                                              ifelse( ( (b38_b37$A1 == "A" & b38_b37$A1_b37 == "T") |
							       	                    (b38_b37$A1 == "C" & b38_b37$A1_b37 == "G") |
								                        (b38_b37$A1 == "G" & b38_b37$A1_b37 == "C") |
								                        (b38_b37$A1 == "T" & b38_b37$A1_b37 == "A") ) &
								                      ( (b38_b37$A2 == "A" & b38_b37$A2_b37 == "T") |
							       	                    (b38_b37$A2 == "C" & b38_b37$A2_b37 == "G") |
								                        (b38_b37$A2 == "G" & b38_b37$A2_b37 == "C") |
								                        (b38_b37$A2 == "T" & b38_b37$A2_b37 == "A") ), "Flip",
							                       ifelse( ( (b38_b37$A1 == "A" & b38_b37$A2_b37 == "T") |
							       	                         (b38_b37$A1 == "C" & b38_b37$A2_b37 == "G") |
								                             (b38_b37$A1 == "G" & b38_b37$A2_b37 == "C") |
								                             (b38_b37$A1 == "T" & b38_b37$A2_b37 == "A") ) &
								                           ( (b38_b37$A2 == "A" & b38_b37$A1_b37 == "T") |
							       	                         (b38_b37$A2 == "C" & b38_b37$A1_b37 == "G") |
								                             (b38_b37$A2 == "G" & b38_b37$A1_b37 == "C") |
								                             (b38_b37$A2 == "T" & b38_b37$A1_b37 == "A") ), "FlipSwap", NA
                                                         )
                                                    )
                                                )
                                            )
                                        )
                                    )

if(sum(is.na(b38_b37$Allele_Concordance)) > 0){
    stop("Alleles don't agree!")
}

## Reduce to necessary information

b38_b37 <- b38_b37[,c("CHR", "BP", "A1", "A2", "BP_b37")]

## Convert chromosome to character

b38_b37$CHR <- as.character(b38_b37$CHR)

## Merge with BCor_Identifiers

# BCor_Identifiers has a header like:
# LBlock Zline Lrsid rsid position Lchr chromosome La1 allele1 La2 allele2

# Show head of original BCor_Identifiers

print("BCor_Identifiers before conversion")
print(head(BCor_Identifiers))

# Merge in b38_b37, merging on chromosome and position

names(b38_b37)[names(b38_b37) == "CHR"] <- "chromosome"
names(b38_b37)[names(b38_b37) == "BP"] <- "position"

BCor_Identifiers_b38_b37 <- left_join(BCor_Identifiers, b38_b37)

# The header is now:
# chromosome position LBlock Zline Lrsid rsid Lchr La1 allele1 La2 allele2 SNP A1 A2 BP_b37

## Confirm allele concordance

# May be NAs – warn about this, but don't die

BCor_Identifiers_b38_b37$Allele_Concordance <- ifelse(is.na(BCor_Identifiers_b38_b37$A1), "MissingInb38",
                                                   ifelse(BCor_Identifiers_b38_b37$A1 == BCor_Identifiers_b38_b37$allele1 & BCor_Identifiers_b38_b37$A2 == BCor_Identifiers_b38_b37$allele2, "Same",
                                                       ifelse(BCor_Identifiers_b38_b37$A1 == BCor_Identifiers_b38_b37$allele2 & BCor_Identifiers_b38_b37$A2 == BCor_Identifiers_b38_b37$allele1, "A1A2Swap", 
                                                           ifelse( ( (BCor_Identifiers_b38_b37$A1 == "A" & BCor_Identifiers_b38_b37$allele1 == "T") |
                                                                     (BCor_Identifiers_b38_b37$A1 == "C" & BCor_Identifiers_b38_b37$allele1 == "G") |
                                                                     (BCor_Identifiers_b38_b37$A1 == "G" & BCor_Identifiers_b38_b37$allele1 == "C") |
                                                                     (BCor_Identifiers_b38_b37$A1 == "T" & BCor_Identifiers_b38_b37$allele1 == "A") ) &
                                                                   ( (BCor_Identifiers_b38_b37$A2 == "A" & BCor_Identifiers_b38_b37$allele2 == "T") |
                                                                     (BCor_Identifiers_b38_b37$A2 == "C" & BCor_Identifiers_b38_b37$allele2 == "G") |
                                                                     (BCor_Identifiers_b38_b37$A2 == "G" & BCor_Identifiers_b38_b37$allele2 == "C") |
                                                                     (BCor_Identifiers_b38_b37$A2 == "T" & BCor_Identifiers_b38_b37$allele2 == "A") ), "Flip",
                                                                 ifelse( ( (BCor_Identifiers_b38_b37$A1 == "A" & BCor_Identifiers_b38_b37$allele2 == "T") |
                                                                           (BCor_Identifiers_b38_b37$A1 == "C" & BCor_Identifiers_b38_b37$allele2 == "G") |
                                                                           (BCor_Identifiers_b38_b37$A1 == "G" & BCor_Identifiers_b38_b37$allele2 == "C") |
                                                                           (BCor_Identifiers_b38_b37$A1 == "T" & BCor_Identifiers_b38_b37$allele2 == "A") ) &
                                                                         ( (BCor_Identifiers_b38_b37$A2 == "A" & BCor_Identifiers_b38_b37$allele1 == "T") |
                                                                           (BCor_Identifiers_b38_b37$A2 == "C" & BCor_Identifiers_b38_b37$allele1 == "G") |
                                                                           (BCor_Identifiers_b38_b37$A2 == "G" & BCor_Identifiers_b38_b37$allele1 == "C") |
                                                                           (BCor_Identifiers_b38_b37$A2 == "T" & BCor_Identifiers_b38_b37$allele1 == "A") ), "FlipSwap", NA
                                                                       )
                                                                  )
                                                              )
                                                          )
                                                      )

if(sum(is.na(BCor_Identifiers_b38_b37$Allele_Concordance)) > 0){
    print("Alleles don't agree between BCor and reference!")
    print(table(BCor_Identifiers_b38_b37$Allele_Concordance, useNA="a"))
}

## Replace position with BP_b37

BCor_Identifiers <- BCor_Identifiers_b38_b37[,c("chromosome", "BP_b37", "LBlock", "Zline", "Lrsid", "rsid", "Lchr", "La1", "allele1", "La2", "allele2")]
names(BCor_Identifiers)[names(BCor_Identifiers) == "BP_b37"] <- "position"

# Show head of converted BCor_Identifiers

print("BCor_Identifiers after conversion")
print(head(BCor_Identifiers))

### Convert back to bcor format

print(paste("Outputting converted .bcor to ", args[4], sep=""))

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
