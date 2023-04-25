### Run as Rscript RepackBCOR.R \
### [bcor header] \
### [bcor identifiers] \
### [bcor correlations] \
### [outname.bcor ]

### Get command line args

args <- commandArgs(trailingOnly=TRUE)

print(args)

### Install packages if needed

# install.packages("data.table")

### Load data.table

library(data.table)

### Read in bcor header
### Format is e.g.
# Header information from /home/ivm/GWAS_MDD/LDstore/LDstore_R5_chr10_chrchr10_102462997_103164997.bcor.bcor, as described at http://christianbenner.com/bcor_v1.1.html
# MagicNum: bcor1.1
# SBCOR_file: 2506904
# NSamples: 215644
# NSNPs: 1559
# Clevel: 0
# SNPStart: 77982

BCor_Header <- fread(args[1], skip = 1, head = F)

# Get magic number, and convert to character

MagicNum <- as.character(BCor_Header[1,2])

print("MagicNum")
print(MagicNum)

# Get size (SBCOR_file) of the BCOR file in bytes

SBCOR_file <- as.integer(BCor_Header[2,2])

print("SBCOR_file")
print(SBCOR_file)

# Get number of samples (NSamples) used to compute SNP correlations

NSamples <- as.integer(BCor_Header[3,2])

print("NSamples 1")
print(NSamples)

# Get number of SNPs (NSNPs) for which correlations are available

NSNPs <- as.integer(BCor_Header[4,2])

print("NSNPs 1")
print(NSNPs)

# Get compression level (Clevel), where
#     Clevel = 0 indicates 2 bytes
#     Clevel = 1 indicates 4 bytes
#     Clevel = 2 indicates 8 bytes
#     Clevel = 3 indicates 1 bytes

Clevel <- as.integer(BCor_Header[5,2])

print("Clevel 1")
print(Clevel)

# Get start position of the SNP correlations (SNPStart)

SNPStart <- as.integer(BCor_Header[6,2])

print("SNPStart 1")
print(SNPStart)

### Read in bcor meta data (SNPS, alleles etc)
### Format is e.g.
### chr10_102463206_T_C 102463206 chr10 T C 46 0 19 5 1 1
### chr10_102463274_G_A 102463274 chr10 G A 46 1 19 5 1 1
### chr10_102463871_T_C 102463871 chr10 T C 46 2 19 5 1 1

BCor_Identifiers <- fread(args[2], data.table=F, head=F)

names(BCor_Identifiers) <- c("rsid", "position", "chromosome", "allele1", "allele2", "LBlock", "Zline", "Lrsid", "Lchr", "La1", "La2") 

BCor_Identifiers$chromosome <- as.character(as.numeric(sub(pattern = "chr", x = BCor_Identifiers$chromosome, replacement = "")))

print("BCor_Identifiers 1")
print(head(BCor_Identifiers))

### Read in bcor correlations
### Format is e.g.
### 17881
### 32744
### 32527

if(Clevel == 3){

    ##  Store correlations in vector

    Cors <- fread(args[3], data.table=F, head=F)
    Cors <- as.integer(Cors$V1)

    print("Cors 1")
    print(head(Cors))
    print(length(Cors))

    ## Set missing code to NA - this includes the missing code specified in http://www.christianbenner.com/bcor_v1.1.html
    ## Certain chunks seem to generate a unusually large number of -0.25s that don't correlate with PLINK - this may be a side effect of the abs() set below. Set the values that without abs() -> -1.75 to NA
    
    Cors2Float <- Cors

    Cors2Float[Cors2Float == 208 ] <- NA
    Cors2Float[Cors2Float == -48 ] <- NA

    ## Convert to float format

    Cors_Float <- 2 ^ (2 - 8) * abs(Cors2Float) - 1
}

if(Clevel == 2){

    ##  Store correlations in vector

    Cors <- fread(args[3], data.table=F, head=F)
    Cors <- as.integer(Cors$V1)
    
    print("Cors 1")
    print(head(Cors))
    print(length(Cors))

    ## Set missing code to NA - this includes the missing code specified in http://www.christianbenner.com/bcor_v1.1.html
    ## Certain chunks seem to generate a unusually large number of -0.25s that don't correlate with PLINK - this may be a side effect of the abs() set below. Set the values that without abs() -> -1.75 to NA

    Cors2Float <- Cors
    
    Cors2Float[Cors2Float == 14987979559889010688 ] <- NA
    Cors2Float[Cors2Float == -3458764513820540928 ] <- NA
    
    ## Convert to float format

    Cors_Float <- 2 ^ (2 - 64) * abs(Cors2Float) - 1
}

if(Clevel == 1){

    ##  Store correlations in vector

    Cors <- fread(args[3], data.table=F, head=F)
    Cors <- as.integer(Cors$V1)
    
    print("Cors 1")
    print(head(Cors))
    print(length(Cors))

    ## Set missing code to NA - this includes the missing code specified in http://www.christianbenner.com/bcor_v1.1.html
    ## Certain chunks seem to generate a unusually large number of -0.25s that don't correlate with PLINK - this may be a side effect of the abs() set below. Set the values that without abs() -> -1.75 to NA

    Cors2Float <- Cors
    
    Cors2Float[Cors2Float == 3489660928 ] <- NA
    Cors2Float[Cors2Float == -805306368 ] <- NA
    
    ## Convert to float format

    Cors_Float <- 2 ^ (2 - 32) * abs(Cors2Float) - 1
}

if(Clevel == 0){

    ##  Store correlations in vector

    Cors <- fread(args[3], data.table=F, head=F)
    Cors <- as.integer(Cors$V1)
    
    print("Cors 1")
    print(head(Cors))
    print(length(Cors))

    ## Set missing code to NA - this includes the missing code specified in http://www.christianbenner.com/bcor_v1.1.html
    ## Certain chunks seem to generate a unusually large number of -0.25s that don't correlate with PLINK - this may be a side effect of the abs() set below. Set the values that without abs() -> -1.75 to NA

    Cors2Float <- Cors

    Cors2Float[Cors2Float == 53248 ] <- NA
    Cors2Float[Cors2Float == -12288 ] <- NA
    
    ## Convert to float format

    Cors_Float <- 2 ^ (2 - 16) * abs(Cors2Float) - 1
}

print("Cors Float 1")
print(head(Cors_Float))

### Convert back to bcor format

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

# Write file size - this is SNPStart + the number of cors * bytes per cor

if(Clevel == 3){
    SBCOR_file <- as.integer(SNPStart + (1*length(Cors)))
}

if(Clevel == 2){
    SBCOR_file <- as.integer(SNPStart + (8*length(Cors)))
}

if(Clevel == 1){
    SBCOR_file <- as.integer(SNPStart + (4*length(Cors)))
}

if(Clevel == 0){
    SBCOR_file <- as.integer(SNPStart + (2*length(Cors)))
}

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
writeBin(as.integer(Clevel), to.write, size = 1, endian="little")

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

## Write correlations out

if(Clevel == 3){

    writeBin(Cors, to.write, size = 1, endian="little")

}

if(Clevel == 2){

    writeBin(Cors, to.write, size = 8, endian="little")

}

if(Clevel == 1){

    writeBin(Cors, to.write, size = 4, endian="little")

}

if(Clevel == 0){

    writeBin(Cors, to.write, size = 2, endian="little")

}

close(to.write)

print("Cors out")
print(length(Cors))
