### Run as Rscript Cors_To_Unpacked_BCor.R [Full path to cors, as cors.*.gz] [Full path to metadata, as mdat.*.gz] [Full path to b37 variant file] [Full path to output prefix] ["iceland" / "denmark"]

### Install packages - unhash below if needed

# install.packages("data.table")


### Load libraries

library(data.table)
library(dplyr)

### Get command line arguments 

args <- commandArgs(trailingOnly=TRUE)
print(args)

### Load data

Cors <- fread(args[1], data.table=F)
MetaData <- fread(args[2], data.table=F)
Hg37 <- fread(args[3], data.table=F)

### Check Cors are equal to the lower triangle of full correlation matrix [triangle number of MetaDataLength], minus the diagonal [MetaDataLength]

MetaDataLength <- dim(MetaData)[1]

LowerTriangle <- ((MetaDataLength*(MetaDataLength+1))/2) - MetaDataLength

ifelse(dim(Cors)[1] == LowerTriangle,
    print("Length consistent"),
    stop("MetaData not same length as Cors!")
)

### Add BP to MetaData

## Add column names to MetaData

names(MetaData) <- c("SNP", "CHR_Meta", "A1_Meta", "A2_Meta")

## Merge MetaData with Hg37 by SNP

MetaData_Hg37 <- left_join(MetaData, Hg37)

## Check all entries in MetaData_Hg37 have a BP

if(sum(is.na(MetaData_Hg37$BP)) > 0){

    print("Entries in MetaData not present in variant list!")

}

### Keep MetaData columns

MetaData <- MetaData_Hg37[,c("SNP", "CHR_Meta", "BP", "A1_Meta", "A2_Meta")]

### Rename MetaData columns

names(MetaData) <- c("rsid", "chromosome", "position", "allele1", "allele2") 

### Write output

## Cors output has this format: Cor_INTEGER_FORMAT
## No header
## No diagonals
## Cors ordered by column (i.e. all column 1 entries before all column 2 entries)

# CorMat is a full matrix of correlations - retain only the lower diagonal, in column order [lower.tri()]
# Convert to integer format [as.integer()], assuming a compression level of 2 bytes (Clevel=0 in bcor parlance)
# Conversion is as decribed in http://www.christianbenner.com/bcor_v1.1.html

Cor_Output <- as.integer(
    (Cors$V1 + 1) / (2 ^ (2 - 16))
)

# Set NAs to integer missing value for Clevel=0 from http://www.christianbenner.com/bcor_v1.1.html

Cor_Output[is.na(Cor_Output)] <- as.integer(53248)

# Write out

write.table(Cor_Output, paste0(args[4], ".bcor.correlations.txt"), col.names=F, row.names=F, quote=F)


## Meta data needs to be output as in format SNP_ID BP CHR A1 A2 SNP_ID_LENGTH LINE_0_BASED BP_LENGTH CHR_LENGTH A1_LENGTH A2_LENGTH
## No header

MetaData_For_Output <- data.frame(rsid = MetaData$rsid,
    bp = MetaData$position,
    chr = MetaData$chromosome,
    a1 = MetaData$allele1,
    a2 = MetaData$allele2,
    rsid_length = nchar(MetaData$rsid),
    line = as.numeric(rownames(MetaData)) - 1,
    bp_length = nchar(MetaData$position),
    chr_length = nchar(MetaData$chromosome),
    a1_length = nchar(MetaData$allele1),
    a2_length = nchar(MetaData$allele2))

# Write out

write.table(MetaData_For_Output, paste0(args[4], ".bcor.identifiers.txt"), col.names=F, row.names=F, quote=F)

## Write out header information

# Create header information for bcor

# Magic number is always "bcor1.1"

# SBCOR_file is the size of the bcor file in bytes
# This is SNPStart [see below] + the number of cors [length(Cor_Output)] * bytes per cor [2, with Clevel set to be 0]

# NSamples is 351669 from PGC3 sample size for Iceland, 159343 PGC3 sample size for Denmark

# NSNPs is dim(MetaData)[1]

# Clevel is set to be 0

# SNPStart is the integer position of the first SNP entry in the BCor
# This is as.integer(7 + 8 + 4 + 4 + 1 + 8 + sum(LBlock) + (4*NSNPs)), following the logic described at http://christianbenner.com/bcor_v1.1.html
# Namely, MagicNumber = 7 bytes, SBCOR_file = 8 bytes, NSamples = 4 bytes, NSNPS = 4 bytes, Clevel = 1 byte, SNPStart = 8 bytes
# LBlock is as defined below

LBlock <- NA

NSNPs <- dim(MetaData)[1]

for(i in 1:NSNPs){
    LBlock[i] <-as.integer(20 +
                           nchar(MetaData$rsid[i]) +
                           nchar(MetaData$chromosome[i]) +
                           nchar(MetaData$allele1[i]) +
                           nchar(MetaData$allele2[i]))
}

SNPStart <- as.integer(7 + 8 + 4 + 4 + 1 + 8 + sum(LBlock) + (4*NSNPs))

SBCOR_file <- as.integer(SNPStart + (2*length(Cor_Output)))

# Write out

sink(paste0(args[4],".bcor.header.txt"))

if(tolower(args[5]) == "iceland"){

    cat(paste0("Header information from ",args[1],", in format described at http://christianbenner.com/bcor_v1.1.html"),
        paste0("MagicNum: bcor1.1"),
        paste0("SBCOR_file: ", SBCOR_file),
        paste0("NSamples: 351669"),
        paste0("NSNPs: ", NSNPs),
        paste0("Clevel: 0"),
        paste0("SNPStart: ", SNPStart),
        sep="\n")

}

if(tolower(args[5]) == "denmark"){

    cat(paste0("Header information from ",args[1],", in format described at http://christianbenner.com/bcor_v1.1.html"),
        paste0("MagicNum: bcor1.1"),
        paste0("SBCOR_file: ", SBCOR_file),
        paste0("NSamples: 159343"),
        paste0("NSNPs: ", NSNPs),
        paste0("Clevel: 0"),
        paste0("SNPStart: ", SNPStart),
        sep="\n")

}

sink()