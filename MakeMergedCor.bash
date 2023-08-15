#!/bin/bash

#####################################################################################
#####################################################################################
############## INITIALISE OPTIONS AND CHECK REQUIRED INPUTS ARE GIVEN ###############
#####################################################################################
#####################################################################################

## Get command line options

die() { echo "$*" >&2; exit 2; }  # complain to STDERR and exit with error
needs_arg() { if [ -z "$OPTARG" ]; then die "No arg for --$OPT option"; fi; }

while getopts :-: OPT; do
    # HT: Adam Katz
    # support long options: https://stackoverflow.com/a/28466267/519360
    if [ "$OPT" = "-" ]; then   # long option: reformulate OPT and OPTARG
	OPT="${OPTARG%%=*}"       # extract long option name
	OPTARG="${OPTARG#$OPT}"   # extract long option argument (may be empty)
	OPTARG="${OPTARG#=}"      # if long option argument, remove assigning `=`
    fi
    case "$OPT" in
	scriptspath )   needs_arg; scriptspath="$OPTARG" ;;
	rpath )         needs_arg; rpath="$OPTARG" ;;
	bcors )         needs_arg; bcors="$OPTARG" ;;
	weights )       needs_arg; weights="$OPTARG" ;;	
	output )        needs_arg; output="$OPTARG" ;;
	na2zero )       needs_arg; na2zero="$OPTARG" ;;
	b37 )           needs_arg; b37="$OPTARG" ;;		
	??* )           die "Illegal option --$OPT" ;;  # bad long option
	? )             exit 2 ;;  # bad short option (error reported via getopts)
    esac
done
shift $((OPTIND-1)) # remove parsed options and args from $@ list

## Check required commands exist - print helptext if no input exists

# HT: Lionel
# https://stackoverflow.com/a/13864829/2518990

if [ -z ${rpath+x} ] || [ -z ${bcors+x} ] || [ -z ${output+x} ] || [ -z ${weights+x} ] || [ -z ${b37+x} ]
then
    echo -e "\nERROR: Must provide all of --rpath, --bcors, --weights, --b37, and --output"
    echo "
    All flags possible and required for the pipeline are listed below.

    Note the '--' flags and the necessity for arguments to be attached to flags with '='

    --rpath
        - MANDATORY
        - Path to R executable, not including the executable itself
        - i.e. if R is found at /usr/bin/R, then this should be '/usr/bin'
    --bcors
        - MANDATORY
        - List of full paths to bcors, in a quoted, space-delimited line
    --weights
        - MANDATORY
        - List of cohort weights, in a quoted, space-delimited line
        - If using sample Ns as weights, Ns for case-control cohorts should be NCase + NControl 
    --output
	- MANDATORY
        - Prefix of output file name
	- Will overwrite any files with same names (see [Output](#output) below)!
    --scriptspath
        - OPTIONAL
        - Path to meta_finemapping scripts
	- Defaults to "." if not set 
    --na2zero
        - OPTIONAL
        - TRUE/FALSE
        - If TRUE, sets any pairwise LD estimates with a value of NA in the final output to be 0
	- If FALSE (default), leaves them as NA
	- Set this to FALSE if additional bcors need to added to the meta-analysis that are not in current run
	- Set this to TRUE if all bcors are analysed in one run (or if it is the final run of the meta-analysis)   
    --b37
        - MANDATORY
	- Whitespace delimited file containing columns 'CHR SNP BP' for hg37 positions of variants in the bcor
        - Other columns are allowed, will be ignored 
        - Columns names must be CHR SNP BP
"
    exit
fi

if [ -z ${scriptspath+x} ]
then
    scriptspath=.
fi

## Put bcors and weights in arrays

bcorarray=($bcors)

weightsarray=($weights)

## Get number of bcors and weights

lenbcorarray=${#bcorarray[@]}

lenweightsarray=${#weightsarray[@]}

## Die if lengths differ

if [ $lenbcorarray -lt $lenweightsarray ]
then
    echo "Fewer bcors than weights"
    exit
fi

if [ $lenbcorarray -gt $lenweightsarray ]
then
    echo "More bcors than weights"
    exit
fi

## Split bcors and weights to individual arguments

for n in $(seq 1 $lenbcorarray)
do
    declare "bcor$n"="${bcorarray[$n-1]}"
    declare "weight$n"="${weightsarray[$n-1]}"
done

## Report number of bcors is correct

echo -e "\n$lenbcorarray bcors will be processed"

### Get SNP names and lower diag names

for bcorprefix in ${bcorarray[@]}
do
    $rpath/Rscript $scriptspath/GetSNPs.R $bcorprefix.bcor $b37 $bcorprefix.snps
    sh $scriptspath/Pairwise_Lower_Diag.sh <(awk '{print $3"_"$2}' $bcorprefix.snps | uniq) $bcorprefix.lower.diag.names
done

### Purge non-sumstat SNPs

for bcorprefix in ${bcorarray[@]}
do
    $rpath/Rscript $scriptspath/Purge_SNPs_Not_In_Variant_List.R $bcorprefix.bcor $b37 $bcorprefix.lower.diag.names $bcorprefix.temp.bcor
done

### Remake SNPs and lower diag names

for bcorprefix in ${bcorarray[@]}
do
    $rpath/Rscript $scriptspath/GetSNPs.R $bcorprefix.temp.bcor $b37 $bcorprefix.snps
    sh $scriptspath/Pairwise_Lower_Diag.sh <(awk '{print $3"_"$2}' $bcorprefix.snps | uniq) $bcorprefix.lower.diag.names
done

### Make merged cor file - first two bcors

# Run as Rscript Make_Merged_Cor_File [1st .bcor] [Lower diagonal names of 1st .bcor, as above] [2nd bcor] [lower diagonal names of 2nd .bcor] [outname]

## Combine snps

cat $bcor1.snps $bcor2.snps | sort -k2,2g > $output.snps

## Distinguish duplicate SNPs

$rpath/Rscript $scriptspath/Make_Duplicates_Unique.R \
	       $output.snps \
	       $b37

## Generate lower diags
## MODIFICATION 2023-04-20: Change from matching rsIDs to matching CHR_POS

sh $scriptspath/Pairwise_Lower_Diag.sh <(awk '{print $3"_"$2}' $output.snps | uniq) $output.lower.diag.names
    
$rpath/Rscript $scriptspath/Make_Merged_Cor_File.R \
	       $bcor1.temp.bcor \
	       $bcor1.lower.diag.names \
	       $bcor2.temp.bcor \
	       $bcor2.lower.diag.names \
	       $weight1 \
	       $weight2 \
	       $output.lower.diag.names \
	       $output.bcor \
	       $output.weight \
	       $b37

if [ $lenbcorarray -gt 2 ]
then
    for bcorprefix in ${bcorarray[@]:2}
    do
	
	## Get output snps

	$rpath/Rscript $scriptspath/GetSNPs.R $output.bcor $b37 $output.snps

	## Combine snps
	
	cat $bcorprefix.snps $output.snps | sort -k2,2g > $output.temp.snps

	## Distinguish duplicate SNPs

	$rpath/Rscript $scriptspath/Make_Duplicates_Unique.R \
		       $output.temp.snps \
		       $b37
	
	## Generate lower diags

	sh $scriptspath/Pairwise_Lower_Diag.sh <(awk '{print $3"_"$2}' $output.snps | uniq) $output.lower.diag.names

	sh $scriptspath/Pairwise_Lower_Diag.sh <(awk '{print $3"_"$2}' $output.temp.snps | uniq) $output.temp.lower.diag.names

	## Obtain bcor weight

        for i in ${!bcorarray[@]}
	do
	    if [[ ${bcorarray[$i]} = ${bcorprefix} ]]
	    then
		weightindex=${i}
	    fi
	done

	bcorweight=${weightsarray[$weightindex]}
	
	## Obtain previous output weight

	outputweight=$(cat $output.weight)
	
	$rpath/Rscript $scriptspath/Make_Merged_Cor_File.R \
		   $output.bcor \
		   $output.lower.diag.names \
		   $bcorprefix.temp.bcor \
		   $bcorprefix.lower.diag.names \
		   $outputweight \
		   $bcorweight \
		   $output.temp.lower.diag.names \
		   $output.bcor \
		   $output.weight \
		   $b37
    done
    
fi

if [ $na2zero == "TRUE" ] || [ $na2zero == "T" ]
then
    
    $rpath/Rscript $scriptspath/GetSNPs.R $output.bcor $b37 $output.snps

    sh $scriptspath/Pairwise_Lower_Diag.sh <(awk '{print $3"_"$2}' $output.snps | uniq) $output.lower.diag.names
    
    $rpath/Rscript $scriptspath/Convert_NAs_To_Zeroes.R $output.bcor $b37 $output.lower.diag.names
fi

## Clean up

# for bcorprefix in ${bcorarray[@]}
# do
#     rm -f $bcorprefix.temp.bcor $bcorprefix.lower.diag.names $bcorprefix.snps
# done

# rm -f $output.temp.lower.diag.names $output.lower.diag.names $output.snps $output.temp.snps
