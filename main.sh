#!/bin/bash
set -e
set -o pipefail

# Capture the start time
start_time=$(date +%s)

# Default values
default_VCmethods_bulk="GATK"
default_VCmethods_single_cell="GATK"
default_VCmethods_exome="GATK_exome"
default_nThreads=40
default_nRAM=250 # Default nRAM value

# Set default values
projectName=""
dataType=""
VCmethods=""
nThreads=""
nRAM="" # Initialize nRAM

echo "Checking inputs..."

# Function to display usage message
usage() {
    echo "Wrong syntax. Usage: $0 -i <pathToInput> -p <projectName> -d <dataType ('bulk' or 'exome' or 'vcf')> -v '<VCmethods>' (GATK) -n <nThreads> -m <nRAM>"

    exit 1
}

# Parse flags
while getopts ":i:p:d:v:n:m:" opt; do
    case $opt in
        i)
            pathToInput="$OPTARG"
            ;;
        p)
            projectName="$OPTARG"
            ;;
        d)
            dataType="$OPTARG"
            ;;
        v)
            VCmethods="$OPTARG"
            ;;
        n)
            nThreads="$OPTARG"
            ;;
        m)
            nRAM="$OPTARG"
            ;;
        \?)
            echo "Invalid option: -$OPTARG" >&2
            usage
            ;;
        :)
            echo "Option -$OPTARG requires an argument." >&2
            usage
            ;;
    esac
done

# Check if required flags are provided
if [[ -z $pathToInput || -z $projectName || -z $dataType ]]; then
    echo "Missing required arguments."
    usage
fi


# Set default values if not provided
if [[ -z $VCmethods ]]; then
    if [[ $dataType == "single-cell" ]]; then
        VCmethods="$default_VCmethods_single_cell"
    elif [[ $dataType == "bulk" ]]; then
        VCmethods="$default_VCmethods_bulk"
    elif [[ $dataType == "exome" ]]; then
        VCmethods="$default_VCmethods_exome"
    fi
fi

if [[ -z $nThreads ]]; then
    nThreads="$default_nThreads"
fi

if [[ -z $nRAM ]]; then
    nRAM="$default_nRAM"
fi


# Call folderSetup.sh with projectName
./utils/folderSetup.sh "$projectName"



# VCF-only mode: prepare a sorted, BGZF-compressed and indexed input.
if [[ "$dataType" == "vcf" ]]; then
    [[ -f "$pathToInput" ]] || { echo "Input VCF not found" >&2; exit 1; }
    [[ "$pathToInput" == *.vcf || "$pathToInput" == *.vcf.gz ]] || usage
    outputDir="results/${projectName}/VCF"
    mkdir -p "$outputDir"
    pathToVariants="$outputDir/variants.vcf.gz"
    # Use a temporary output even if input is already at the destination.
    tmpVCF=$(mktemp "$outputDir/.input.XXXXXX.vcf.gz")
    trap 'rm -f -- "$tmpVCF" "$tmpVCF.tbi"' EXIT
    bcftools sort -Oz -o "$tmpVCF" "$pathToInput"
    bcftools index -t "$tmpVCF"
    rm -f -- "$pathToVariants.tbi" "$pathToVariants.csi"
    mv -- "$tmpVCF" "$pathToVariants"
    mv -- "$tmpVCF.tbi" "$pathToVariants.tbi"
    trap - EXIT
    folders=(VCF)
else

### ALignment     
if [[ $dataType == "bulk" ]]; then
    pathToBam="data/${projectName}/STARaligner/Aligned_sorted.out.bam"

    if [ ! -f "$pathToBam" ]; then
        python bulkAlignment.py "$pathToInput" "$projectName" "$nThreads" "$nRAM"
        echo "Aligned reads are now saved in $pathToBam."
    else
      echo "Alignment already exists."
    fi
    
elif [[ $dataType == "exome" ]]; then
    pathToBam="data/${projectName}/bwa/Aligned_sorted.bam"

    if [ ! -f "$pathToBam" ]; then
        python exomeAlignment.py "$pathToInput" "$projectName" "$nThreads" "$nRAM"
       echo "Aligned reads are now saved in $pathToBam."
    else
        echo "Alignment already exists."
    fi

fi


# Assuming VCmethods can contain multiple methods separated by spaces
# Convert VCmethods to an array
IFS=' ' read -r -a vc_methods_array <<< "$VCmethods"

# Function to check if an array contains a value
containsElement () {
  local e match="$1"
  shift
  for e; do [[ "$e" == "$match" ]] && return 0; done
  return 1
}

# Function to run Python scripts with error handling
runPythonScript() {
    local scriptName=$1
    shift
    python "$scriptName.py" "$@"
    if [ $? -ne 0 ]; then
        echo "$scriptName has encountered an error, pipeline will continue"
    fi
}


#exome GATK
if containsElement "GATK_exome" "${vc_methods_array[@]}"; then
    # Call GATK_exome.py script with error handling
    runPythonScript "GATK_exome" "$pathToBam" "$projectName" "$nRAM"
fi


##GATK
# Now, for each possible method, check if it's in the array and call the corresponding script with error handling
if containsElement "GATK" "${vc_methods_array[@]}"; then
    # Call GATK.py script with error handling
    runPythonScript "GATK" "$pathToBam" "$projectName" "$dataType" "$nRAM"
fi


# Only process folders containing a variant call file.
folders=()
for vcf in "results/${projectName}"/*/variants.vcf.gz; do
    [[ -f "$vcf" ]] || continue
    folder=$(basename "$(dirname "$vcf")")
    [[ "$folder" == VCF ]] && continue
    folders+=("$folder")
done
fi

[[ ${#folders[@]} -gt 0 ]] || { echo "No variant calls found" >&2; exit 1; }

# Shared annotation, conversion, scoring and reporting for all input types.
for folder in "${folders[@]}"; do
    outputDir="results/${projectName}/${folder}"
    pathToVariants="$outputDir/variants.vcf.gz"
    pathToAnnotatedVariants="$outputDir/variants_annotated_full.vcf.gz"
    # Rerun annotation to avoid reusing results from a different input VCF.
    rm -f -- "$outputDir/variants_annotated.vcf.gz" "$outputDir/variants_annotated.vcf.gz.tbi" "$pathToAnnotatedVariants" "$pathToAnnotatedVariants.tbi"
    python variantAnnotation.py "$pathToVariants" "$projectName" "$nThreads" "$folder"
    [[ -s "$pathToAnnotatedVariants" ]] || { echo "Missing annotated VCF" >&2; exit 1; }
    reportDir="$outputDir/report"
    mkdir -p "$reportDir"
    python convertVCFtoCSV.py "$pathToAnnotatedVariants" "$reportDir/allAnnotated.csv"
    python scoreVariants.py "$reportDir/allAnnotated.csv" "$reportDir/all_variants_scored.csv.gz"
    report_args=()
    count_tmp=""
    if [[ "$dataType" == "bulk" && "$folder" == "GATK" ]]; then
        count_tmp=$(mktemp -d)
        trap 'rm -rf -- "$count_tmp"' EXIT
        python countGeneBodies.py \
            --gtf data/resources/GCA_000001405.15_GRCh38_full_analysis_set.refseq_annotation.gtf \
            --bam "$outputDir/HCbamout.bam" \
            --output "$count_tmp/gene_body_counts.tsv" --threads "$nThreads"
        report_args+=(--gene-counts "$count_tmp/gene_body_counts.tsv")
    fi
    python generateReport.py "$reportDir/all_variants_scored.csv.gz" "$reportDir/report.html" \
        --sample "$projectName" --fastqc-dir "results/${projectName}/fastqc" "${report_args[@]}"
    if [[ -n "$count_tmp" ]]; then
        rm -rf -- "$count_tmp"
        trap - EXIT
    fi
    rm -f -- "$reportDir/genes.saf" "$reportDir/gene_body_counts.tsv" "$reportDir/gene_body_counts.tsv.summary"
done

echo "Pipeline finished."

# Capture the end time
end_time=$(date +%s)

# Calculate the duration
duration=$((end_time - start_time))

# Convert start and end time to human-readable format
start_time_human=$(date -d "@$start_time" "+%Y-%m-%d %H:%M:%S")
end_time_human=$(date -d "@$end_time" "+%Y-%m-%d %H:%M:%S")

# Output the results
echo "Start Time: $start_time_human"
echo "End Time: $end_time_human"
echo "Duration: $duration seconds"

