#!/bin/bash

# activate the conda environment (comment out if already active)
source ~/anaconda3/bin/activate salmon

# **set the GSE folder**
GSE_DIR=$(pwd)  # use the current folder as the GSE folder
echo "Working in directory: $GSE_DIR"

# **create the output folder**
mkdir -p ./fastq ./quants ./readcount ./TPM

# **read the list of SRR accessions**
SRR_LIST=( $(cat ./SRR_Acc_List.txt) )

# **process each sample**
for sample in "${SRR_LIST[@]}"; do
    echo "Processing sample: $sample"

    # download the SRA file with prefetch
    prefetch ${sample}
    if [ $? -ne 0 ]; then
        echo "Error: Failed to download ${sample} with prefetch." >> error.log
        continue
    fi

    # convert to FASTQ with fasterq-dump
    fasterq-dump ${sample} --split-files --outdir ./fastq --verbose
    if [ $? -ne 0 ]; then
        echo "Error: Failed to convert ${sample} to FASTQ format." >> error.log
        continue
    fi
    
    
       # delete the folder named after the sample (created by prefetch)
    echo "Deleting folder: ${sample}"
    rm -rf ${sample}
    if [ $? -ne 0 ]; then
        echo "Error: Failed to delete folder ${sample}" >> error.log
        continue
    fi
    
# **quantify with Salmon**
    salmon quant -i /lustre/home/users/exr/pangenome/Ecoli/Ecoli_index/ -l A \
        -r ./fastq/${sample}*.fastq \
        -p 8 -o ./quants/${sample}_quant        
    if [ $? -ne 0 ]; then
        echo "Error: Salmon quantification failed for $sample"
        continue
    fi
    
    # **extract NumReads and TPM**
    cat ./quants/${sample}_quant/quant.sf | cut -f 5 | awk -v samp=${sample} 'NR==1 {$1=samp}1' > ./readcount/${sample}_readcount.txt
    cat ./quants/${sample}_quant/quant.sf | cut -f 4 | awk -v samp=${sample} 'NR==1 {$1=samp}1' > ./TPM/${sample}_TPM.txt
    cat ./quants/${sample}_quant/quant.sf | cut -f 1 > info.txt

    # **merge the results**
    paste ./info.txt ./readcount/*.txt > readcount.txt
    paste ./info.txt ./TPM/*.txt > TPM.txt

    # **clean up SRA files**
    rm -rf ~/ncbi/public/sra/${sample}.sra
    rm -rf ~/ncbi/public/sra/${sample}.sra.cache

    echo "Processing complete for $sample."
done

echo "All samples processed."


# **delete temporary folders**
rm -rf ./fastq ./quants ./readcount ./TPM
echo "Temporary files deleted."