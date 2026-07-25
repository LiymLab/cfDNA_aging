# cfTAPS preprocessing and methylation calling pipeline

data_path=/rawdata/fastq
bam_path=/bam/path/
meth_path=/astair/meth

# Sample list
list="cftaps_sample_names"

for sample in ${list}; do 

    # Adapter trimming and quality filtering using fastp
    fastp -i ${sample}_1_fq.gz -I ${sample}_2_fq.gz \
        -o ${data_path}/${sample}_1_clean.fq.gz \
        -O ${data_path}/${sample}_2_clean.fq.gz \
        -l 35 -u 40 -q 30 -f 6 -F 6

    # Alignment to hg38 reference genome using BWA-MEM
    bwa mem -t ${parallel} -I 500,120,1000,20 \
        /index_path/hg38 \
        ${data_path}/${sample}_1_clean.fq.gz \
        ${data_path}/${sample}_2_clean.fq.gz | \
        samtools view -@ ${parallel} -O BAM > ${bam_path}/${sample}_raw.bam

    # Remove PCR duplicates using Picard
    picard MarkDuplicates \
        INPUT=${bam_path}/${sample}_raw.bam \
        OUTPUT=${bam_path}/${sample}_picard.bam \
        METRICS_FILE=${bam_path}/${sample}_picard.mat \
        REMOVE_DUPLICATES=true

    # Filter low-quality reads and sort BAM files
    samtools view -bh -F 772 -q 20 -@ ${parallel} \
        ${bam_path}/${sample}_picard.bam | \
        samtools sort -@ ${parallel} \
        -o ${bam_path}/${sample}_QC.bam -

    # Call CpG methylation ratios using astair
    astair call -i ${bam_path}/${sample}_QC.bam \
        -f hg38.fa \
        --context all \
        -scl 5 -ecl 5 \
        -t ${parallel} \
        -d ${meth_path}

done
