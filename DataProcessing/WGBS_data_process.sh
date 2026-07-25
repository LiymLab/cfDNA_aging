# WGBS preprocessing and methylation calling pipeline

rmdup_bam_path=/bam/path/
meth_path=/astair/meth

# Sample list
list="WGBS_sample_names"

for sample in ${list}; do

    # Filter low-quality reads and sort BAM files
    samtools view -bh -F 772 -q 20 -@ ${parallel} \
        ${rmdup_bam_path}/${sample}.rmdup.bam | \
        samtools sort -@ ${parallel} \
        -o ${rmdup_bam_path}/${sample}_QC.bam -

    # Call CpG methylation ratios using astair
    # WGBS mode with C-to-T conversion
    astair call \
        -i ${rmdup_bam_path}/${sample}_QC.bam \
        -f hg38.fa \
        --context CpG \
        -scl 5 \
        -t ${parallel} \
        -d ${meth_path} \
        -m CtoT

done
