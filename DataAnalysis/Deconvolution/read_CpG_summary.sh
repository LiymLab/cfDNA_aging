bam_path=/bam/path/
output_path=/Deconv/output

list="cftaps_sample_names"

# Extract CpG marker regions and summarize methylation levels for deconvolution
for sample in ${list}; do

    # Extract reads overlapping predefined marker regions
    samtools view -bh -@ ${parallel} \
        -L marker_hg38.bed \
        ${bam_path}/${sample}.bam | \
        samtools sort -@ ${parallel} \
        -o ${output_path}/${sample}_marker.bam -

    # Summarize CpG methylation information read-level
    astair summarise \
        -i ${output_path}/${sample}_marker.bam \
        -f hg38.fa \
        -t ${parallel} \
        -d ${output_path} \
        -co CpG

done
