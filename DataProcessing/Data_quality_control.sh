# cfTAPS quality control pipeline

bam_path=/bam/path/
conversion_path=/QC/conversion_path
mbias_path=/QC/mbias_path
fragment_distribution_path=/QC/fragment_distribution_path

# Sample list
list="cftaps_sample_names"

for sample in ${list}; do

    # Estimate conversion efficiency using spike-in control
    astair call \
        -i ${bam_path}/${sample}.bam \
        -f spike_in.fasta \
        --context all \
        -t ${parallel} \
        -d ${conversion_path}

    # Generate M-bias plot for conversion bias assessment
    astair mbias \
        -f hg38.fa \
        -i ${bam_path}/${sample}.bam \
        --read_length ${read_length} \
        -t ${parallel} \
        -d ${mbias_path}

    # Calculate fragment size distribution
    picard CollectInsertSizeMetrics \
        INPUT=${bam_path}/${sample}.bam \
        OUTPUT=${fragment_distribution_path}/${sample}_Insertsize.txt \
        H=${fragment_distribution_path}/${sample}_Insertsize.pdf

done
