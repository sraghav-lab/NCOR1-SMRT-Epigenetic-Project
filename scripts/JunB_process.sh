source /userdata/deepak/tools/miniconda3/etc/profile.d/conda.sh
conda activate chipseq

wait

parallel --verbose -j 4 'bowtie2 -x /data2/deepak/NCOR1_SMRT_data/chipseq/reference/mm10 -1 rawdata/{}_R1_001.fastq.gz -2 rawdata/{}_R2_001.fastq.gz  -p 3 | samtools view -bS - | samtools sort -@ 4 > alignment/{}_sorted.bam' ::: $(cat files.list)

wait
parallel --verbose -j 4 'samtools index alignment/{}_sorted.bam' ::: $(cat files.list)

wait
parallel --verbose -j 4 'samtools flagstat alignment/{}_sorted.bam > alignment/{}_stat.txt' ::: $(cat files.list)

wait
parallel --verbose -j 4 'picard -Xmx20G MarkDuplicates TMP_DIR=/data2/deepak/NCOR1_SMRT_data/Chipseq_IBSD/Junb_chipseq_6h/TMP I=alignment/{}_sorted.bam O=alignment/{}_sorted_dedup.bam M=alignment/{}_dedup.table REMOVE_DUPLICATES=true AS=true VALIDATION_STRINGENCY=LENIENT' ::: $(cat files.list)

wait
parallel --verbose -j 4 'samtools index alignment/{}_sorted_dedup.bam' ::: $(cat files.list)

wait
parallel --verbose -j 4 'samtools flagstat alignment/{}_sorted_dedup.bam > alignment/{}_final_stat.txt' ::: $(cat files.list)

wait
parallel --verbose -j 4 'makeTagDirectory tagdir/{} alignment/{}_sorted_dedup.bam' ::: $(cat files.list)

wait
makeUCSCfile tagdir/{} -bigWig /data2/deepak/NCOR1_SMRT_data/chipseq/reference/mm10_chrm_sizes -fsize 1e20 -o bedgraph/{}.bigWig
