#!/usr/bin/env nextflow
nextflow.enable.dsl=2

params.reads = "data/*{1,2}.fastq"
params.reference = "/data2/deepak/chipseq/reference/mm10"
params.reference_fasta = "/data2/deepak/chipseq/reference/mm10.fa"
params.chrm_size = "/data2/deepak/chipseq/reference/mm10_chrm_sizes"
params.reports_outdir =   "/data2/deepak/SMRT_pol2_chipseq/reports"
params.alignmnet_outdir = "/data2/deepak/SMRT_pol2_chipseq/alignment"
params.bedgraph_outdir =  "/data2/deepak/SMRT_pol2_chipseq/bedgraph"
params.tagdir_outdir =  "/data2/deepak/SMRT_pol2_chipseq/tagdir"
params.singleEnd = false


ch = Channel.fromFilePairs( params.reads, size: params.singleEnd ? 1 : 2 )
   .ifEmpty { exit 1, "Cannot find any reads matching: ${params.reads}\nNB: Path needs to be enclosed in quotes!\nIf this is single-end data, please specify --singleEnd on the command line." }

//ch.view()
//Quality check
process FASTQC {
    //conda '/userdata/deepak/tools/miniconda3/envs/chipseq'
	publishDir params.reports_outdir, mode : 'copy'
    
	input:
	tuple val(sample_id), path(reads_file) 
	
	output:
    //stdout
	path '*.{zip,html}'

	script:
	"""
	fastqc -q ${reads_file}
    
	"""
}
//mapping
process align {
    //conda '/userdata/deepak/tools/miniconda3/envs/chipseq'
	publishDir params.alignmnet_outdir, mode : 'copy'

	input:
	tuple val (sample_id), path (reads_file)
	val ref
	
	output:
    //stdout
    tuple val(sample_id), path ("${sample_id}_sorted.bam"), emit: align_ch, optional: true


	script:
    if (params.singleEnd) {
	    """
        bowtie2 -x $ref -U ${reads_file} -p 3 | samtools view -bS - | samtools sort -@ 4 -T /data2/deepak/SMRT_pol2_chipseq/TMP > ${sample_id}_sorted.bam
        """
    }

    else {
        """
        bowtie2 -x $ref -1 ${reads_file[0]} -2 ${reads_file[1]}  -p 3 | samtools view -bS - | samtools sort -@ 4 > ${sample_id}_sorted.bam
        """
    }
	
}
//Indexing bam file
process align_index {
    //conda '/userdata/deepak/tools/miniconda3/envs/chipseq'
	publishDir params.alignmnet_outdir, mode : 'copy'

	input:
	tuple val (sample_id), path (reads_file)

    output:
    tuple val(sample_id), path ("${sample_id}_stats.txt"), path ("${sample_id}_sorted.bam.bai")

    script:
    """
    samtools flagstat ${reads_file} > ${sample_id}_stats.txt
    samtools index -b ${reads_file}
    """
}

process markduplicates {
    //conda '/userdata/deepak/tools/miniconda3/envs/chipseq'
    publishDir params.alignmnet_outdir, mode : 'copy'
    input:
    tuple val (sample_id), path (reads_file) 

    output:
    //stdout
    // tuple val(sample_id), path ("${sample_id}_dedup.bam"), path("${sample_id}_dedup.table"), emit: markduplicates_ch, optional: true
    tuple val(sample_id), path ("*_dedup.{bam,bam.bai,table}"), emit: markduplicates_ch, optional: true
    //samtools index -b ${sample_id}_dedup.bam

    script:
    """
    picard MarkDuplicates TMP_DIR=/data2/deepak/SMRT_pol2_chipseq/TMP I=${reads_file} O=${sample_id}_dedup.bam M=${sample_id}_dedup.table REMOVE_DUPLICATES=true AS=true VALIDATION_STRINGENCY=LENIENT
    samtools index -b ${sample_id}_dedup.bam
    """
}

process final_stat {
    //conda '/userdata/deepak/tools/miniconda3/envs/chipseq'
	publishDir params.alignmnet_outdir, mode : 'copy'
	input:
	tuple val (sample_id), path (reads_file)
    

    output:
    //stdout
    tuple val(sample_id), path ("${sample_id}_final_stats.txt")

    script:
    """
    samtools flagstat ${reads_file[0]} > ${sample_id}_final_stats.txt
    """
}



process tagdir {
    //conda '/userdata/deepak/tools/miniconda3/envs/chipseq'
	publishDir params.tagdir_outdir, mode : 'copy'

	input:
	tuple val (sample_id), path (reads_file)
    val tag_dir

    output:
    //stdout
    tuple val (sample_id), val ("${tag_dir}/${sample_id}"),  emit: tagdir_ch, optional: true

    script:
    """
    makeTagDirectory $tag_dir/${sample_id} ${reads_file[0]}
    """
}


//bedgraph
process bigWig {
    //conda '/userdata/deepak/tools/miniconda3/envs/chipseq'
	publishDir params.bedgraph_outdir, mode : 'copy'
	input:
	tuple val (sample_id), val (reads_file)
    val tag_dir
    val chrm_size
    output:
    //stdout
    tuple val(sample_id), path ("${sample_id}.bigWig")

    script:
    """
    makeUCSCfile ${reads_file} -bigWig $chrm_size  -fsize 1e20 -o ${sample_id}.bigWig
    """
}

workflow {
 fastqc_ch = FASTQC(ch)
 align_ch = align(ch, params.reference)
 align_index(align.out.align_ch)
 //align_stat(align.out.align_ch)
 markduplicates_ch = markduplicates(align.out.align_ch)
 final_stat(markduplicates.out.markduplicates_ch)
 //markduplicates_ch.view()
 tagdir_ch = tagdir(markduplicates.out.markduplicates_ch, params.tagdir_outdir)
 tagdir_ch.view()

 bigWig(tagdir.out.tagdir_ch, params.tagdir_outdir, params.chrm_size).view()

}
