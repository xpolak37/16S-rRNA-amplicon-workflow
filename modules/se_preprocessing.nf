process MERGING_READS {
    publishDir "${params.outdir}/bbmap", mode: 'copy'
    
    input:
    tuple val(sample_id), path(read1), path(read2)
    
    output:
    tuple val(sample_id), path("${sample_id}-mergedpairs.fastq.gz"), emit: reads
    
    script:
    """
    bbmerge.sh \\
    in1=${read1} \\
    in2=${read2} \\
    qtrim=r \\
    trimq=${params.bbmap_trimq} \
    maxlength=${params.bbmap_maxlength} \
    mininsert=${params.bbmap_mininsert} \
    threads=${task.cpus} \
    out=${sample_id}-mergedpairs.fastq.gz \
    outu=/dev/null
    """
}


process ORIENTING_READS {
    publishDir "${params.outdir}/oriented", mode: 'copy'
    input:
    tuple val(sample_id), path(reads)
    path(orienting_db)
    
    output:
    tuple val(sample_id), path("${sample_id}-oriented.fastq.gz"), emit: reads
    
    script:
    """
    vsearch -orient ${reads} \\
        -db ${orienting_db} \\
        -fastqout ${sample_id}-oriented.fq \\
        -threads ${task.cpus}

    gzip -c ${sample_id}-oriented.fq > ${sample_id}-oriented.fastq.gz
    """
}

// Orient merged reads against SILVA and split them by strand.
// Reverse reads are reverse-complemented by vsearch but kept in their own file,
// so DADA2 learns a separate error model for them.
process SPLIT_ORIENT_SE {
    tag "$sample_id"
    publishDir "${params.outdir}/oriented_split", mode: 'copy'

    input:
    tuple val(sample_id), path(reads)
    path(orienting_db)

    output:
    tuple val(sample_id), path("${sample_id}_fwd.fastq"), path("${sample_id}_rev.fastq"), emit: reads

    script:
    """
    vsearch --orient ${reads} \\
        --db ${orienting_db} \\
        --fastqout oriented.fq \\
        --tabbedout orient.tsv \\
        --notrunclabels \\
        --threads ${task.cpus}

    touch ${sample_id}_fwd.fastq ${sample_id}_rev.fastq
    awk -F'\\t' 'NR==FNR { if (\$2=="-") rev[\$1]=1; next }
         FNR%4==1 { out = (substr(\$0,2) in rev) ? "${sample_id}_rev.fastq" : "${sample_id}_fwd.fastq" }
         { print > out }' orient.tsv oriented.fq

    echo "${sample_id} fwd=\$(( \$(wc -l < ${sample_id}_fwd.fastq) / 4 )) rev=\$(( \$(wc -l < ${sample_id}_rev.fastq) / 4 ))"
    """
}