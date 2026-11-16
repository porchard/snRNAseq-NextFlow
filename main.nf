#!/usr/bin/env nextflow

nextflow.enable.dsl=2

def get_star_index (genome) {
	return(params.star_index[genome])
}

def get_gtf (genome) {
	return(params.gtf[genome])
}

def get_chrom_sizes (genome) {
	return(params.chrom_sizes[genome])
}
	
def get_genome (library) {
	return(params.libraries[library].genome)
}

def library_to_readgroups (library) {
	return(params.libraries[library].readgroups.keySet())
}

def library_and_readgroup_to_fastqs (library, readgroup) {
	return(params.libraries[library].readgroups[readgroup])
}


process starsolo {

    publishDir "${params.results}/starsolo/${library}-${genome}"
    memory { 70.GB + (30.GB * task.attempt) }
    cpus 10
    tag "${library}-${genome}"
    container 'docker://porchard/star:2.7.10a'
    maxRetries 3
    time '48h'

    input:
    tuple val(library), val(genome), path(barcode_fastq), path(insert_fastq)

    output:
    tuple val(library), path("${library}-${genome}.Aligned.sortedByCoord.out.bam"), path("${library}-${genome}.Log.final.out"), path("${library}-${genome}.Log.out"), path("${library}-${genome}.Log.progress.out"), path("${library}-${genome}.SJ.out.tab"), path("${library}-${genome}.Solo.out")
    tuple val(library), val(genome), path("${library}-${genome}.Aligned.sortedByCoord.out.bam"), path("${library}-${genome}.Solo.out"), emit: for_qc
    tuple val(library), val(genome), path("${library}-${genome}.Solo.out"), emit: solo_out
    tuple val(library), val(genome), path("${library}-${genome}.Aligned.sortedByCoord.out.bam"), emit: for_prune
    path("${library}-${genome}.Log.final.out"), emit: for_multiqc

    script:
    soloUMIlen = ['V2', 'GEX5'].contains(params.chemistry) ? 10 : 12
    clip5pNbases = params.chemistry == 'GEX5' ? '39 0' : '0'
    soloBarcodeMate = params.chemistry == 'GEX5' ? 1 : 0
    fastq_1 = params.chemistry == 'GEX5' ? barcode_fastq : insert_fastq
    fastq_2 = params.chemistry == 'GEX5' ? insert_fastq : barcode_fastq

    """
    STAR --soloBarcodeReadLength 0 --runThreadN 10 --outFileNamePrefix ${library}-${genome}. --genomeLoad NoSharedMemory --runRNGseed 789727 --readFilesCommand gunzip -c --outSAMattributes NH HI nM AS CR CY CB UR UY UB sM GX GN --genomeDir ${get_star_index(genome)} --outSAMtype BAM SortedByCoordinate --limitBAMsortRAM ${30000000000 + (10000000000 * task.attempt)} --outBAMsortingBinsN 200 --outSAMunmapped Within KeepPairs --sjdbGTFfile ${get_gtf(genome)} --soloType CB_UMI_Simple --soloUMIlen $soloUMIlen --soloFeatures GeneFull_ExonOverIntron GeneFull GeneFull_Ex50pAS Gene SJ --soloMultiMappers Uniform PropUnique EM Rescue --soloUMIfiltering MultiGeneUMI --soloCBmatchWLtype 1MM_multi_pseudocounts --soloCellFilter None --soloCBwhitelist ${params['barcode-whitelist']} --clip5pNbases ${clip5pNbases} --soloBarcodeMate ${soloBarcodeMate} --readFilesIn ${fastq_1.join(',')} ${fastq_2.join(',')}
    find ${library}-${genome}.Solo.out -type d -exec chmod 755 {} +
    find ${library}-${genome}.Solo.out -type f -exec chmod 644 {} +
    """

}


process star_multiqc {

    publishDir "${params.results}/multiqc/star"
    container 'docker://multiqc/multiqc:v1.35'
    memory '4 GB'
    cpus 1
    time '2h'

    input:
    path(x)

    output:
    path('multiqc_data')
    path('multiqc_report.html')

    """
    multiqc .
    """

}


process prune {

    publishDir "${params.results}/prune"
    tag "${library}-${genome}"
    container 'docker://porchard/samtools:1.25'
    memory '2 GB'
    cpus 1
    time '5h'

    input:
    tuple val(library), val(genome), path(bam)

    output:
    tuple path("${library}-${genome}.before-dedup.bam"), path("${library}-${genome}.before-dedup.bam.bai")

    script:
    flags = params.chemistry == 'GEX5' ? '-f 3 -F 256 -F 2048' : '-F 4 -F 256 -F 2048'

    """
    samtools view -h -b -q 255 ${flags} $bam > ${library}-${genome}.before-dedup.bam && samtools index ${library}-${genome}.before-dedup.bam
    """

}


process fastqc {

    publishDir "${params.results}/fastqc"
    tag "${library} ${readgroup}"
    container 'docker://porchard/fastqc:0.13.0'
    memory '4 GB'
    cpus 1
    time '5h'

    input:
    tuple val(library), val(readgroup), path(fastq)

    output:
    tuple path(outfile_1), path(outfile_2)

    script:
    outfile_1 = fastq.getName().replaceAll('.fastq.gz', '_fastqc.html')
    outfile_2 = fastq.getName().replaceAll('.fastq.gz', '_fastqc.zip')

    """
    fastqc $fastq
    """

}


process fastq_multiqc {

    publishDir "${params.results}/multiqc/fastq"
    container 'docker://multiqc/multiqc:v1.35'
    memory '4 GB'
    cpus 1
    time '5h'

    input:
    path(x)

    output:
    path('multiqc_data')
    path('multiqc_report.html')

    """
    multiqc .
    """

}


process qc {

    memory '25 GB'
    publishDir "${params.results}/qc"
    tag "${library}-${genome}"
    container 'docker://porchard/topmed_scrna_calculate_qc_metrics:20260615'
    cpus 1
    time '5h'

    input:
    tuple val(library), val(genome), path("star.bam"), path(solo_out)

    output:
    tuple val(library), val(genome), path("${library}-${genome}.qc.txt")


    """
    qc-from-starsolo.py star.bam ${solo_out}/GeneFull_ExonOverIntron/raw/matrix.mtx ${solo_out}/Gene/raw/matrix.mtx > ${library}-${genome}.qc.txt
    """

}


process plot_qc {

    memory '15 GB'
    publishDir "${params.results}/qc"
    tag "${library}-${genome}"
    container 'docker://porchard/pl_snrnaseq_pipeline:20261111'
    cpus 1
    time '5h'

    input:
    tuple val(library), val(genome), path(metrics)

    output:
    tuple val(library), val(genome), path("${library}-${genome}.metrics.png"), path("${library}-${genome}.suggested-thresholds.tsv")


    """
    plot-qc-metrics.py --prefix ${library}-${genome}. $metrics
    """

}


process quantify_whitelist_matching {

    tag "${library}-${genome}"
    container 'docker://porchard/pl_snrnaseq_pipeline:20261111'
    memory '3 GB'
    time '5h'

    input:
    tuple val(library), val(genome), path(bam), path(whitelist)

    output:
    path("${library}___${genome}.whitelist-matching.tsv")

    """
    quantify-whitelist-matching.py $bam $whitelist > ${library}___${genome}.whitelist-matching.tsv
    """

}


process plot_whitelist_matching {

    publishDir "${params.results}/barcode-whitelist-matching"
    container 'docker://porchard/pl_snrnaseq_pipeline:20261111'
    memory '5 GB'
    time '1h'

    input:
    path(x)

    output:
    path("whitelist-matching.png")

    """
    plot-whitelist-matching.py --tsv ${x.join(' ')} --out whitelist-matching.png
    """

}


process interactive_barcode_rank_plot {

    memory '15 GB'
    publishDir "${params.results}/interactive-barcode-rank-plots"
    tag "${library}-${genome}"
    container "docker://porchard/plotly:20230705"
    cpus 1
    time '3h'

    input:
    tuple val(library), val(genome), path(solo_out)

    output:
    path("${library}-${genome}.barcode-rank-plot.html")


    """
    interactive-barcode-rank-plot.py ${solo_out}/GeneFull_ExonOverIntron/raw/matrix.mtx ${library}-${genome}.barcode-rank-plot.html
    """

}


process cellbender {

    cpus 1
    memory '40 GB'
    publishDir "${params.results}/cellbender/learning-rate-${learning_rate}"
    container 'docker://porchard/cellbender:0.4.0'
    time '72h'
    errorStrategy 'ignore'

    input:
    tuple val(library), val(genome), path(solo_out)
    each learning_rate

    output:
    path("${library}*")
    path("${library}*.h5"), emit: h5_files
    tuple val(library), val(genome), path("${library}-${genome}.cellbender_FPR_0.05_metrics.csv"), val(learning_rate), emit: metrics

    """
    cp ${solo_out}/GeneFull_ExonOverIntron/raw/matrix.mtx matrix.mtx
    cp ${solo_out}/GeneFull_ExonOverIntron/raw/features.tsv genes.tsv
    cp ${solo_out}/GeneFull_ExonOverIntron/raw/barcodes.tsv barcodes.tsv

    cellbender remove-background --cuda --epochs 150 --fpr 0.01 0.05 0.1 --learning-rate ${learning_rate} --input . --output ./${library}-${genome}.cellbender.h5
    cp .command.log ${library}-${genome}.log
    """

}


process emptyDrops {

    publishDir "${params.results}/emptyDrops/cellbender-learning-rate-${learning_rate}"
    container 'docker://porchard/dropletutils:20241202'
    time '1h'
    errorStrategy 'ignore'
    memory '5 GB'

    input:
    tuple val(library), val(genome), path(solo_out), path(cellbender_metrics), val(learning_rate)

    output:
    path("${library}-${genome}.knee.txt")
    path("${library}-${genome}.pass.txt")

    """
    emptyDrops_wCellBender.R --donor ${library} --barcodeList ${solo_out}/GeneFull_ExonOverIntron/raw --cbMetrics ${cellbender_metrics} --lowerForKnee 100 --outKnee ${library}-${genome}.knee.txt --outPass ${library}-${genome}.pass.txt
    """

}


process make_bedgraphs {

    memory '20 GB'
    time '24h'
    container 'docker://porchard/pl_snrnaseq_pipeline:20261111'
    tag "${library} ${genome}"

    input:
    tuple val(library), val(genome), path(bam)

    output:
    tuple val(library), val(genome), path("${library}-${genome}.fwd.bdg"), emit: fwd_bdg
    tuple val(library), val(genome), path("${library}-${genome}.rev.bdg"), emit: rev_bdg

    """
    make-scaled-and-stranded-bedgraphs.py --rev-strand-negative --scale-per-reads 1000000 $bam ${library}-${genome}
    """

}


process make_bigwigs {

    publishDir "${params.results}/bigwig"
    memory '20 GB'
    time '24h'
    container 'docker://porchard/kentutils:20261111'
    tag "${library} ${genome}"

    input:
    tuple val(library), val(genome), path(bedgraph)

    output:
    path("${prefix}.bw")

    script:
    prefix = bedgraph.getName().replaceAll('.bdg', '')

    """
    LC_COLLATE=C sort -k1,1 -k2n,2 $bedgraph | grep -w -P -e 'chr[\\dMXY]+' > sorted.bedgraph
    bedClip sorted.bedgraph ${get_chrom_sizes(genome)} clipped.bedgraph
    bedGraphToBigWig clipped.bedgraph ${get_chrom_sizes(genome)} ${prefix}.bw
    rm sorted.bedgraph clipped.bedgraph
    """

}


workflow {

    libraries = params.libraries.keySet()
    whitelist = Channel.fromPath(params['barcode-whitelist'])

    fastq_in = []
    fastqc_in = []

    for (library in libraries) {
        for (readgroup in library_to_readgroups(library)) {
            fastqs = library_and_readgroup_to_fastqs(library, readgroup)
            insert_read = fastqs['2']
            barcode_read = fastqs['1']
            fastqc_in << [library, readgroup, file(insert_read)]
            fastqc_in << [library, readgroup, file(barcode_read)]
            for (genome in get_genome(library)) {
                fastq_in << [library, genome, file(barcode_read), file(insert_read)]
            }
        }
    }

    fastqc(Channel.from(fastqc_in)).flatten().toSortedList() | fastq_multiqc
    star_in = Channel.from(fastq_in).groupTuple(by: [0,1])
    starsolo_out = starsolo(star_in)
    star_multiqc(starsolo_out.for_multiqc.toSortedList())
    prune(starsolo_out.for_prune)
    qc(starsolo_out.for_qc) | plot_qc
    quantify_whitelist_matching(starsolo_out.for_prune.combine(whitelist)).toSortedList() | plot_whitelist_matching
    interactive_barcode_rank_plot(starsolo_out.solo_out)
    cellbender_out = cellbender(starsolo_out.solo_out, ['0.0001', '0.00001'])

    starsolo_out.solo_out.combine(cellbender_out.metrics, by: [0,1]) | emptyDrops

    bedgraphs = make_bedgraphs(starsolo_out.for_prune)
    make_bigwigs(bedgraphs.fwd_bdg.mix(bedgraphs.rev_bdg))

}
