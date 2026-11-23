// Nuclear markers for the phylogeny: the complete single-copy BUSCO genes
// (USCOs) that MARKERS already found. USCO_HARVEST reads one sample's protein
// sequences out of its BUSCO folder; USCO_AGGREGATE drops samples with too few
// genes and genes found in too few samples, and writes one protein FASTA per
// kept gene for PHYLOGENY (seqtype 'usco'). Logic in bin/usco_genes.py.

process USCO_HARVEST {
    tag "${meta.id}"
    container params.gene_container
    publishDir "${params.outdir}/usco/per_sample", mode: 'copy'

    cpus 1
    memory '2 GB'
    time '30m'
    errorStrategy 'ignore'

    input:
    tuple val(meta), path(busco_dir)

    output:
    path "${meta.id}.usco.faa", emit: seqs

    script:
    def label = meta.species ?: meta.id
    """
    usco_genes.py harvest \\
        --busco-dir ${busco_dir} \\
        --sample-id ${meta.id} \\
        --label '${label}' \\
        --out ${meta.id}.usco.faa
    """
}

process USCO_AGGREGATE {
    tag 'usco'
    container params.gene_container
    publishDir "${params.outdir}/usco", mode: 'copy'

    cpus 1
    memory '2 GB'
    time '30m'

    input:
    path seqs, stageAs: 'in/*'

    output:
    path 'usco/*.faa',             emit: aa,      optional: true
    path 'usco_occupancy.tsv',     emit: matrix
    path 'usco_occupancy_mqc.tsv', emit: summary

    script:
    """
    mkdir -p in
    usco_genes.py aggregate \\
        --in-dir in \\
        --outdir . \\
        --min-genes ${params.usco_min_genes} \\
        --min-occupancy ${params.usco_min_occupancy} \\
        --min-taxa ${params.phylo_min_taxa_per_gene}
    """
}

workflow USCO_GENES {
    take:
    busco_dir_ch    // channel: tuple(meta, BUSCO output folder)

    main:
    USCO_HARVEST(busco_dir_ch)
    // Sorted so the input hash, and with it -resume, does not depend on task order.
    USCO_AGGREGATE(USCO_HARVEST.out.seqs.collect(sort: { f -> f.name }).ifEmpty([]))

    emit:
    aa      = USCO_AGGREGATE.out.aa
    matrix  = USCO_AGGREGATE.out.matrix
    summary = USCO_AGGREGATE.out.summary
}
