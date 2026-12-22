// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process CATPACK_CONTIGS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/cat_pack:7.0.0b0--pyh84cbfca_0':
        'biocontainers/cat_pack:7.0.0b0--pyh84cbfca_0' }"

    input:
    tuple val(meta), path(contigs), path(prokaryotic_prots), path(eukaryotic_prots)
    path(database)

    output:
    tuple val(meta), path("*.ORF2LCA.txt"), emit: orf2lca
    tuple val(meta), path("*.contig2classification.txt"), emit: contig2classification
    tuple val(meta), path("*.log"), emit: log
    tuple val(meta), path("*.diamond"), optional: true, emit: diamond
    tuple val("${task.process}"), val('catpack'), eval("CAT_pack --version | sed 's/CAT_pack pack v//g;s/ .*//g'"), topic: versions, emit: versions_catpack

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def eukaryotic_arg = eukaryotic_prots ?: ""
    """
    echo ${contigs}
    echo ${prokaryotic_prots}
    echo ${eukaryotic_prots}
    rename_proteins.py ${prefix} ${prokaryotic_prots} ${eukaryotic_arg}
    CAT_pack cat \\
        --threads ${task.cpus} \\
        -c ${contigs} \\
        -d ${database} \\
        --proteins_fasta ${prefix}_all.fasta.gz \\
        --output_prefix ${prefix} \\
        ${args}
    
    CAT_pack add_names \\
        -i ${prefix}.contig2classification.txt \\
        -o ${prefix}.contig2classification.txt \\
        -d ${database} \\
        --force \\
        --exclude_scores
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.ORF2LCA.txt
    touch ${prefix}.contig2classification.txt
    touch ${prefix}.log
    touch ${prefix}.diamond
    """
}
