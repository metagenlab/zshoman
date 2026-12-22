#!/usr/bin/env nextflow

include { ASSEMBLY_STATS                               } from './modules/local/assembly_stats/main'
include { MAG_DEPTH                                    } from './modules/local/mag/depth/main'
include { METABAT2                                     } from './modules/local/mag/metabat2/main'
include { CHECKM2                                      } from './modules/local/mag/checkm2/main'
include { BBMAP_ALIGN as BBMAP_FILTER_HOST             } from './modules/nf-core/bbmap/align/main'
include { BBMAP_ALIGN as BBMAP_FILTER_HOST_SINGLETONS  } from './modules/nf-core/bbmap/align/main'
include { BBMAP_BBDUK as BBDUK_FILTER_PHIX             } from './modules/nf-core/bbmap/bbduk/main'
include { BBMAP_BBDUK as BBDUK_QUALITY_FILTERING       } from './modules/nf-core/bbmap/bbduk/main'
include { BBMAP_BBDUK as BBDUK_TRIM_ADAPTERS           } from './modules/nf-core/bbmap/bbduk/main'
include { BBMAP_BBMERGE as BBMAP_MERGE_PAIRS           } from './modules/nf-core/bbmap/bbmerge/main'
include { BBMAP_INDEX as BBMAP_INDEX_HOST              } from './modules/nf-core/bbmap/index/main'
include { BWA_INDEX as BWA_INDEX_GC                    } from './modules/nf-core/bwa/index/main'
include { BWA_INDEX as BWA_INDEX_SAMPLES               } from './modules/nf-core/bwa/index/main'
include { BWA_MEM as BWA_MEM_GC                        } from './modules/nf-core/bwa/mem/main'
include { BWA_MEM as BWA_MEM_SAMPLES                   } from './modules/nf-core/bwa/mem/main'
include { FIND_CONCATENATE as CAT_AA                   } from './modules/nf-core/find/concatenate/main'
include { FIND_CONCATENATE as CAT_NT                   } from './modules/nf-core/find/concatenate/main'
include { CAT_FASTQ                                    } from './modules/nf-core/cat/fastq/main'
include { CAT_FASTQ as FORCE_SINGLE_FASTQ              } from './modules/nf-core/cat/fastq/main'
include { MMSEQS_EASYCLUSTER as MMSEQS_EASYLINCLUST    } from './modules/nf-core/mmseqs/easycluster/main'
include { CLASSIFY_4CAC                                } from './modules/local/4CAC/main'
include { EGGNOGMAPPER as EGGNOGMAPPER_GC              } from './modules/nf-core/eggnogmapper/main'
include { EGGNOGMAPPER as EGGNOGMAPPER_SAMPLES         } from './modules/nf-core/eggnogmapper/main'
include { FASTQC as FASTQC_PREPROC                     } from './modules/nf-core/fastqc/main'
include { FASTQC as FASTQC_PREPROC_SINGLETONS          } from './modules/nf-core/fastqc/main'
include { FASTQC as FASTQC_RAW                         } from './modules/nf-core/fastqc/main'
include { FILTER_SCAFFOLDS                             } from './modules/local/filter_scaffolds/main'
include { FILTERSAM as FILTERSAM_GC                    } from './modules/local/filtersam/main'
include { FILTERSAM as FILTERSAM_SAMPLES               } from './modules/local/filtersam/main'
include { GET_HEADERS                                  } from './modules/local/seq_headers/main'
include { METAEUK_EASYPREDICT                          } from './modules/nf-core/metaeuk/easypredict/main'
include { MOTUS_PROFILE                                } from './modules/local/motus/main'
include { NORMALIZE_COUNTS as NORMALIZE_COUNTS_GC      } from './modules/local/normalize_counts/main'
include { NORMALIZE_COUNTS as NORMALIZE_COUNTS_SAMPLES } from './modules/local/normalize_counts/main'
include { PHANTA_PROFILE                               } from './modules/local/phanta/main'
include { PIGZ_COMPRESS as PIGZ_COMPRESS_1             } from './modules/nf-core/pigz/compress/main'
include { PIGZ_COMPRESS as PIGZ_COMPRESS_2             } from './modules/nf-core/pigz/compress/main'
include { PRODIGAL                                     } from './modules/nf-core/prodigal/main'
include { SEQTK_SUBSEQ                                 } from './modules/nf-core/seqtk/subseq/main'
include { SPADES                                       } from './modules/nf-core/spades/main'
include { CATPACK_CONTIGS                              } from './modules/local/catpack/contigs/main' 
include { validateParameters ; paramsSummaryLog ; samplesheetToList } from 'plugin/nf-schema'


workflow {
    // Validate input parameters
    validateParameters()

    // Print summary of supplied parameters
    log.info(paramsSummaryLog(workflow))

    outdir_abs = file(params.outdir).toAbsolutePath().toString()
    outdir_ppr_abs = file(params.outdir_preprocessed_reads).toUriString()

    // Create a new channel of metadata from the sample sheet passed to the pipeline through the --input parameter
    samples_list = samplesheetToList(params.input, "assets/schema_input.json")

    // Collect all forward and reverse reads per sample 
    samples = channel.fromList(samples_list)
        .map { it ->
            [it[0].id.toString(), it[1], it[2]]
        }
        .groupTuple()
        .map { id, r1, r2 ->
            // Check if single-end or paired-end
            def is_single = !r2 || r2.flatten().isEmpty()

            // check if R1 and R2 has more than 1 file. 
            def is_multi = r1.size() > 1

            def meta = [id: id, single_end: is_single, multi_lane: is_multi]

            // Return tuple of metadata and list of reads
            return [meta, [r1, r2]]
        }

    samples = samples.branch { it -> 
        already_preprocessed: params.resume_from_output && it[0].single_end 
            ? file("${outdir_ppr_abs}/${it[0].id}/preprocessed_reads/${it[0].id}_host_filtered.fastq.gz").exists()
            : file("${outdir_ppr_abs}/${it[0].id}/preprocessed_reads/${it[0].id}_unmerged_1.fastq.gz").exists()
              && file("${outdir_ppr_abs}/${it[0].id}/preprocessed_reads/${it[0].id}_unmerged_2.fastq.gz").exists()
              && file("${outdir_ppr_abs}/${it[0].id}/preprocessed_reads/${it[0].id}_merged.fastq.gz").exists()
              && file("${outdir_ppr_abs}/${it[0].id}/preprocessed_reads/${it[0].id}_host_filtered_singletons.fastq.gz").exists()
        to_preprocess: true
    }
    
    ///////////////////
    // PRE-PROCESSING //
    ///////////////////

    // Split reads into multi and single lane channels
    // For multi lane samples, ensure to have a list with r1 followed by r2
    // For single lane samples, flatten reads list
    to_preprocess = samples.to_preprocess.branch { meta, reads ->
        multi: meta.multi_lane == true
        return [meta, [reads[0], reads[1]].transpose().flatten()]
        single: meta.multi_lane == false
        return [meta, reads.flatten()]
    }

    // Concat multi lane samples (if any)
    concatenated = CAT_FASTQ(to_preprocess.multi, false).reads.mix(to_preprocess.single)

    // Run QC on the raw concatenated reads
    FASTQC_RAW(concatenated)

    // We will skip preprocessing for samples which already have the preprocessed
    // folder in the ouput

    trimmed_reads = BBDUK_TRIM_ADAPTERS(concatenated, params.adapters, false).reads
    phix_filtered_reads = BBDUK_FILTER_PHIX(trimmed_reads, params.phix, false).reads
    qf_reads = BBDUK_QUALITY_FILTERING(phix_filtered_reads, [], true).reads
    qf_singletons = BBDUK_QUALITY_FILTERING.out.singletons.map { it -> [it[0] + [single_end: true], it[1]] }

    host_index = BBMAP_INDEX_HOST(params.masked_human)

    hf_reads = BBMAP_FILTER_HOST(qf_reads, host_index.index).reads
    hf_singletons = BBMAP_FILTER_HOST_SINGLETONS(qf_singletons, host_index.index).reads

    if (!params.skip_qc_preprocessed) {
        // QC on preprocessed reads
        FASTQC_PREPROC(hf_reads)
        FASTQC_PREPROC_SINGLETONS(hf_singletons)
    }

    // We only merge for paired-end reads
    hf_reads_split = hf_reads.branch { it ->
        single: it[0].single_end
        paired: !it[0].single_end
    }
    paired_end_reads_merged = BBMAP_MERGE_PAIRS(hf_reads_split.paired, false)

    // prepare a single channel preprocessed_samples with elements of the form
    // (meta, [*_unmerged_1.fastq.gz, *_unmerged_2.fastq.gz, *_merged.fastq.gz, "*.fastq.gz"])
    // for paired-end and (meta, *.fastq.gz) for single-end samples
    paired_end_reads = hf_singletons.map { it -> [it[0] + [single_end: false], it[1]] }
    paired_end_reads = paired_end_reads.join(paired_end_reads_merged.merged.join(paired_end_reads_merged.unmerged))
    paired_end_reads = paired_end_reads.map { it -> [it[0], it[3] + [it[2]] + [it[1]]] }
    preprocessed_samples = hf_reads_split.single.mix(paired_end_reads)

    // Add the samples that had already been preprocessed
    preprocessed_samples = preprocessed_samples.mix(
        samples.already_preprocessed.map { it ->
            it[0].single_end
                ? [it[0], [file("${outdir_ppr_abs}/${it[0].id}/preprocessed_reads/${it[0].id}_host_filtered.fastq.gz")]]
                : [it[0], [file("${outdir_ppr_abs}/${it[0].id}/preprocessed_reads/${it[0].id}_unmerged_1.fastq.gz"), file("${outdir_ppr_abs}/${it[0].id}/preprocessed_reads/${it[0].id}_unmerged_2.fastq.gz"), file("${outdir_ppr_abs}/${it[0].id}/preprocessed_reads/${it[0].id}_merged.fastq.gz"), file("${outdir_ppr_abs}/${it[0].id}/preprocessed_reads/${it[0].id}_host_filtered_singletons.fastq.gz")]]
        }
    )

    hf_reads = hf_reads.mix(
        samples.already_preprocessed.map { it ->
            it[0].single_end
                ? [it[0], [file("${outdir_ppr_abs}/${it[0].id}/preprocessed_reads/${it[0].id}_host_filtered.fastq.gz")]]
                : [it[0], [file("${outdir_ppr_abs}/${it[0].id}/preprocessed_reads/${it[0].id}_host_filtered_1.fastq.gz"), file("${outdir_ppr_abs}/${it[0].id}/preprocessed_reads/${it[0].id}_host_filtered_2.fastq.gz")]]
        }
    )



    if ((!params.skip_gene_catalog) || (!params.skip_per_sample)) {
        // Make sure we have a single fastq file for all reads per sample
        reads = FORCE_SINGLE_FASTQ(preprocessed_samples, true).reads
    }

    /////////////////////////
    // Taxonomic Profiling //
    /////////////////////////

    if (!params.skip_motus) {
        // Skip samples for which motus has already been run and readd afterwards
        samples_motus = preprocessed_samples.branch { it ->
            done: params.resume_from_output && file("${outdir_abs}/${it[0].id}/motus").isDirectory()
            to_do: true
        }

        motus_profiles = MOTUS_PROFILE(samples_motus.to_do, params.motus_db).motus_base_norm

        motus_profiles = motus_profiles.mix(
            samples_motus.done.map { it ->
                [it[0], file("${outdir_abs}/${it[0].id}/motus/${it[0].id}.motus_base_norm")]
            }
        )
    }

    if (!params.skip_phanta) {
        // we cannot use the singletons nor the merged reads here so he use hf_reads instead.
        PHANTA_PROFILE(
            hf_reads.filter { it -> (!params.resume_from_output) || (!file("${outdir_abs}/${it[0].id}/phanta").exists()) },
            params.phanta_db,
        )
    }

    if (!params.skip_assembly) {
        ///////////////////////////////
        // Assembly and gene calling //
        ///////////////////////////////

        // Skip samples for which spades has already been run and readd afterwards
        samples_spades = preprocessed_samples.branch { it ->
            done: params.resume_from_output && file("${outdir_abs}/${it[0].id}/assembly").isDirectory()
            to_do: true
        }

        SPADES(samples_spades.to_do.map { it -> [it[0], it[1], [], []] }, [], [])

        scaffolds = SPADES.out.scaffolds.mix(
            samples_spades.done.map { it ->
                [it[0], file("${outdir_abs}/${it[0].id}/assembly/${it[0].id}.scaffolds.fa.gz")]
            }
        )
        graphs = SPADES.out.gfa.mix(
            samples_spades.done.map { it ->
                [it[0], file("${outdir_abs}/${it[0].id}/assembly/${it[0].id}.assembly.gfa.gz")]
            }
        )
        paths = SPADES.out.assembly_paths.mix(
            samples_spades.done.map { it ->
                [it[0], file("${outdir_abs}/${it[0].id}/assembly/${it[0].id}.scaffolds.paths.gz")]
            }
        )

        assembly_graph_and_paths = scaffolds.join(graphs).join(paths)

        // skip gene calling for samples for which it was already done
        assembly_graph_and_paths = assembly_graph_and_paths.branch { it ->
            done: params.resume_from_output && file("${outdir_abs}/${it[0].id}/genes").isDirectory()
            to_do: true
        }

        CLASSIFY_4CAC(assembly_graph_and_paths.to_do).classification

        // We need to redo filtering for the samples for which we need to classify the contigs
        contig_classification = CLASSIFY_4CAC.out.classification.mix(
            assembly_graph_and_paths.done.map { it ->
                [it[0], file("${outdir_abs}/${it[0].id}/4cac/4CAC_classification.fasta")]
            }
        )
        
        samples_filtering = scaffolds.join(contig_classification).branch { it ->
            done: params.resume_from_output && file("${outdir_abs}/${it[0].id}/genes").isDirectory() && file("${outdir_abs}/${it[0].id}/contig_taxonomy").isDirectory()
            to_do: true
        }
        filtered_assembly = FILTER_SCAFFOLDS(samples_filtering.to_do).all_scaffolds
        ASSEMBLY_STATS(filtered_assembly)

        /////////////////////////////////////
        // MAG reconstruction              //
        /////////////////////////////////////

        if (params.run_mag) {

            // Join preprocessed reads with prokaryotic scaffolds
            reads_and_contigs = preprocessed_samples.join(FILTER_SCAFFOLDS.out.prok_scaffolds)

            // Build BWA index for each prokaryotic assembly
            bwa_index = BWA_INDEX_SAMPLES(FILTER_SCAFFOLDS.out.prok_scaffolds)

            // Keep reads, fasta and index for BWA_MEM input
            bwa_input = reads_and_contigs.join(bwa_index.index)

            // Map reads back to contigs to estimate coverage
            mapped_bam = BWA_MEM_SAMPLES(bwa_input, true).bam

            // Calculate contig coverage depth required for binning
            depth = MAG_DEPTH(mapped_bam).depth

            // Perform binning using MetaBAT2
            bins = METABAT2(
                FILTER_SCAFFOLDS.out.prok_scaffolds.join(depth)
            ).bins

            // Assess MAG quality
            CHECKM2(bins).checkm2
        }

        prokaryotic_genes = PRODIGAL(FILTER_SCAFFOLDS.out.prok_scaffolds.filter {it -> !file("${outdir_abs}/${it[0].id}/genes").isDirectory()}, "gff")
        // We only predict eukaryotic genes if there are any (i.e. file is not empty)
        // this channel will therefore not contain all the samples, but it's fine
        // as we mix it back with the prokaryotic_genes channel afterwards.
        eukaryotic_genes = METAEUK_EASYPREDICT(
            FILTER_SCAFFOLDS.out.euk_scaffolds.filter { it -> it[1].size() > 0 && !file("${outdir_abs}/${it[0].id}/genes").isDirectory()},
            params.metaeuk_db,
        )

        // we need to compress the output from MetaEuk so that both eukaryotic
        // and prokaryotic genes are compressed
        eukaryotic_genes_aa = PIGZ_COMPRESS_1(eukaryotic_genes.faa).archive
        eukaryotic_genes_nt = PIGZ_COMPRESS_2(eukaryotic_genes.codon).archive

        // Re-add samples that had already been processed
        prokaryotic_genes_aa = prokaryotic_genes.amino_acid_fasta.mix(
            assembly_graph_and_paths.done.filter { it ->
                file("${outdir_abs}/${it[0].id}/genes/${it[0].id}.faa.gz").exists()
            }.map { it ->
                [it[0], file("${outdir_abs}/${it[0].id}/genes/${it[0].id}.faa.gz")]
            }
        )
        prokaryotic_genes_nt = prokaryotic_genes.nucleotide_fasta.mix(
            assembly_graph_and_paths.done.filter { it ->
                file("${outdir_abs}/${it[0].id}/genes/${it[0].id}.fna.gz").exists()
            }.map { it ->
                [it[0], file("${outdir_abs}/${it[0].id}/genes/${it[0].id}.fna.gz")]
            }
        )
        eukaryotic_genes_aa = eukaryotic_genes_aa.mix(
            assembly_graph_and_paths.done.filter { it ->
                file("${outdir_abs}/${it[0].id}/genes/${it[0].id}.fas.gz").exists()
            }.map { it ->
                [it[0], file("${outdir_abs}/${it[0].id}/genes/${it[0].id}.fas.gz")]
            }
        )
        eukaryotic_genes_nt = eukaryotic_genes_nt.mix(
            assembly_graph_and_paths.done.filter { it ->
                file("${outdir_abs}/${it[0].id}/genes/${it[0].id}.codon.fas.gz").exists()
            }.map { it ->
                [it[0], file("${outdir_abs}/${it[0].id}/genes/${it[0].id}.codon.fas.gz")]
            }
        )

        // We first gather the prokaryotic and eukaryotic proteins together
        CATPACK_CONTIGS(filtered_assembly.join(prokaryotic_genes_aa.join(eukaryotic_genes_aa, remainder: true)), params.cat_dbdir)

        if (!params.skip_gene_catalog) {
            //////////////////
            // Gene catalog //
            //////////////////

            // gather all amino acids and nucleotides from prokaryotic and eukaryotic genes
            all_amino_acids = prokaryotic_genes_aa
                .mix(eukaryotic_genes_aa)
                .collectFile { row -> ["genes.faa.gz", row[1]] }
                .map { it -> [[id: 'all'], it] }
            all_nucleotides = prokaryotic_genes_nt
                .mix(eukaryotic_genes_nt)
                .collectFile { row -> ["genes.fna.gz", row[1]] }
                .map { it -> [[id: 'all'], it] }

            if (params.resume_from_output && file("${outdir_abs}/gene_catalog${params.gc_postfix}/all_rep_seq.fasta").exists() && file("${outdir_abs}/gene_catalog${params.gc_postfix}/genes_all.fa.gz").exists()) {
                gene_catalog_nt = channel.value([[id: 'all'], file("${outdir_abs}/gene_catalog${params.gc_postfix}/all_rep_seq.fasta")])
                gene_catalog_aa = channel.value([[id: 'all'], file("${outdir_abs}/gene_catalog${params.gc_postfix}/genes_all.fa.gz")])
            } else {
                gene_catalog_nt = MMSEQS_EASYLINCLUST(all_nucleotides).representatives
                headers = GET_HEADERS(gene_catalog_nt).headers
                gene_catalog_aa = SEQTK_SUBSEQ(all_amino_acids, headers.map { it -> it[1] }.first()).sequences
            }

            catalog_index = BWA_INDEX_GC(gene_catalog_nt).index

            // Skip samples for which mapping has already been done
            to_map = reads.branch { it ->
                done: params.resume_from_output && file("${outdir_abs}/${it[0].id}/gene_counts_gc${params.gc_postfix}").isDirectory()
                to_do: true
            }
            bwa_mem_gc_ch = to_map.to_do
                .combine(gene_catalog_nt.map { it -> it[1] })
                .combine(catalog_index.map { it -> it[1] })
            aligned_reads = BWA_MEM_GC(bwa_mem_gc_ch, false).bam

            filtered_reads = FILTERSAM_GC(aligned_reads).reads
            NORMALIZE_COUNTS_GC(filtered_reads.join(motus_profiles))


            ///////////////////////////
            // Functional annotation //
            ///////////////////////////

            if (params.resume_from_output && !file("${outdir_abs}/gene_catalog${params.gc_postfix}/all.emapper.annotations").exists()) {
                EGGNOGMAPPER_GC(gene_catalog_aa, tuple(params.eggnog_mode, params.eggnog_dmnd), params.eggnog_dbdir)
            }
        }

        if (!params.skip_per_sample) {
            /////////////////////////////////////
            // Genes counts individual samples //
            /////////////////////////////////////

            // We first gather the prokaryotic genes and eukaryotic genes together
            nt_tuples = prokaryotic_genes_nt.mix(eukaryotic_genes_nt).groupTuple(size: 2, remainder: true)
            // Avoid redoing the mapping and count calculation if it was already done
            nt_tuples = nt_tuples.filter { it ->
                (!params.resume_from_output) || !file("${outdir_abs}/${it[0].id}/gene_counts").exists()
            }
            nucleotides = CAT_NT(nt_tuples).file_out

            catalog_index = BWA_INDEX_SAMPLES(nucleotides).index
            reads_index = reads.join(catalog_index)
            aligned_reads = BWA_MEM_SAMPLES(reads_index, false).bam
            filtered_reads = FILTERSAM_SAMPLES(aligned_reads).reads
            NORMALIZE_COUNTS_SAMPLES(filtered_reads.join(motus_profiles))


            ///////////////////////////////////
            // Functional individual samples //
            ///////////////////////////////////

            // We first gather the prokaryotic genes and eukaryotic genes together
            aa_tuples = prokaryotic_genes_aa.mix(eukaryotic_genes_aa).groupTuple(size: 2, remainder: true)
            // Avoid redoing the annotations if it was already done
            aa_tuples = aa_tuples.filter { it ->
                (!params.resume_from_output) || !file("${outdir_abs}/${it[0].id}/annotations").exists()
            }
            amino_acids = CAT_AA(aa_tuples).file_out
            EGGNOGMAPPER_SAMPLES(amino_acids, tuple(params.eggnog_mode, params.eggnog_dmnd), params.eggnog_dbdir)
        }
    }
    workflow.onComplete {
        println("Done!!!!!!!!!!!!")
    }
}
