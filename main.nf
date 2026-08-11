#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
 * Pipeline parameters
 */
params.keyword = "COI[Gene] AND Trichoptera[Organism]" // field-tagged: bare free-text terms (e.g. "COI genes") can match unrelated taxa and whole genomes
params.max_seqs = 50
params.outdir = "results"
params.source = "genbank"   // options: "genbank", "bold", "both"
params.bold_taxon = ""      // e.g., "Trichoptera"
params.bold_marker = ""     // e.g., "COI-5P"

/*
 * Include modules
 */
include { DOWNLOAD_GENBANK  } from './modules/local/download_genbank/main'
include { DOWNLOAD_BOLD     } from './modules/local/download_bold/main'
include { MERGE_SEQUENCES   } from './modules/local/merge_sequences/main'
include { MAFFT_ALIGN       } from './modules/local/mafft_align/main'
include { REMOVE_PRIMERS       } from './modules/local/remove_primers/main'
include { TRIMAL_TRIM       } from './modules/local/trimal_trim/main'
include { RAXML_TREE        } from './modules/local/raxml_tree/main'
include { IQTREE_TREE       } from './modules/local/iqtree_tree/main'

/*
 * Workflow definition
 */
workflow {
    // BOLD support is currently disabled: BOLD's v3 public API has been
    // decommissioned, and its replacement requires an api-key that isn't
    // available (see modules/local/download_bold/main.nf and the README).
    if (params.source in ["bold", "both"]) {
        error "ERROR: --source '${params.source}' is currently unsupported -- BOLD's v3 API has been decommissioned and
        its replacement requires an api-key we don't have. Use --source genbank instead. See README.md for details."
    }

    // Print pipeline info
    log.info """\
        P H Y L O G E N E T I C   P I P E L I N E
        =========================================
        source      : ${params.source}
        keyword     : ${params.keyword}
        bold_taxon  : ${params.bold_taxon ?: 'N/A'}
        bold_marker : ${params.bold_marker ?: 'N/A'}
        max_seqs    : ${params.max_seqs}
        outdir      : ${params.outdir}
        """
        .stripIndent()

    if (params.source == "genbank") {
        keyword_ch = channel.of(params.keyword)
        DOWNLOAD_GENBANK(keyword_ch)
        sequences_ch = DOWNLOAD_GENBANK.out

    } else if (params.source == "bold") {
        bold_taxon_ch  = channel.of(params.bold_taxon)
        bold_marker_ch = channel.of(params.bold_marker)
        DOWNLOAD_BOLD(bold_taxon_ch, bold_marker_ch)
        sequences_ch = DOWNLOAD_BOLD.out

    } else if (params.source == "both") {
        keyword_ch     = channel.of(params.keyword)
        bold_taxon_ch  = channel.of(params.bold_taxon)
        bold_marker_ch = channel.of(params.bold_marker)
        DOWNLOAD_GENBANK(keyword_ch)
        DOWNLOAD_BOLD(bold_taxon_ch, bold_marker_ch)
        MERGE_SEQUENCES(DOWNLOAD_GENBANK.out, DOWNLOAD_BOLD.out)
        sequences_ch = MERGE_SEQUENCES.out

    } else {
        error "ERROR: Invalid --source '${params.source}'. Must be 'genbank', 'bold', or 'both'."
    }

    // Execute the rest of the pipeline
    MAFFT_ALIGN(sequences_ch)
    // TRIMAL_TRIM(MAFFT_ALIGN.out)
    REMOVE_PRIMERS(MAFFT_ALIGN.out)

    // Build trees with RAxML and IQ-TREE in parallel
    RAXML_TREE(REMOVE_PRIMERS.out.fasta)
    IQTREE_TREE(REMOVE_PRIMERS.out.fasta)

    workflow.onComplete = {
        log.info """
            Pipeline completed!
            Results saved to: ${params.outdir}
            """
            .stripIndent()
    }
}
