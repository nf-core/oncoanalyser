//
// RustQC collects post-alignment RNA QC metrics (incl. rRNA content via split_bam) in a single pass
//

include { RUSTQC } from '../../../modules/nf-core/rustqc/main'

workflow RUSTQC_METRICS {
    take:
    // Sample data
    ch_inputs        // channel: [mandatory] [ meta ]
    ch_tumor_rna_aln // channel: [mandatory] [ meta, aln, idx ]

    // Reference data
    genome_gtf       // channel: [optional]  /path/to/genome_gtf
    genome_rrna_bed  // channel: [optional]  /path/to/genome_rrna_bed

    main:
    // Select input sources then sort
    // channel: runnable: [ meta, tumor_aln, tumor_idx ]
    // channel: skip: [ meta ]
    ch_inputs_sorted = ch_tumor_rna_aln
        .map { meta, tumor_aln, tumor_idx ->
            return [
                meta,
                Utils.selectCurrentOrExisting(tumor_aln, meta, Constants.INPUT.ALN_RNA_TUMOR),
                Utils.selectCurrentOrExisting(tumor_idx, meta, Constants.INPUT.IDX_RNA_TUMOR),
            ]
        }
        .branch { meta, tumor_aln, tumor_idx ->
            runnable: tumor_aln
            skip: true
                return meta
        }

    // Create process input channel
    // channel: [ meta_rustqc, tumor_aln, tumor_idx ]
    ch_rustqc_inputs = ch_inputs_sorted.runnable
        .map { meta, tumor_aln, tumor_idx ->

            def meta_rustqc = [
                key: meta.group_id,
                id: Utils.getTumorRnaSampleName(meta),
                sample_id: Utils.getTumorRnaSampleName(meta),
                single_end: false,
            ]

            return [meta_rustqc, tumor_aln, tumor_idx]
        }

    // Run process
    RUSTQC(
        ch_rustqc_inputs,
        genome_gtf.map { gtf -> [[id: 'genome_gtf'], gtf] },
        genome_rrna_bed.map { bed -> [[id: 'rrna_bed'], bed] },
    )

    // Set outputs, restoring original meta
    // channel: [ meta, rustqc_dir ]
    ch_outputs = channel.empty()
        .mix(
            WorkflowOncoanalyser.restoreMeta(channel.topic('rustqc_dir'), ch_inputs),
            ch_inputs_sorted.skip.map { meta -> [meta, []] },
        )

    emit:
    rustqc_dir = ch_outputs // channel: [ meta, rustqc_dir ]
}
