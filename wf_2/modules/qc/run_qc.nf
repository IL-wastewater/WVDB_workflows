process QC {
    tag "${id}"
    publishDir { output_dir }, mode: 'link', pattern: "*_contigs_QC.fa"
    //conda "bioconda::seqkit"

    input:
    tuple val(id), path(assembly), path(megahit_log), val(output_dir)

    output:
    tuple val(id), path("${id}_contigs_QC.fa")

    script:
    """
    set -e
    set -o pipefail

    assembly_qc_filter.py --input ${id}.contigs.fa --output ${id}_contigs_QC.fa --read-length 150 --min-length 250 --min-cov 8.65 --sample ${id}
    """
}
