// rename the files downloaded from the NCBI to include the species name and accession. If needed filter duplicates if the download was done without the '--referece' flag
process RENAME_REF_FASTA {

    //publishDir "${params.outdir}", mode: 'copy'

    input:
    path report
    path fastas

    output:
    path "renamed/*.fna", emit: fasta

    script:
    """
    mkdir -p renamed

    python $baseDir/scripts/rename_ncbi_fasta.py \
    --report assembly_data_report.jsonl \
    --outdir renamed \
    --prefix REF
    """
}


process RENAME_ID_FASTA {

    //publishDir "${params.outdir}", mode: 'copy'

    input:
    path fastas

    output:
    path "renamed_to_id/*.fna", emit: fasta

    script:
    """
    mkdir -p renamed_to_id

    python $baseDir/scripts/rename_ncbi_fasta.py \
    --outdir renamed_to_id \
    --prefix ID
    """
}

