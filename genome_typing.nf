nextflow.enable.dsl=2

params.samples = 'samples.tsv'
params.species = 'stapha'
params.threads = 8
params.threads_per_sample = 4
params.tools = ['kraken', 'mlst', 'amrfinder', 'spatyper']
params.typing_table = 'results/typing_results.tsv'
params.filtered_table = 'results/typing_results_filtered.tsv'
params.prevalence_table = 'results/typing_results_filtered_prevalence.tsv'
params.container_dir = '/node10_R10/vasarhelyib/containers'

process fetch_samples {
    tag "$sample"

    input:
    path samples_file from params.samples

    output:
    tuple val(sample), path(assembly)

    script:
    """
    awk -F'\\t' 'NR>1 {print \$1}' $samples_file > sample_list.txt
    while read genome; do
        cp Assemblies/\$genome.fna.gz temp/\$genome.fna.gz
        gunzip -f temp/\$genome.fna.gz
        echo "\$genome"
    done < sample_list.txt
    """
}



process merge_typing_results {
    tag "Merge results"

    input:
    tuple val(sample), path(typing_results)

    output:
    path "merged_typing_results.tsv"

    script:
    """
    cat \$(ls *_typing_results.tsv) > merged_typing_results.tsv
    """
}


workflow {
    samples_ch = channel.fromPath(params.samples)
        .map { samples_file -> tuple(samples_file) }

    samples_ch
        | fetch_samples
        | run_typing_tools
}
