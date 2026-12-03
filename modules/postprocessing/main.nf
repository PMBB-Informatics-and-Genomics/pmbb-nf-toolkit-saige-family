process merge_and_filter_saige_gene_regions_output {
    label 'process_single'
    publishDir "${params.outdir}/${cohort_dir}/Sumstats/", mode: params.publish_dir_mode
    // needs dynamic memory {} allocation
    maxRetries 5 // Retry up to 3 times
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'terminate' } // Retry on OOM-related exit codes
    memory {
        def base_mem = params.host == 'AOU' ? 63.GB : 24.GB
        def attempt_mem = base_mem * task.attempt
        return attempt_mem
    }
    input:
        // variables
        tuple val(cohort_dir), val(pheno), val(chr_list), path(chr_inputs)
        path merge_regions_script
        path pheno_summary_table
    output:
        tuple val(cohort_dir), val(pheno), path("${cohort_dir}.${pheno}.exwas_regions.saige.gz")
        tuple val(cohort_dir), val(pheno), path("${cohort_dir}.${pheno}.exwas_regions.filtered.saige.csv")
        tuple val(cohort_dir), val(pheno), path("${cohort_dir}.${pheno}.exwas_cauchy_tests.saige.gz")
        tuple val(cohort_dir), val(pheno), path("${cohort_dir}.${pheno}.exwas_cauchy_tests.filtered.saige.csv")
    shell:
        """
        echo "${params.regions_col_names.collect().join('\n')}" > colnames.txt
        cat colnames.txt
        ${params.my_python} ${merge_regions_script} \
            -p ${pheno} \
            -c colnames.txt \
            --cohort ${cohort_dir} \
            --pvalue ${params.p_cutoff_summarize} \
            -s ${chr_inputs.join(' ')} \
            --counts ${pheno_summary_table} \
            --regions
        """
    stub:
        """
        touch ${cohort_dir}.${pheno}.exwas_regions.saige.gz
        touch ${cohort_dir}.${pheno}.exwas_regions.filtered.saige.csv
        touch ${cohort_dir}.${pheno}.exwas_cauchy_tests.saige.gz
        touch ${cohort_dir}.${pheno}.exwas_cauchy_tests.filtered.saige.csv
        """
}

process merge_and_filter_saige_gene_singles_phewas_output {
    label 'process_single'
    publishDir "${params.outdir}/${cohort_dir}/Sumstats/", mode: params.publish_dir_mode
    // needs dynamic memory {} allocation
    maxRetries 5 // Retry up to 5 times
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'terminate' } // Retry on OOM-related exit codes
    memory {
        def base_mem = params.host == 'AOU' ? 63.GB : 24.GB
        def attempt_mem = base_mem * task.attempt
        return attempt_mem
    }
    input:
        // variables
        tuple val(cohort_dir), val(chr), path(chr_inputs)
        path merge_singles_script
    output:
        tuple val(cohort_dir), val(chr), path("${cohort_dir}.chr${chr}.gene_phewas_singles.saige.gz")
        tuple val(cohort_dir), val(chr), path("${cohort_dir}.chr${chr}.gene_phewas_singles.filtered.saige.csv")
        tuple val(cohort_dir), val(chr), path("${cohort_dir}.chr${chr}.gene_phewas_ultrarare_tests.saige.gz")
        tuple val(cohort_dir), val(chr), path("${cohort_dir}.chr${chr}.gene_phewas_ultrarare_tests.filtered.saige.csv")
    shell:
        """
        echo "${params.singles_col_names.collect().join('\n')}" > colnames.txt
        cat colnames.txt
        ${params.my_python} ${merge_singles_script} \
          --chr ${chr} \
          --phewas \
          --rareVars \
          -c colnames.txt \
          --cohort ${cohort_dir} \
          --pvalue ${params.p_cutoff_summarize} \
          -s ${chr_inputs.join(' ')}
        """
    stub:
        """
        touch ${cohort_dir}.chr${chr}.gene_phewas_singles.saige.gz
        touch ${cohort_dir}.chr${chr}.gene_phewas_singles.filtered.saige.csv
        touch ${cohort_dir}.chr${chr}.gene_phewas_ultrarare_tests.saige.gz
        touch ${cohort_dir}.chr${chr}.gene_phewas_ultrarare_tests.filtered.saige.csv
        """
}

process merge_and_filter_saige_gene_regions_phewas_output {
    label 'process_single'
    publishDir "${params.outdir}/${cohort_dir}/Sumstats/", mode: params.publish_dir_mode
    // needs dynamic memory {} allocation
    maxRetries 5 // Retry up to 5 times
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'terminate' } // Retry on OOM-related exit codes
    memory {
        def base_mem = params.host == 'AOU' ? 63.GB : 24.GB
        def attempt_mem = base_mem * task.attempt
        return attempt_mem
    }
    input:
        // variables
        tuple val(cohort_dir), val(chr), path(pheno_inputs)
        path merge_regions_script
        path pheno_summary_table
    output:
        tuple val(cohort_dir), val(chr), path("${cohort_dir}.chr${chr}.gene_phewas_regions.saige.gz")
        tuple val(cohort_dir), val(chr), path("${cohort_dir}.chr${chr}.gene_phewas_regions.filtered.saige.csv")
        tuple val(cohort_dir), val(chr), path("${cohort_dir}.chr${chr}.gene_phewas_cauchy_tests.saige.gz")
        tuple val(cohort_dir), val(chr), path("${cohort_dir}.chr${chr}.gene_phewas_cauchy_tests.filtered.saige.csv")
    shell:
        """
        echo "${params.regions_col_names.collect().join('\n')}" > colnames.txt
        cat colnames.txt
        ${params.my_python} ${merge_regions_script} \
          --phewas \
          --regions \
          --chr ${chr} \
          -c colnames.txt \
          --cohort ${cohort_dir} \
          --pvalue ${params.p_cutoff_summarize} \
          --counts ${pheno_summary_table} \
          -s ${pheno_inputs.join(' ')}
        """
    stub:
        """
        touch ${cohort_dir}.chr${chr}.gene_phewas_regions.saige.gz
        touch ${cohort_dir}.chr${chr}.gene_phewas_regions.filtered.saige.csv
        touch ${cohort_dir}.chr${chr}.gene_phewas_cauchy_tests.saige.gz
        touch ${cohort_dir}.chr${chr}.gene_phewas_cauchy_tests.filtered.saige.csv
        """
}

process merge_and_filter_saige_gene_singles_output {
    label 'process_single'
    publishDir "${params.outdir}/${cohort_dir}/Sumstats/", mode: params.publish_dir_mode
    // needs dynamic memory {} allocation
    maxRetries 5 // Retry up to 5 times
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'terminate' } // Retry on OOM-related exit codes
    memory {
        def base_mem = params.host == 'AOU' ? 63.GB : 24.GB
        def attempt_mem = base_mem * task.attempt
        return attempt_mem
    }
    input:
        // variables
        tuple val(cohort_dir), val(pheno), val(chr_list), path(chr_inputs)
        path merge_singles_script
    output:
        tuple val(cohort_dir), val(pheno), path("${cohort_dir}.${pheno}.exwas_singles.saige.gz")
        tuple val(cohort_dir), val(pheno), path("${cohort_dir}.${pheno}.exwas_singles.filtered.saige.csv")
        tuple val(cohort_dir), val(pheno), path("${cohort_dir}.${pheno}.exwas_ultrarare_tests.saige.gz")
        tuple val(cohort_dir), val(pheno), path("${cohort_dir}.${pheno}.exwas_ultrarare_tests.filtered.saige.csv")
    shell:
        """
        echo "${params.singles_col_names.collect().join('\n')}" > colnames.txt
        cat colnames.txt
        ${params.my_python} ${merge_singles_script} \
          -p ${pheno} \
          -c colnames.txt \
          --cohort ${cohort_dir} \
          --pvalue ${params.p_cutoff_summarize} \
          -s ${chr_inputs.join(' ')} \
          --rareVars
        """
    stub:
        """
        touch ${cohort_dir}.${pheno}.exwas_singles.saige.gz
        touch ${cohort_dir}.${pheno}.exwas_singles.filtered.saige.csv
        touch ${cohort_dir}.${pheno}.exwas_ultrarare_tests.saige.gz
        touch ${cohort_dir}.${pheno}.exwas_ultrarare_tests.filtered.saige.csv
        """
}

process merge_and_filter_saige_gwas_output {
    label 'process_single'
    publishDir "${params.outdir}/${cohort_dir}/Sumstats/", mode: params.publish_dir_mode
    // needs dynamic memory {} allocation
    maxRetries 5 // Retry up to 5 times
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'terminate' } // Retry on OOM-related exit codes
    memory {
        def base_mem = params.host == 'AOU' ? 63.GB : 24.GB
        def attempt_mem = base_mem * task.attempt
        return attempt_mem
    }
    input:
        // variables
        tuple val(cohort_dir), val(pheno), val(chr_list), path(chr_inputs)
        path merge_regions_script

    output:
        tuple val(cohort_dir), val(pheno), path("${cohort_dir}.${pheno}.gwas.saige.gz")
        tuple val(cohort_dir), val(pheno), path("${cohort_dir}.${pheno}.gwas.filtered.saige.csv")

    shell:
        """
        echo "${params.gwas_col_names.collect().join('\n')}" > colnames.txt
        cat colnames.txt
        ${params.my_python} ${merge_regions_script} \
          -p ${pheno} \
          -c colnames.txt \
          --cohort ${cohort_dir} \
          --pvalue ${params.p_cutoff_summarize} \
          -s ${chr_inputs.join(' ')}

        """
    stub:
        """
        touch ${cohort_dir}.${pheno}.gwas.saige.gz
        touch ${cohort_dir}.${pheno}.gwas.filtered.saige.csv
        """
}

process gzipFiles {
    label 'process_single'
    publishDir "${params.outdir}/${cohort_dir}/Saige_Step2_Results/", mode: params.publish_dir_mode

    input:
    path(file_path)

    output:
    path "${file_path}.gz"
    script:
    """
    if [ -L "$file_path" ]; then
        actual_path=\$(readlink -f "$file_path")
        gzip "\$actual_path" > "${file_path}.gz"
        rm \$actual_path
    else
        gzip "$file_path" > "${file_path}.gz"
    fi

    """

    stub:
        """
        touch ${file_path}.gz
        """
}

process merge_and_filter_saige_variant_phewas_output {
    label 'process_single'
    publishDir "${params.outdir}/${cohort_dir}/Sumstats/", mode: params.publish_dir_mode
    // needs dynamic memory {} allocation
    maxRetries 5 // Retry up to 3 times
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'terminate' } // Retry on OOM-related exit codes
    memory {
        def base_mem = params.host == 'AOU' ? 63.GB : 24.GB
        def attempt_mem = base_mem * task.attempt
        return attempt_mem
    }
    input:
        // variables
        tuple val(cohort_dir), val(pheno), val(chr), path(chr_inputs)

        path merge_regions_script
    output:
        tuple val(cohort_dir), val(pheno), path("${cohort_dir}.chr${chr}.variant_phewas.saige.gz")
        tuple val(cohort_dir), val(pheno), path("${cohort_dir}.chr${chr}.variant_phewas.filtered.saige.csv")
    shell:
        """
        echo "${params.singles_col_names.collect().join('\n')}" > colnames.txt
        cat colnames.txt
        ${params.my_python} ${merge_regions_script} \
          -c colnames.txt \
          --chr ${chr} \
          --phewas \
          --cohort ${cohort_dir} \
          --pvalue ${params.p_cutoff_summarize} \
          -s ${chr_inputs.join(' ')}
        """
    stub:
        """
        touch ${cohort_dir}.chr${chr}.variant_phewas.saige.gz
        touch ${cohort_dir}.chr${chr}.variant_phewas.filtered.saige.csv
        """
}

process make_summary_regions_output {
    label 'process_single'
    publishDir "${params.outdir}/Summary/", mode: params.publish_dir_mode
    label 'safe_to_skip'
    input:
        path(filtered_regions)
        path(gene_file)
    output:
        path('saige_exwas_suggestive_regions.csv')
    script:
        """
        #! ${params.my_python}

        import pandas as pd
        dfs = []
        input_list = [x.strip() for x in "${filtered_regions}".replace('[', '').replace(']', '').split()]
        output = 'saige_exwas_suggestive_regions.csv'

        for f in input_list:
            dfs.append(pd.read_csv(f))

        region_col = '${params.regions_col_names.keySet().toList().contains('Region') ? params.regions_col_names['Region'] : 'Region' }'
        combined_df = pd.concat(dfs).sort_values(by=[region_col])

        # Add Gene Symbol to Output 
        gene_file = pd.read_table("${gene_file}", index_col='gene_id', sep='\\s+')
        combined_df["Gene_Symbol"] = gene_file.reindex(combined_df[region_col])['gene_symbol'].values
        combined_df.to_csv(output, index=False)
        """
    stub:
        '''
        touch saige_exwas_suggestive_regions.csv
        '''
}

process make_summary_singles_output {
    label 'process_single'
    publishDir "${params.outdir}/Summary/", mode: params.publish_dir_mode
    label 'safe_to_skip'
    input:
        //stageAs: '?/*'
        path(filtered_singles)
    output:
        path('saige_exwas_suggestive_singles.csv')
    script:
        """
        #! ${params.my_python}

        import pandas as pd
        dfs = []
        input_list = [x.strip() for x in "${filtered_singles}".replace("[", "").replace("]", "").split()]
        output = "saige_exwas_suggestive_singles.csv"

        for f in input_list:
            dfs.append(pd.read_csv(f))

        chr_col = '${params.singles_col_names.keySet().toList().contains('CHR') ? params.singles_col_names['CHR'] : 'CHR' }'
        pos_col = '${params.singles_col_names.keySet().toList().contains('POS') ? params.singles_col_names['POS'] : 'POS' }'
        pd.concat(dfs).sort_values(by=[chr_col, pos_col]).to_csv(output, index=False)
        """
    stub:
        '''
        touch saige_exwas_suggestive_singles.csv
        '''
}

process make_summary_suggestive_gwas {
    publishDir "${params.outdir}/Summary/", mode: params.publish_dir_mode
    label 'safe_to_skip'
    input:
        path(filtered_singles)
    output:
        path('saige_gwas_suggestive.csv')
    script:
        """
        #! ${params.my_python}

        import pandas as pd
        dfs = []
        input_list = [x.strip() for x in "${filtered_singles}".replace("[", "").replace("]", "").split()]
        output = "saige_gwas_suggestive.csv"

        for f in input_list:
            dfs.append(pd.read_csv(f))

        chr_col = '${params.gwas_col_names.keySet().toList().contains('CHR') ? params.gwas_col_names['CHR'] : 'CHR' }'
        pos_col = '${params.gwas_col_names.keySet().toList().contains('POS') ? params.gwas_col_names['POS'] : 'POS' }'
        pd.concat(dfs).sort_values(by=[chr_col, pos_col]).to_csv(output, index=False)
        """
    stub:
        '''
        touch saige_gwas_suggestive.csv
        '''
}



/*
process MERGE_CHUNKS {
    publishDir "${params.outdir}/merged_chunk_files/", mode: params.publish_dir_mode

    input:
        tuple val(cohort_dir), val(pheno), val(full_chromosome), path(file_paths)

    output:
        tuple val(cohort_dir), val(pheno), val(full_chromosome), path("${cohort_dir}.${pheno}.${full_chromosome}.txt.gz")

    script:
    """
    zcat ${file_paths[0]} > ${cohort_dir}.${pheno}.${full_chromosome}.txt
    for f in ${file_paths}; do
        if [ "\$f" != "${file_paths[0]}" ]; then
            zcat \$f | tail -n +2  >> ${cohort_dir}.${pheno}.${full_chromosome}.txt
        fi
    done
    gzip -9 ${cohort_dir}.${pheno}.${full_chromosome}.txt
    """
}
*/

process MERGE_CHUNKS {
    label 'process_single'
    label 'process_single'
    publishDir "${params.outdir}/merged_chunk_files/", mode: params.publish_dir_mode
    
    input:
    tuple val(cohort_dir), val(pheno), val(full_chromosome), path(file_paths)
    
    output:
    tuple val(cohort_dir), val(pheno), val(full_chromosome), path("${cohort_dir}.${pheno}.${full_chromosome}.txt.gz")
    
    script:
    // Convert file_paths to a string list for the shell script
    def file_list = file_paths.join(' ')
    
    """
    # Get the first file from the list
    FIRST_FILE=\$(ls ${file_paths[0]} 2>/dev/null || echo ${file_paths})
    
    # Extract header from first file
    zcat \$FIRST_FILE > ${cohort_dir}.${pheno}.${full_chromosome}.txt
    
    # Process each file, skipping header lines for all but the first file
    for f in ${file_list}; do
        if [ "\$f" != "\$FIRST_FILE" ]; then
            zcat \$f | tail -n +2 >> ${cohort_dir}.${pheno}.${full_chromosome}.txt
        fi
    done
    
    # Compress the final file
    gzip -9 ${cohort_dir}.${pheno}.${full_chromosome}.txt
    """

    stub:
    """
    echo stub | gzip > ${cohort_dir}.${pheno}.${full_chromosome}.txt.gz
    """
}