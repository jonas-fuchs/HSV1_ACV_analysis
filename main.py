#!/usr/bin/env python3

"""
This code was written by Lena Jaki, as part of her PhD, and Dr. Jonas Fuchs.
"""

# built in
import shutil
import os
import sys
from os.path import exists, basename
import requests
# helper script
from scripts import seq_analysis, growth_analysis, helper_functions, seq_analysis_passages
# libs
import pandas as pd


if __name__ == '__main__':
    # set standard numbering format
    pd.set_option('display.float_format', lambda x: '%.9f' % x)
    # define global colors for mock, 4, 62 µM
    color_def = ['silver', 'tan', 'saddlebrown']
    # create output dir structure
    print('Creating output dir structure.')
    output_dir = 'output'
    if exists(output_dir):
        shutil.rmtree(output_dir)
    os.makedirs(output_dir)
    for sub_dir in ['growth', 'seq_analysis', 'supplement', 'statistics', 'seq_analysis_15_passages']:
        os.makedirs(os.path.join(output_dir, sub_dir))
    # download mutation db from zenodo
    print('Checking for resistance db...')
    if os.path.exists('data/sequencing_results/mutation_db.xlsx'):
        print('...resistance DB exists.')
    else:
        try:
            response = requests.get('https://zenodo.org/records/15149867/files/Supplementary%20table%203.docx.xlsx?download=1', stream=True)
            response.raise_for_status()
            with open('data/sequencing_results/mutation_db.xlsx', 'wb') as file:
                for chunk in response.iter_content(chunk_size=8192):  # Download in chunks
                    file.write(chunk)
            print('...downloaded resistance db from https://zenodo.org/records/15149867 to data/sequencing_results/.')
        except requests.exceptions.ConnectionError as e:
            print(f"Connection error occurred: {e}")
        except Exception as e:
            print(e)
            sys.exit('...download failed. Pls download manually from https://zenodo.org/records/15149867 and store in data/sequencing_results/mutation_db.xlsx')

    table_of_published_mutations = pd.concat([pd.read_excel('data/sequencing_results/mutation_db.xlsx', sheet_name='HSV-1 TK'), pd.read_excel('data/sequencing_results/mutation_db.xlsx', sheet_name='HSV-1 Pol')])
    # analyse IC50 parental
    print('Analysing IC50 for parental viruses')
    growth_analysis.parental_IC50('data/IC50/Parental.tabular', 'output/growth')
    # analyse viral growth for passage 1
    print('Analysing viral growth and IC50 for passage 1 and:')
    for fdir in ['data/growth_kinetics/passage_1/BACmid', 'data/growth_kinetics/passage_1/isolates']:
        print(f'\t...{basename(fdir)}')
        growth_analysis.growth_and_ic50(fdir,'data/IC50/passage_1', color_def, f'{output_dir}/growth')
    # analyse viral growth for passage 2 and 3 of K17+
    print('Analysing viral growth and IC50 of K17+ for:')
    for fdir in ['data/growth_kinetics/K17_passage2_3/passage_2', 'data/growth_kinetics/K17_passage2_3/passage_3']:
        print(f'\t...{basename(fdir)}')
        growth_analysis.growth_and_ic50(fdir, 'data/IC50/K17_passage2_3', color_def, f'{output_dir}/growth', max_IC50=60)

    # remember relevant stuff
    mutations_over_quantile_all = {}
    counts_over_quantile_all = {}
    UL23_UL30_over_quantile = {'UL23':{}, 'UL30': {}}
    UL23_UL30_parental = {'UL23':{}, 'UL30': {}}
    mutation_patterns_all = {}
    all_virus_names = []

    # perform the sequence analysis per virus
    for folder in os.listdir("data/sequencing_results/detected_variants"):
        virus_path = os.path.join("data/sequencing_results/detected_variants", folder)
        if os.path.isdir(virus_path):
            virus_name = os.path.basename(os.path.normpath(virus_path))[2:]
            all_virus_names.append(virus_name)
            reference_path = f"data/sequencing_results/reference/variants/{virus_name}.tabular"
        else:
            continue
        print(f'Analysing passage 1 of {virus_name}')
        # read files
        genbank = helper_functions.parse_gb(f'data/sequencing_results/reference/genbank/{virus_name}.gb')
        virus_dictionary = seq_analysis.create_virus_dictionary(
            virus_path=virus_path,
            reference_path=reference_path,
            cutoff=0,
            filter_as_effect=False,
            genbank=genbank,
            virus_name=virus_name
        )
        print('\t -Testing distribution fits for variant frequencies at 0 µM.')
        seq_analysis.test_distributions(virus_dictionary, virus_name)
        print('\t -Plotting cumulative frequencies')
        quantile = seq_analysis.plot_variant_freq_per_genome(virus_dictionary, color_def, virus_name, show_legend=True if virus_name in ['K17+_UL23(P84L)_BAC', 'FR_resistant'] else False)
        print('\t -Getting mutations over quantile')
        mutations_over_quantile_all = seq_analysis.get_mutations_over_qauntile(virus_dictionary, virus_name, mutations_over_quantile_all, quantile)
        counts_over_quantile_all = seq_analysis.get_mutations_over_qauntile(virus_dictionary, virus_name, counts_over_quantile_all, quantile, only_as=False)
        print('\t -Analysing mutational plasticity of genes in the parental viruses')
        seq_analysis.mutational_breath_parental(virus_name, genbank, virus_dictionary)
        print('\t -Getting amino acid mutations in UL23/UL30')
        concentrations = ['0_uM', '4_uM', '62_uM']
        for concentration in concentrations:
            for replicate in virus_dictionary[concentration]:
                UL23_UL30_over_quantile = seq_analysis.find_mutations_in_db(virus_dictionary[concentration][replicate], quantile, virus_name, table_of_published_mutations, UL23_UL30_over_quantile, replicate_identifier=replicate, concentration=concentration)
        UL23_UL30_parental = seq_analysis.find_mutations_in_db(virus_dictionary['reference'], 0, virus_name, table_of_published_mutations, UL23_UL30_parental, analyse_parental=False)
        print('\t -Checking mutational patterns at each mutation of the parental virus')
        mutation_patterns_all[virus_name] = seq_analysis.analyse_patterns(virus_name, virus_dictionary)
    print('creating table for all UL23 and UL30 mutations found in the parental viruses')

    with open(f'{output_dir}/seq_analysis/parental_UL23_30_mutations.txt', 'w') as f:
        for gene in UL23_UL30_parental:
            for mutation in UL23_UL30_parental[gene]:
                virus_string = ''
                for virus in UL23_UL30_parental[gene][mutation]['unique viruses']:
                    virus_string += f'{virus}, '
                virus_string = virus_string[:-2]
                print(f'{gene}\t{mutation}\t{UL23_UL30_parental[gene][mutation]['resistance']}\t{virus_string}', file=f)

    print('Creating heatmap for mutation counts per gene over quantile.')
    seq_analysis.plot_over_quantile_heatmap(mutations_over_quantile_all, color_def, all_virus_names)
    seq_analysis.plot_mutations_over_quantile(counts_over_quantile_all, color_def)
    print('Comparing all UL23 and UL30 mutations to already published mutations.')
    seq_analysis.plot_ul23_ul30_mutations(UL23_UL30_over_quantile, UL23_UL30_parental)
    print('Plotting mutation enrichment over parental.')
    seq_analysis.plot_ul23_ul30_enrichment(UL23_UL30_over_quantile)
    print('Plotting percentage of subsitution types per virus.')
    seq_analysis.plot_mutation_types_per_virus(mutation_patterns_all)
    print('Plotting detected mutation patterns')
    seq_analysis.plot_seq_patterns(mutation_patterns_all)
    print('Analysing cell culture passages.')
    df_lists_cell_culture_passages = seq_analysis_passages.read_in_cell_culture_passages('data/Passaging/Line 1', 'data/Passaging/Line 2', 'data/Passaging/Line 3')
    print('Tracking mutations over 15 passages and 3 lines.')
    variant_track = seq_analysis_passages.track_variants_over_passages(df_lists_cell_culture_passages, table_of_published_mutations)
    # apply filtering for line common, non-increasing mutations
    print('Subsetting data for common mutations...')
    variant_track_subset, dropped_keys = seq_analysis_passages.subset_variant_track(variant_track)
    print(f'...excluded {len(dropped_keys)} of {len(variant_track_subset)} mutations')
    print('Analysing overlap between lines pre and post filtering.')
    seq_analysis_passages.plot_venn_diagramm(df_lists_cell_culture_passages, 'prior_filter')
    seq_analysis_passages.plot_venn_diagramm(df_lists_cell_culture_passages, 'post_filter', dropped_keys)
    print('Analysing variant frequency development pre and post filtering.')
    seq_analysis_passages.plot_variant_freq_over_passages(variant_track, 'prior_filter')
    seq_analysis_passages.plot_variant_freq_over_passages(variant_track_subset, 'post_filter')
    print('Analysing mutation types pre and post filtering.')
    seq_analysis_passages.plot_mutation_types(variant_track, 'prior_filter')
    seq_analysis_passages.plot_mutation_types(variant_track_subset, 'post_filter')
    print('Plotting TK/POL mutations that increase at least by 5-fold in their variant frequency')
    seq_analysis_passages.plot_UL23_UL30_mutations_in_passages(variant_track)
    print('Analysing first and last passage in which mutations were detected pre and post filtering.')
    seq_analysis_passages.plot_sankey_passages(variant_track, 'prior_filter')
    seq_analysis_passages.plot_sankey_passages(variant_track_subset, 'post_filter')


