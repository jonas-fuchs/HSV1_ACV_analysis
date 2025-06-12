#!/usr/bin/env python3

"""
# This contains the main analysis pipeline for the manuscript xy

*short description:

- folder structure
- input data
- how to run
- output explanation


This code was written by Lena Jaki, as part of her PhD, and Dr. Jonas Fuchs.
"""

# built in
import shutil
import os
import sys
from os.path import exists, basename
import requests

# helper script
from scripts import seq_analysis, growth_analysis, helper_functions

# libs
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
import numpy as np
import re


if __name__ == '__main__':
    # define global colors for mock, 4, 62 µM
    color_def = ['silver', 'tan', 'saddlebrown']
    # create output dir structure
    print('Creating output dir structure.')
    output_dir = 'output'
    if exists(output_dir):
        shutil.rmtree(output_dir)
    os.makedirs(output_dir)
    for sub_dir in ['growth', 'seq_analysis', 'exported_data', 'supplement']:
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
    UL23_UL30_over_quantile = {'UL23':{}, 'UL30': {}}
    UL23_UL30_parental = {'UL23':{}, 'UL30': {}}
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
        print('\t -Analysing mutational plasticity of genes in the parental viruses')
        seq_analysis.mutational_breath_parental(virus_name, genbank, virus_dictionary)
        print('\t -Getting amino acid mutations in UL23/UL30')
        concentrations = ['0_uM', '4_uM', '62_uM']
        for concentration in concentrations:
            for replicate in virus_dictionary[concentration]:
                UL23_UL30_over_quantile = seq_analysis.find_mutations_in_db(replicate, quantile, virus_name, table_of_published_mutations, UL23_UL30_over_quantile)
        UL23_UL30_parental = seq_analysis.find_mutations_in_db(virus_dictionary['reference'], 0, virus_name, table_of_published_mutations, UL23_UL30_parental, analyse_parental=False)



        mutation_flanking_seq_analysis = {
            'INS': {
                'total': 0,
                'homopolymer_len': [],
                'homopolymer_type': [],
                'gc':[]
            },
            'DEL': {
                'total': 0,
                'homopolymer_len': [],
                'homopolymer_type': [],
                'gc': []
            },
            'SNP': {
                'total': 0,
                'homopolymer_len': [],
                'homopolymer_type': [],
                'gc': []
            }
        }

        fasta_seq = helper_functions.read_fasta(f'data/sequencing_results/reference/genbank/{virus_name}.fasta')[1]

        for mutation, mutation_data in virus_dictionary['reference'].items():
            mutation_flanking_seq_analysis[mutation_data['type']]['total'] += 1
            position = int(mutation_data['pos']) - 1
            if mutation_data['type'] in ['INS', 'DEL']:
                # for INDELs check the following nucleotide and not the actual position because:
                # T_100_TA means an insertion of A after the T at position 100 and TA_100_T means the deletion
                # of the A after position 100
                homo_pol_temp = helper_functions.is_homopolymeric_run(fasta_seq, position+1)
            else:
                # for SNPs check the actual position, -1 because vcfs are 1-based
                homo_pol_temp = helper_functions.is_homopolymeric_run(fasta_seq, position)

            if homo_pol_temp[1]:
                mutation_flanking_seq_analysis[mutation_data['type']]['homopolymer_len'].append(homo_pol_temp[0])
                mutation_flanking_seq_analysis[mutation_data['type']]['homopolymer_type'].append(homo_pol_temp[2])

            mutation_flanking_seq_analysis[mutation_data['type']]['gc'].append(helper_functions.calc_gc(position, fasta_seq, 10))





        for mu_type in ['INS', 'DEL', 'SNP']:
            length = len(mutation_flanking_seq_analysis[mu_type]['homopolymer_len'])
            print(mu_type, sum(mutation_flanking_seq_analysis[mu_type]['homopolymer_len'])/length, sum(mutation_flanking_seq_analysis[mu_type]['gc'])/mutation_flanking_seq_analysis[mu_type]['total'])
            for char in set(mutation_flanking_seq_analysis[mu_type]['homopolymer_type']):
                print(char, mutation_flanking_seq_analysis[mu_type]['homopolymer_type'].count(char))














    print('Creating heatmap for mutation counts per gene over quantile.')
    seq_analysis.plot_over_quantile_heatmap(mutations_over_quantile_all, color_def, all_virus_names)
    print('Comparing all UL23 and UL30 mutations to already published mutations.')
    seq_analysis.plot_ul23_ul30_mutations(UL23_UL30_over_quantile, UL23_UL30_parental)
    print('Plotting mutation enrichment over parental.')
    seq_analysis.plot_ul23_ul30_enrichment(UL23_UL30_over_quantile)

