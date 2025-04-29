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
from os.path import exists, basename

# helper script
from scripts import seq_analysis, growth_analysis, helper_functions

# libs
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
import numpy as np

def seq_analysis_passage_1(color_list):
    """
    Analysis of HSV-1 passaging experiment in the presence or
    absence of ACV-
    """
    for folder in os.listdir("data/sequencing_results/detected_variants"):
        virus_path = os.path.join("data/sequencing_results/detected_variants", folder)
        if os.path.isdir(virus_path):
            print(f"Analysiere: {virus_path}")
            virus_name = os.path.basename(os.path.normpath(virus_path))
            reference_path = f"data/sequencing_results/references/{virus_name}.tabular"

            # Global settings for fonts
            plt.rcParams.update({
                'font.family': 'Arial',  # Set font to Arial
                'font.size': 12,  # Allgemeine Schriftgröße
                'font.weight': 'bold',  # Macht die gesamte Schrift fett
                'axes.titlesize': 12,  # Titelgröße
                'axes.labelsize': 12,  # Achsenbeschriftungsgröße
                'axes.labelweight': 'bold',  # Macht Achsenbeschriftungen fett
                'axes.titleweight': 'bold',  # Macht den Titel fett
                'xtick.labelsize': 12,  # X-Tick-Label-Größe
                'ytick.labelsize': 12,  # Y-Tick-Label-Größe
                'xtick.major.width': 2,  # X-Tick-Linien dicker machen
                'ytick.major.width': 2,  # Y-Tick-Linien dicker machen
                'legend.fontsize': 10,  # Legenden-Schriftgröße

            })

            concentrations = ['0_uM', '4_uM', '62_uM']

            print(f'Analysing passage 1 of {virus_name}')

            # read files
            virus_dictionary = seq_analysis.create_virus_dictionary(
                virus_path=virus_path,
                reference_path=reference_path,
                cutoff=0,
                filter_as_effect=True,
            )

            # determine number of subplots
            number_of_subplots = -1
            for dictionary in virus_dictionary:
                if not dictionary:
                    continue
                number_of_subplots += 1

            # Analyse freq distributions
            print(f'\t- Creating frequency plot')
            quantile = seq_analysis.frequency_plot(number_of_subplots, concentrations, color_list, virus_dictionary,
                                                   virus_name)

            # Analyse and plot counts per gene
            print(f'\t- Analysing counts per gene')
            # Mutations per gene plot
            seq_analysis.mutations_per_gene(concentrations, color_list, virus_dictionary, quantile, virus_name)

            # compare with published mutations and save to file
            table_of_published_mutations = pd.ExcelFile("data/S3.xlsx")
            seq_analysis.compare_with_published(concentrations, color_list, virus_dictionary, quantile,
                                                table_of_published_mutations,
                                                virus_name)

            ### TOGETHER with Jonas -> move as soon as finished  ####

            # Prepare the dictionaries for storing 'found' and 'not found' mutations data
            found_mutations_details = {'Replicate': [], 'Concentration': [], 'Mutation': [], 'As Mutation': [],
                                       'Effect': [], 'Protein': [], 'AF_diff': [], 'Ref_AF': []}
            not_found_mutations_details = {'Replicate': [], 'Concentration': [], 'Mutation': [], 'As Mutation': [],
                                           'Effect': [], 'Protein': [], 'AF_diff': [], 'Ref_AF': []}

            # Iterate through concentrations and replicates to fill the data
            for concentration in ['0_uM', '4_uM', '62_uM']:
                for replicate_index, replicate in enumerate(virus_dictionary[concentration]):
                    # Iterate through mutations within each replicate
                    for mutation, mutation_data in replicate.items():
                        mutation_name = replicate.get(mutation, {}).get('as mutation', mutation)
                        effect = replicate.get(mutation, {}).get('effect',
                                                                 'N/A')  # Assuming 'effect' is stored in replicate
                        protein = replicate.get(mutation, {}).get('protein',
                                                                  'N/A')  # Assuming 'protein' is stored in replicate

                        # Extract AF_diff and reference AF values
                        af_diff = mutation_data.get('AF_diff', 0)
                        ref_af = virus_dictionary['reference'].get(mutation, {}).get('AF', 0)

                        if af_diff >= quantile[0]:
                            if mutation in virus_dictionary['reference']:
                                # Add to 'found' mutations
                                found_mutations_details['Replicate'].append(replicate_index + 1)
                                found_mutations_details['Concentration'].append(concentration)
                                found_mutations_details['Mutation'].append(mutation)
                                found_mutations_details['As Mutation'].append(mutation_name)
                                found_mutations_details['Effect'].append(effect)
                                found_mutations_details['Protein'].append(protein)
                                found_mutations_details['AF_diff'].append(af_diff)
                                found_mutations_details['Ref_AF'].append(ref_af)
                            else:
                                # Add to 'not found' mutations
                                not_found_mutations_details['Replicate'].append(replicate_index + 1)
                                not_found_mutations_details['Concentration'].append(concentration)
                                not_found_mutations_details['Mutation'].append(mutation)
                                not_found_mutations_details['As Mutation'].append(mutation_name)
                                not_found_mutations_details['Effect'].append(effect)
                                not_found_mutations_details['Protein'].append(protein)
                                not_found_mutations_details['AF_diff'].append(af_diff)
                                not_found_mutations_details['Ref_AF'].append(ref_af)

            # Convert dictionaries to pandas DataFrames
            df_found_details = pd.DataFrame(found_mutations_details)
            df_not_found_details = pd.DataFrame(not_found_mutations_details)

            # Save the "Found Mutations" dataframe as a .txt file
            df_found_details.to_csv(
                f'Q:\IMMH-T-V-Clinical-Virus-Genomics\Generell stuff\Shared_analysis\HSV_resistance_analysis\output/{virus_name}_found_mutations.txt',
                sep='\t', index=False)

            # Save the "Not Found Mutations" dataframe as a .txt file
            df_not_found_details.to_csv(
                f'Q:\IMMH-T-V-Clinical-Virus-Genomics\Generell stuff\Shared_analysis\HSV_resistance_analysis\output/{virus_name}_not_found_mutations.txt',
                sep='\t', index=False)

            # Define colors for AF Diff per concentration
            af_diff_colors = {'0_uM': '#808080', '4_uM': '#FF0080', '62_uM': '#55AAAA'}
            af_ref_color = 'gainsboro'  # Standard color for AF Ref

            # Combine found and not found DataFrames
            df_found_details['Status'] = 'Found'
            df_not_found_details['Status'] = 'Not Found'
            df_combined = pd.concat([df_found_details, df_not_found_details])

            # Group by 'Protein' and 'As Mutation' to get the mean AF values
            df_grouped = df_combined.groupby(['Concentration', 'Status', 'Protein', 'As Mutation'], as_index=False)[
                ['AF_diff', 'Ref_AF']].mean()

            # Convert Ref_AF to negative for stacking effect
            df_grouped['Ref_AF'] = -df_grouped['Ref_AF']

            # Set the plot size and style
            plt.figure(figsize=(18, 10))
            sns.set(style="whitegrid")

            # Define colors for AF Diff per concentration
            af_diff_colors = {'0_uM': '#808080', '4_uM': '#FF0080', '62_uM': '#55AAAA'}
            af_ref_color = 'gainsboro'  # Standard color for AF Ref

            # Loop over concentrations to create subplots
            concentrations = ['0_uM', '4_uM', '62_uM']
            for i, concentration in enumerate(concentrations):
                # Create a subplot for each concentration
                ax = plt.subplot(2, 3, i + 1)

                # Filter data based on concentration
                df_conc = df_grouped[df_grouped['Concentration'] == concentration]

                # Filter for 'Found' and 'Not Found' status separately
                df_found = df_conc[df_conc['Status'] == 'Found']
                df_not_found = df_conc[df_conc['Status'] == 'Not Found']

                # Plot for Found Mutations (AF_diff positive, AF_ref negative)
                ax.barh(df_found['Protein'] + '-' + df_found['As Mutation'], df_found['AF_diff'],
                        color=af_diff_colors[concentration], label='AF_diff')
                ax.barh(df_not_found['Protein'] + '-' + df_not_found['As Mutation'], -df_not_found['Ref_AF'],
                        color=af_ref_color, label='Ref_AF')

                # Add labels and titles
                ax.set_title(f'{concentration} - Found and Not Found Mutations')
                ax.set_xlabel('AF_diff (positive) and Ref_AF (negative)')
                ax.set_ylabel('Protein - As Mutation')

                # Set y-axis labels to be more readable
                ax.tick_params(axis='y', labelrotation=0)

                # Add a legend
                ax.legend()

            # Adjust layout
            plt.tight_layout()
            plt.show()

            # Save the plot to a PDF file
            # output_dir = Path(
            #   r"Q:\IMMH-T-V-Clinical-Virus-Genomics\Generell stuff\Shared_analysis\HSV_resistance_analysis\output")
            # plt.savefig(output_dir / f"{virus_name}_mutation_plots.pdf", bbox_inches="tight")

            ############ end #################



if __name__ == '__main__':
    # define global colors for mock, 4, 62 µM
    color_def = ['grey', 'indianred', 'teal']
    # create output dir structure
    print('Creating output dir structure.')
    output_dir = 'output'
    if exists(output_dir):
        shutil.rmtree(output_dir)
    os.makedirs(output_dir)
    for sub_dir in ['growth', 'seq_analysis', 'exported_data', 'supplement']:
        os.makedirs(os.path.join(output_dir, sub_dir))

    # analyse IC50 parental
    print('Analysing IC50 for parental viruses')
    growth_analysis.parental_IC50('data/IC50/Parental.tabular', 'output/growth')
    # analyse viral growth for passage 1
    print('Analysing viral growth and IC50 for passage 1 and:')
    for fdir in ['data/growth_kinetics/passage_1/BACmid', 'data/growth_kinetics/passage_1/isolates']:
        print(f'\t...{basename(fdir)}')
        growth_analysis.growth_and_ic50(fdir,'data/IC50/passage_1', color_def, f'{output_dir}/growth')
    # analyse viral growth for passage 2 and 3 of K17+
    print('Analysing viral growth and IC50 for:')
    for fdir in ['data/growth_kinetics/K17_passage2_3/passage_2', 'data/growth_kinetics/K17_passage2_3/passage_3']:
        print(f'\t...{basename(fdir)}')
        growth_analysis.growth_and_ic50(fdir, 'data/IC50/K17_passage2_3', color_def, f'{output_dir}/growth', max_IC50=60)

    # remember relevant mutations and virus names for heatmap
    mutations_over_quantile_all = {}
    all_virus_names = []

    # perform the sequence analysis per virus
    for folder in os.listdir("data/sequencing_results/detected_variants"):
        virus_path = os.path.join("data/sequencing_results/detected_variants", folder)
        if os.path.isdir(virus_path):
            virus_name = os.path.basename(os.path.normpath(virus_path))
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

    print('Creating heatmap for mutation counts per gene over quantile')
    seq_analysis.plot_over_quantile_heatmap(mutations_over_quantile_all, color_def, all_virus_names)



