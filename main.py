#!/usr/bin/env python3

"""
# This contains the main analysis pipeline for the manuscript xy

*short description:

- folder structure
- input data
- how to run
- output explanation


This code was written by Lena Jaki, as part of her PhD, and Jonas Fuchs.
"""



# built in
import os
import matplotlib as plt
import pandas as pd

# helper script
from scripts import analysis


def passage_1():
    """
    Analysis of HSV-1 passaging experiment in the presence or
    absence of ACV-
    """
    for folder in os.listdir("data/passage_1"):
        virus_path = os.path.join("data/passage_1", folder)
        if os.path.isdir(virus_path):
            print(f"Analysiere: {virus_path}")
            virus_name = os.path.basename(os.path.normpath(virus_path))
            reference_path = f"data/references/{virus_name}.tabular"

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

            # define colors and concentrations
            color_list = ['#808080', '#FF0080', '#55AAAA']
            concentrations = ['0_uM', '4_uM', '62_uM']

            print(f'Analysing passage 1 of {virus_name}')

            # read files
            virus_dictionary = analysis.create_virus_dictionary(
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
            quantile = analysis.frequency_plot(number_of_subplots, concentrations, color_list, virus_dictionary, virus_name)

            # Analyse and plot counts per gene
            print(f'\t- Analysing counts per gene')
            # Mutations per gene plot
            analysis.mutations_per_gene(concentrations, color_list, virus_dictionary, quantile, virus_name)

            # compare with published mutations and save to file
            table_of_published_mutations = pd.ExcelFile("data/S3.xlsx")
            analysis.compare_with_published(concentrations, color_list, virus_dictionary, quantile, table_of_published_mutations,
                                   virus_name)



            ### TOGETHER with Jonas -> move as soon as finished  ####
            rows = []
            # Counters and set for mutations evaluated
            found, not_found, mutations_evaluated = 0, 0, set()
            # Iterate over each concentration and its replicates
            for concentration in ['0_uM', '4_uM', '62_uM']:
                for replicate in virus_dictionary[concentration]:
                    # iterate over mutations within the replicate
                    for mutation, mutation_data in replicate.items():
                        # Only process mutations that exceed the threshold in AF_diff
                        if mutation_data['AF_diff'] >= quantile[0]:
                            # Determine if the mutation is found in the reference
                            found_in_ref = mutation in virus_dictionary['reference']
                            mutation_data['found_in_ref'] = found_in_ref

                            # Count the mutation only once
                            if mutation not in mutations_evaluated:
                                if found_in_ref:
                                    found += 1
                                else:
                                    not_found += 1
                            mutations_evaluated.add(mutation)

                            # Append a new row to the list
                            rows.append({
                                'concentration': concentration,
                                'mutation': mutation,
                                'protein': mutation_data.get('protein', None),
                                'AF_diff': mutation_data.get('AF_diff', None),
                                'found_in_ref': found_in_ref
                            })

            # Create DataFrame from accumulated rows
            df = pd.DataFrame(rows)

            ############ end #################


if __name__ == '__main__':
    passage_1()
