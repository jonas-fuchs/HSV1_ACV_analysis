#!/usr/bin/env python3

"""
Here will be some info about this script in the future!
"""


# import libs
import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.colors import to_rgba
import pandas as pd
import seaborn as sns
from natsort import natsort_keygen, natsorted
from scipy.stats import lognorm, norm, gamma, weibull_min, expon, kstest


# own
from scripts.helper_functions import get_files, list_folder_names, set_size


def read_tabular(data_path: str, af_cutoff: float, filter_as_effect: bool, genbank: dict, virus_name: str) -> dict:
    """
    reads in tabular files from BAMdash
    :param data_path: path to tabular file
    :param af_cutoff: cutoff for variant frequency
    :param filter_as_effect: filter for variants that have an as effect
    :param genbank: genbank file for the virus for correct id to gene name mapping
    :param virus_name: name of the virus
    :return: mutations for each replicate as dictionary
    """

    # create a dict for replacing protein identifiers with gene names
    replacements = {}

    for id in genbank[virus_name]['features']['CDS']:
        try:
            replacements[genbank[virus_name]['features']['CDS'][id]['protein_id']] = \
            genbank[virus_name]['features']['CDS'][id]['gene']
        except KeyError:
            continue

    # add additional replacements for combi mutations
    replacements["YP_009137089.1 | YP_009137091.1"] = "UL17"  # no double mutation but within splice region
    replacements["YP_009137075.1 | YP_009137076.1"] = "UL1|UL2"
    replacements["YP_009137100.1 | YP_009137101.1"] = "UL26|UL26.5"
    replacements["YP_009137089.1 | YP_009137090.1"] = "UL16"  # no double mutation but within splice region
    replacements['YP_009137087.1 | YP_009137088.1'] = 'UL13|UL14'
    replacements['YP_009137143.1 | YP_009137144.1'] = 'US8|US8A'
    replacements['YP_009137146.1 | YP_009137147.1'] = 'US10|US11'
    replacements['YP_009137083.1 | YP_009137084.1'] = 'UL9|UL10'
    replacements['YP_009137085.1 | YP_009137086.1'] = 'UL11|UL12'
    replacements['YP_009137097.1 | YP_009137098.1'] = 'UL23|UL24'
    replacements['YP_009137105.1 | YP_009137106.1'] = 'UL30|UL31'
    replacements['YP_009137128.1 | YP_009137129.1'] = 'UL52|UL53'
    replacements['YP_009137106.1 | YP_009137107.1'] = 'UL31|UL32'
    replacements['YP_009137080.1 | YP_009137081.1'] = 'UL6|UL7'

    # track which of those genes we have visited, so that repeat regions are not
    # counted twice in the end.
    visited = {
        'previous': None,
        'RL1': [False, False],  # (currently seeing it, already seen)
        'RL2': [False, False],
        'RS1': [False, False],
    }

    data_dict = {}

    with open(data_path, 'r') as data:
        for line in data:
            # get header lines
            if line.startswith('position'):
                key_values = line.strip().split('\t')
                # check which header line index contains 'effect'
                ignore_index = [i for i, x in enumerate(key_values) if x == 'effect'][0]
                continue
            if len(line.strip()) == 0:
                continue
            line_values = line.strip().split('\t')
            # only write to dictionary if there is an effect on the as level
            if filter_as_effect:
                if line_values[ignore_index] in ['NONE', 'SYN', 'SYN | SYN']:
                    continue
            # define unique mutation
            mutation = f'{line_values[1]}_{line_values[0]}_{line_values[2]}'  # A_53_T
            # check if the mutation is over the cutoff. we have to iterate as af pos
            # is not fixed
            for key_value, line_value in zip(key_values, line_values):
                if key_value == 'AF':
                    break
            if float(line_value.replace(',', '.')) < af_cutoff:
                continue
            # create nested dictionary
            if mutation not in data_dict:
                data_dict[mutation] = {'ref': line_values[1],
                                       'pos': line_values[0],
                                       'alt': line_values[2]
                                       }
            # write to nested dictionary and convert af to float
            for key_value, line_value in zip(key_values[3:], line_values[3:]):
                if key_value == 'AF':
                    line_value = float(line_value.replace(',', '.'))
                    data_dict[mutation]['AF_diff'] = line_value

                data_dict[mutation][key_value] = line_value

                if key_value == 'protein':
                    if line_value in replacements.keys():
                        data_dict[mutation]['protein'] = replacements[line_value]

            # check if we already have checked RL1, RL2 and RS1 mutations and delete
            # the current key to ensure that mutations in these genes are not counted
            # twice -> exclude all mutations from the second gene occurrence
            protein = data_dict[mutation]['protein']
            if protein in visited:
                visited[protein][0] = True
                if all(visited[protein]):
                    data_dict.pop(mutation, None)
            if visited['previous'] in visited and protein not in visited:
                visited[visited['previous']][1] = True
            visited['previous'] = protein


    return data_dict


def normalize_af_to_reference(reference: dict, sample: dict) -> dict:
    """
    take sample dictionary and compare it to reference

    :param reference: ref mutation dictionary
    :param sample: sample mutation dictionary
    :return:
    """
    for mutation in sample.keys():
        if mutation not in reference:
            continue
        # normalize af frequency to reference
        sample[mutation]['AF_diff'] = abs(sample[mutation]['AF'] - reference[mutation]['AF'])

    return sample


def create_virus_dictionary(virus_path: str, reference_path: str, cutoff: float, filter_as_effect: bool, genbank: dict, virus_name: str) -> dict:
    """
    creates a dictionary containing reference and all replicates for all concentration

    :param virus_path: folder for virus
    :param reference_path: path for reference.tabular
    :param cutoff: calling cutoff
    :param filter_as_effect: filter for variants that have an as effect
    :param genbank: genbank file for the virus for correct id to gene name mapping
    :param virus_name: name of the virus

    :return: virus dictionary
    """

    virus_dictionary = {}
    virus_dictionary['reference'] = read_tabular(reference_path, af_cutoff=cutoff, filter_as_effect=filter_as_effect, genbank=genbank, virus_name=virus_name)  # add reference file to dict

    for concentration in list_folder_names(virus_path):
        concentration_folder_path = f'{virus_path}/{concentration}'  # define the concentration path
        virus_dictionary[concentration] = []  # ini list for virus dictionary
        # read in each of the files and compare to reference
        for file in get_files(concentration_folder_path):
            sample = read_tabular(file, af_cutoff=cutoff, filter_as_effect=filter_as_effect, genbank=genbank, virus_name=virus_name)
            virus_dictionary[concentration].append(
                #sample
                normalize_af_to_reference(reference=virus_dictionary['reference'],
                                               sample=sample)
            )

    return virus_dictionary


def test_distributions(virus_dictionary: dict, virus_name: str):
    """
    Test different distributions for variants without selection pressure
    """
    # Extract AF_diff values from the dictionary
    af_diff_all_replicates, data_distribution_fits = [], pd.DataFrame()

    for dict_idx, entry in enumerate(virus_dictionary['0_uM']):
        for mutation, details in entry.items():
            af_diff_all_replicates.append(details["AF_diff"])

    # Example data
    data = af_diff_all_replicates
    # Define distributions to test
    distributions = {
        "lognorm": lognorm,
        "norm": norm,
        "gamma": gamma,
        "weibull_min": weibull_min,
        "expon": expon
    }

    # Fit each distribution and calculate metrics
    results = []
    x = np.linspace(0, 0.3, 100)
    # ini figure
    plt.figure(figsize=(5, 3))
    for name, dist in distributions.items():
        try:
            # Fit distribution
            params = dist.fit(data)
            # Calculate PDF
            pdf = dist.pdf(x, *params)
            # Kolmogorov-Smirnov test
            ks_stat, ks_p = kstest(data, dist.name, args=params)
            # Log-likelihood
            loglik = np.sum(dist.logpdf(data, *params))
            # Save results
            results.append({
                'distribution': name,
                'Kolmogorov-Smirnov statistics': ks_stat,
                'Kolmogorov-Smirnov p-value': ks_p,
                'log_likelihood': loglik,
            })
            # Plot PDF
            plt.plot(x, pdf, label=f"{name} PDF", linewidth=1)
        except Exception as e:
            print(f"Could not fit {name}: {e}")

    # Plot histogram of data
    plt.hist(data, bins=100, density=True, alpha=0.6, color='gray')
    plt.xlim(left=-0.01, right=0.3)
    plt.legend(frameon=False)
    plt.ylabel('counts per bin')
    plt.xlabel('Δ variant frequency at 0 µM')
    sns.despine()
    plt.tight_layout()
    plt.savefig(f'output/supplement/{virus_name}_0µM_fitting.pdf')
    plt.close()

    # Plot and save data
    results = sorted(results, key=lambda x: (x["Kolmogorov-Smirnov statistics"], -x["log_likelihood"]))
    pd.DataFrame(results).to_csv(f'output/supplement/{virus_name}_0µM_fitting.tabular', sep='\t')


def plot_variant_freq_per_genome(virus_dictionary: dict, color_def: list, virus_name: str, pdf_color: str = 'black', show_legend: bool = True):
    """
    calculate the quantile and plot cumulative frequencies
    """

    # Extract AF_diff values from the dictionary
    af_diff_all_replicates = []

    for dict_idx, entry in enumerate(virus_dictionary['0_uM']):
        for mutation, details in entry.items():
            af_diff_all_replicates.append(details["AF_diff"])

    # Fit the lognormal distribution to the data
    x_plot_1 = np.linspace(0, 1, 300)
    params = lognorm.fit(af_diff_all_replicates)
    pdf = lognorm.pdf(x_plot_1, *params)
    quantile = lognorm.ppf(0.95, *params)
    x_quantile = x_plot_1[x_plot_1 > quantile]
    pdf_quantil = pdf[x_plot_1 > quantile]

    # get all the data for the second plot
    x_plot_2, x_value_labels, x_value_counter = [], [], 0
    y_values = []
    color_list = []
    for concentration, color in zip(['0_uM', '4_uM', '62_uM'], color_def):
        # skip empty dict
        if not concentration:
            continue
        x_value_label = 1
        for replicate in virus_dictionary[concentration]:
            for mutation in replicate:
                x_plot_2.append(x_value_counter)
                y_value = replicate[mutation]['AF_diff']
                y_values.append(y_value)
            x_value_labels.append(f'rep {x_value_label}')
            color_list.append(to_rgba(color, 1))
            x_value_label += 1
            x_value_counter += 1

    # generate the two plots
    fig, ax = plt.subplots()
    # first plot:
    # histogram and pdf
    ax.hist(af_diff_all_replicates, density=True, bins=100, histtype='stepfilled', alpha=0.6, color=color_def[0])
    # Plot the fitted lognormal PDF
    ax.plot(x_plot_1, pdf, linewidth=1, color=pdf_color, label='log-normal pdf')
    ax.fill_between(x_quantile, y1=pdf_quantil, color=pdf_color, alpha=0.7)
    # Set plot limits and legend
    ax.set_xlim(0, 1)
    ax.text(quantile, ax.get_ylim()[1] / 5, s=f'95 percentile: {round(quantile, 2)}', color=pdf_color)
    ax.axvline(quantile, ymin=0, ymax=1/5, color=pdf_color, linestyle='--', linewidth=1)
    if show_legend:
        ax.legend(loc='best', frameon=False)
    ax.set_xlabel('Δ variant frequency at 0 µM')
    ax.set_ylabel('counts per bin')
    sns.despine()
    set_size(1.5, 1.5)
    plt.savefig(f'output/seq_analysis/{virus_name}_cumulative_freq.pdf', bbox_inches='tight')
    plt.close(fig)

    # second plot: replicate scatter
    fig, ax = plt.subplots()
    sns.stripplot(x=x_plot_2, y=y_values, ax=ax, palette=color_list, edgecolor='k', hue=x_plot_2, linewidth=0.5,
                  legend=False, jitter=True, size=4)
    # custom legend
    if show_legend:
        custom_legend_labels = ['0 µM', '4 µM', '62 µM']
        custom_legend_colors = color_def
        concentration_handles = [
            Patch(color=color, label=label)
            for color, label in zip(custom_legend_colors, custom_legend_labels)
        ]
        quantile_handle = Line2D([0], [0], color=pdf_color, linestyle='--', linewidth=1, label='95 percentile')
        all_handles = concentration_handles + [quantile_handle]
        ax.legend(handles=all_handles, frameon=True, loc='upper left')
    # general formatting
    ax.set_xticks(list(set(x_plot_2)), x_value_labels, rotation=45, ha='right')
    ax.axhline(y=quantile, xmin=0, linestyle="--", color=pdf_color, linewidth=1)
    ax.set_ylim(bottom=0, top=1.05)
    ax.set_ylabel('Δ variant frequency')

    # generall settings
    sns.despine()
    set_size(x_value_counter / 6, 1.5)
    # Show the plot
    plt.savefig(f'output/seq_analysis/{virus_name}_freq_per_rep.pdf', bbox_inches='tight')
    plt.close(fig)

    return quantile


def get_mutations_over_qauntile(virus_dictionary:dict, virus_name: str, mutations_over_quantile_all:dict, quantile: float):
    """
    get all mutations over quantile and add to dict
    """

    concentrations = ['0_uM', '4_uM', '62_uM']
    for concentration in concentrations:
        for replicate_idx, replicate in enumerate(virus_dictionary[concentration]):
            rep_identifier = f"{virus_name}_{concentration}_rep{replicate_idx + 1}"
            mutations_over_quantile_all[rep_identifier] = {}
            for mutation, mutation_dict in replicate.items():
                if mutation_dict['AF_diff'] >= quantile and mutation_dict['as mutation'] != 'NONE':
                    if mutation_dict['protein'] not in mutations_over_quantile_all[rep_identifier]:
                        mutations_over_quantile_all[rep_identifier][mutation_dict['protein']] = 1
                    else:
                        mutations_over_quantile_all[rep_identifier][mutation_dict['protein']] += 1

    return mutations_over_quantile_all


def plot_over_quantile_heatmap(mutations_over_quantile_all: dict, color_def: list, all_virus_names: list):
    """
    create heatmap with counts per gene over quantile threshold
    """
    over_quantile_matrix = pd.DataFrame(mutations_over_quantile_all).fillna(0).astype(int)
    over_quantile_matrix = over_quantile_matrix.loc[natsorted(over_quantile_matrix.index)]

    fig, ax = plt.subplots(figsize=(13, 7), nrows=2, height_ratios=[17, 1], sharex=True, gridspec_kw={'hspace': 0.01})

    # create the heatmap
    sns.heatmap(over_quantile_matrix, annot=False, fmt="d", cmap="gist_heat_r", ax=ax[0], cbar=False, linecolor='lightgrey', linewidths=0.5)

    # create the annotation in ax[1]
    previous_x = 0
    virus_switch_pos = [0]
    # create a color dict for the anotation
    color_dict = {}
    for concentration, color in zip(['0_uM', '4_uM', '62_uM'], color_def):
        color_dict[concentration] = color

    # figure out where to plot the annotation
    for i, name in enumerate(over_quantile_matrix.columns):
        for c in color_dict:
            if c in name:
                concentration = c
        if i == 0:
            previous_concentration = concentration
        if concentration == previous_concentration and i != len(over_quantile_matrix.columns) - 1:
            continue
        if concentration == '0_uM' or i == len(over_quantile_matrix.columns) - 1:
            virus_switch_pos.append(i)
        ax[1].hlines(xmin=previous_x, xmax=i + 1, y=1, linewidth=20, color=color_dict[previous_concentration])
        previous_x = i
        previous_concentration = concentration

    # define which ticks to plot, their location and plot h lines
    x_ticks = []
    for i, pos in enumerate(virus_switch_pos):
        if i + 1 != len(virus_switch_pos):
            ax[0].vlines(x=pos, ymin=0, ymax=len(over_quantile_matrix.columns), colors='black', linewidth=1)
            x_ticks.append(virus_switch_pos[i + 1] - (virus_switch_pos[i + 1] - pos) / 2)
        else:
            ax[0].vlines(x=pos + 0.95, ymin=0, ymax=len(over_quantile_matrix.columns), colors='black', linewidth=1)
    # set ticks
    x_labels = []
    x_label_colors = []
    for name in all_virus_names:
        if name.endswith('_BAC'):
            x_labels.append(name.rstrip('_BAC'))
            x_label_colors.append('steelblue')
        else:
            x_labels.append(name)
            x_label_colors.append('black')
    ax[1].set_xticks(x_ticks)
    ax[1].set_xticklabels(x_labels)
    ax[1].set_yticks([])
    for xtick, color in zip(ax[1].get_xticklabels(), x_label_colors):
        xtick.set_color(color)
    ax[0].set_ylabel('HSV-1 genes')
    ax[1].set_ylabel('ACV concentration', rotation='horizontal', ha='right', va='center')

    x_tick_legend = [
        Line2D([0], [0], color='steelblue', lw=4, label='BAC-derived'),
        Line2D([0], [0], color='black', lw=4, label='Isolate'),
    ]

    # create a custom legend
    cmap_legend = [
        Patch(facecolor=plt.cm.gist_heat_r(0), label='0', edgecolor='grey', linewidth=0.5),
        Patch(facecolor=plt.cm.gist_heat_r(0.33), label='1', edgecolor='grey', linewidth=0.5),
        Patch(facecolor=plt.cm.gist_heat_r(0.66), label='2', edgecolor='grey', linewidth=0.5),
        Patch(facecolor=plt.cm.gist_heat_r(0.99), label='3', edgecolor='grey', linewidth=0.5),
    ]
    concentration_legend = [
        Patch(facecolor=color_dict['0_uM'], label='0 µM'),
        Patch(facecolor=color_dict['4_uM'], label='4 µM'),
        Patch(facecolor=color_dict['62_uM'], label='62 µM'),
    ]
    spacing = Line2D([0], [0], color='none', lw=0, label='')
    legend_handles = (
            x_tick_legend +
            [spacing] +
            cmap_legend +
            [spacing] +
            concentration_legend
    )
    ax[0].legend(
        handles=legend_handles,
        loc='upper center',
        bbox_to_anchor=(0.5, 1.1),
        ncol=len(legend_handles),
        frameon=False,
    )
    # save the figure
    sns.despine(left=True, bottom=True)
    plt.savefig('output/seq_analysis/mutation_per_gene_heatmap.pdf')


def mutational_breath_parental(virus_name: str, genbank: dict, virus_dictionary: dict):
    """
    Generate an overview plot that shows how many variants have been detected per gene
    normalized per kilobase.

    :param virus_name: name of the virus
    :param genbank: genbank dictionary for gene mapping
    :param virus_dictionary: all variants including parental
    """
    coverage = pd.read_csv(f'data/sequencing_results/reference/coverage/{virus_name}.tsv', sep='\t')
    mutations_per_gene = {}

    for id in genbank[virus_name]['features']['CDS']:
        try:
            gene = genbank[virus_name]['features']['CDS'][id]['gene']
        except KeyError:
            continue
        locations = genbank[virus_name]['features']['CDS'][id]['location']
        # calc mean coverage per gene
        mean_cov, length = 0, 0
        for loc in locations:
            mean_cov_temp = coverage[(coverage['pos'] >= loc[0]) & (coverage['pos'] <= loc[1])]['coverage'].sum()
            mean_cov += mean_cov_temp
            length += loc[1] - loc[0]
        mutations_per_gene[gene] = {
            'mean_coverage': mean_cov / length,
            'length': length,
            'n_mutations_syn': 0,
            'n_mutation_non_syn': 0
        }

    for mutation in virus_dictionary['reference']:
        proteins = virus_dictionary['reference'][mutation]['protein']
        if proteins == 'NONE':
            continue
        # handle mutations that effect two or more genes separately
        if '|' in proteins:
            proteins = proteins.split('|')
        else:
            proteins = [proteins]
        for protein in proteins:
            if virus_dictionary['reference'][mutation]['as mutation'] == 'NONE':
                mutations_per_gene[protein]['n_mutations_syn'] += 1
            else:
                mutations_per_gene[protein]['n_mutation_non_syn'] += 1

    # concert to df
    mutations_per_gene = pd.DataFrame.from_dict(mutations_per_gene)
    mutations_per_gene.loc['normalized_syn'] = mutations_per_gene.loc['n_mutations_syn'] / mutations_per_gene.loc[
        'length'] * 1000
    mutations_per_gene.loc['normalized_non_syn'] = mutations_per_gene.loc['n_mutation_non_syn'] / \
                                                   mutations_per_gene.loc['length'] * 1000

    # ini figure
    fig, ax = plt.subplots(figsize=(15, 2.5))
    ax2 = ax.twinx()
    x = np.arange(len(mutations_per_gene.columns))  # the label locations
    # plot
    ax.bar(x, mutations_per_gene.loc["normalized_syn"], 0.8, label='non-coding', color='gray')
    ax.bar(x, mutations_per_gene.loc["normalized_non_syn"], 0.8, bottom=mutations_per_gene.loc["normalized_syn"],
                  label='coding', color='skyblue')
    ax2.plot(x, mutations_per_gene.loc['mean_coverage'], label='mean coverage', marker='.', markersize=8, ls='--',
             color='grey')
    # axis formatiing
    ax.set_ylabel('variants/kb')
    ax.set_xticks(x)
    ax.set_xticklabels(mutations_per_gene.columns, rotation=90)
    ax.set_xlim(left=-0.8, right=max(x) + 0.8)
    ax2.set_ylabel('mean coverage')
    ax2.set_yscale('log')
    ax2.set_ylim(bottom=100)
    # legend
    lines, labels = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax2.legend(lines + lines2, labels + labels2, bbox_to_anchor=(0.5, 1.05), ncols=3)
    # save figure
    plt.tight_layout()
    sns.despine(right=False)
    plt.savefig(f'output/seq_analysis/{virus_name}_parental_mutations_per_gene.pdf')
    plt.close()











def mean_mutations_per_gene(sample_list: dict, concentration: str, threshold: float):
    """

    :param sample_list:
    :param concentration:
    :param threshold:
    :return:
    """

    filtered_mutations = {}
    mutations_summary = {}

    # Process each mutation in the sample list
    for replicate_index, replicate in enumerate(sample_list):  # Enumerate for index tracking
        for mutation in replicate.values():
            # Use .get() to avoid KeyError if 'AF_diff' or 'protein' is missing
            if mutation.get('AF_diff', 0) <= threshold:  # Default to 0 if 'AF_diff' is missing
                continue
            if mutation.get('protein') == 'NONE':  # Skip if 'protein' is 'NONE'
                continue
            protein = mutation.get('protein')
            if protein:  # Proceed only if 'protein' is not None
                # Update mutations_summary for replicate-specific data
                if replicate_index not in mutations_summary:
                    mutations_summary[replicate_index] = {}
                if protein not in mutations_summary[replicate_index]:
                    mutations_summary[replicate_index][protein] = 1
                else:
                    mutations_summary[replicate_index][protein] += 1

                # Update mutations_per_replicate for aggregated counts across all replicates
                if protein not in filtered_mutations:
                    filtered_mutations[protein] = 1
                else:
                    filtered_mutations[protein] += 1



    # Normalize mutations_per_replicate
    if filtered_mutations:
        total_counts = len(sample_list)
        filtered_mutations = {protein: count / total_counts for protein, count in filtered_mutations.items()}
        # Output results


    # Create tuples for each protein based on mutations_summary
    protein_tuples = {}
    for replicate_index, proteins in mutations_summary.items():
        for protein in proteins.keys():
            if protein not in protein_tuples:
                protein_tuples[protein] = 0
            protein_tuples[protein] += 1

    # Generate final output as tuples
    protein_summary_tuples = {protein: (len(sample_list), count) for protein, count in protein_tuples.items()}


    # Convert the filtered mutations to a DataFrame for the current concentration
    df = pd.DataFrame(filtered_mutations.items(), columns=['Protein', 'Normalized Count'])
    df['concentration'] = concentration

    # Add replicates found and total replicates from protein_summary_tuples
    df['Replicates Found'] = df['Protein'].apply(lambda protein: protein_summary_tuples[protein][1])
    df['Total Replicates'] = df['Protein'].apply(lambda protein: protein_summary_tuples[protein][0])



    return df


def sort_and_map_colors(df, color_list, concentration_column):
    """
    sorting and adding color information to df
    :param df:
    :param color_list:
    :param concentration_column:
    :return:
    """

    # Sortiere das DataFrame nach der 'Protein'-Spalte
    df_sorted = df.sort_values(
        by="Protein",
        key=natsort_keygen()
    ).reset_index(drop=True)  # Index zurücksetzen

    # Mappe Konzentrationen zu Farben
    concentration_to_color = {
        '0_uM': color_list[0],
        '4_uM': color_list[1],
        '62_uM': color_list[2]
    }
    df_sorted['color'] = df_sorted[concentration_column].map(concentration_to_color)

    return df_sorted


def frequency_plot(number_of_subplots, concentrations, color_list, virus_dictionary, virus_name):
    # generate plot for histogram
    fig, axes = plt.subplots(nrows=number_of_subplots, ncols=2, width_ratios=[5, 5])

    # iteration through concentration folders
    for idx, (concentration, color) in enumerate(zip(concentrations, color_list)):

        ax_counts = axes[idx, 0]  # left: Histogram
        ax_violin = axes[idx, 1]  # right: Violinplot

        sample_list = virus_dictionary[concentration]
        if not sample_list:
            continue

        # Histogramm
        quantile = plot_counts_per_rep(
            sample_list=sample_list,
            ax=ax_counts,
            concentration=concentration,
            color=color,
            bin_size=0.0018,
            return_quantil=True if concentration == '0_uM' else False,
            quantil=quantile if concentration != '0_uM' else None,
        )

        # Violinplot
        plot_scatter(sample_list=sample_list, ax=ax_violin, color=color, quantil=quantile)
        # Format concentration name (replace underscores and u)
        formatted_concentration = concentration.replace('_', ' ').replace('u', 'µ')
        ax_counts.set_title(f"{formatted_concentration} ", loc="left", fontweight="bold", fontsize=14)

    # no frame
    sns.despine()
    fig.set_size_inches(9, 4*number_of_subplots)
    plt.tight_layout()
    plt.savefig(f'output/{virus_name}_freq_histo.pdf', bbox_inches="tight")

    return quantile


def mutations_per_gene(concentrations, color_list, virus_dictionary, quantile, virus_name):
    df_list = []

    # iteration through concentration folders
    for idx, (concentration, color) in enumerate(zip(concentrations, color_list)):
        sample_list = virus_dictionary.get(concentration, [])
        if not sample_list:
            continue
        # generate a df with gene and mean counts per gene and replicate
        df_list.append(mean_mutations_per_gene(sample_list=sample_list,
                                                    concentration=concentration,
                                                    threshold=quantile[0],
                                                    )

                       )
    final_df = pd.concat(df_list)
    # sorts via gene and adds color information to df
    df_sorted = sort_and_map_colors(df=final_df, color_list=color_list, concentration_column="concentration")
    # Reihenfolge sicherstellen (nur die tatsächlich vorhandenen Konzentrationen verwenden)
    hue_order = [conc for conc in ["0_uM", "4_uM", "62_uM"] if conc in df_sorted['concentration'].unique()]
    color_dict = {concentration: color for concentration, color in
                  zip(df_sorted['concentration'].unique(), df_sorted['color'].unique())}

    plt.figure(figsize=(5, 0.3 * len(df_sorted)))

    # Barplot erstellen
    ax = sns.barplot(
        data=df_sorted,
        x='Normalized Count',
        y='Protein',
        palette=color_dict,
        hue='concentration',
        hue_order=hue_order,
        alpha=0.7,
        width=0.7
    )

    # Sortiere den DataFrame explizit nach 'Protein' und 'hue_order'
    sorted_df = df_sorted.sort_values(by=['Protein', 'concentration'], key=lambda col: col.map(
        {k: v for v, k in enumerate(hue_order)} if col.name == 'concentration' else col))
    # Iteriere über die gezeichneten Balken und zugeordnete Datenzeilen
    for bar, (_, row) in zip(ax.patches, sorted_df.iterrows()):
        # Koordinaten des aktuellen Balkens
        x = bar.get_width()
        y = bar.get_y() + bar.get_height() / 2
        # Beschriftung erstellen
        replicates = row['Replicates Found']
        total_replicates = row['Total Replicates']
        label = f"{replicates}/{total_replicates}"
        # Text hinzufügen
        ax.text(
            x + 0.02,
            y,
            label,
            va='center',
            ha='left',
            fontsize=8,
            color='black'
        )

    # Legende anpassen
    handles, labels = ax.get_legend_handles_labels()
    labels = [x.replace('_', ' ').replace('u', 'µ') for x in labels]
    sns.despine()

    plt.legend(framealpha=0.7,
               loc="upper right",
               frameon=False,
               handles=handles,
               labels=labels,
               )
    plt.xlabel('mean mutations count')
    plt.ylabel('gene')
    plt.tight_layout()
    plt.xlim(0, 3)

    plt.savefig(f'output/{virus_name}_counts_per_gene.pdf', bbox_inches="tight")


def compare_with_published(concentrations, color_list, virus_dictionary, quantile, table_of_published_mutations, virus_name):
    # iteration through concentration folders
    for idx, (concentration, color) in enumerate(zip(concentrations, color_list)):


        sample_list = virus_dictionary[concentration]
        if not sample_list:
            continue
        mutations = Mutaions_list_to_compare_published(sample_list, quantile[0])
        # Stelle sicher, dass mutations als Liste vorliegt
        mutations = list(mutations)  # Falls mutations als Tuple kommt, wandeln wir es in eine Liste um.
        # Ersetze 'fsX' durch 'frameshift' in beiden Listen
        mutations[0] = [mutation.replace('fsX', 'frameshift') for mutation in mutations[0]]
        mutations[1] = [mutation.replace('fsX', 'frameshift') for mutation in mutations[1]]
        # Datenblätter laden
        df_tk = pd.read_excel(table_of_published_mutations, sheet_name='HSV-1 TK')
        df_pol = pd.read_excel(table_of_published_mutations, sheet_name='HSV-1 Pol')

        # Spalten 'AA change' extrahieren
        aa_tk = df_tk['AA change'].dropna().unique()  # Alle eindeutigen Mutationen in 'HSV-1 TK'
        aa_pol = df_pol['AA change'].dropna().unique()  # Alle eindeutigen Mutationen in 'HSV-1 Pol'

        # Erstelle die neue Tabelle für UL23 (mutations[0])
        ul23_mutation_list = mutations[0]  # UL23-Mutationen
        ul23_status_list = []

        # Abgleich der Mutationen und Festlegung des Status für UL23
        for mutation in ul23_mutation_list:
            if mutation in aa_tk or mutation in aa_pol:
                ul23_status_list.append('yes')
            else:
                ul23_status_list.append('no')

        # Erstelle DataFrame für das Output für UL23
        ul23_output_df = pd.DataFrame({
            'mutation': ul23_mutation_list,
            'already published?': ul23_status_list
        })
        ul23_output_df = ul23_output_df.drop_duplicates(subset=['mutation'])
        # Erstelle die Tabelle für UL30 (mutations[1])
        ul30_mutation_list = mutations[1]  # UL30-Mutationen
        ul30_status_list = []

        # Abgleich der Mutationen und Festlegung des Status für UL30
        for mutation in ul30_mutation_list:
            if mutation in aa_tk or mutation in aa_pol:
                ul30_status_list.append('yes')
            else:
                ul30_status_list.append('no')

        # Erstelle DataFrame für das Output für UL30
        ul30_output_df = pd.DataFrame({
            'mutation': ul30_mutation_list,
            'already published?': ul30_status_list
        })
        ul30_output_df = ul30_output_df.drop_duplicates(subset=['mutation'])
        # Generiere den Dateinamen mit virus_name, concentration und Protein (UL23 oder UL30)
        ul23_file_name = f"{virus_name}_{concentration}_UL23.xlsx"
        ul30_file_name = f"{virus_name}_{concentration}_UL30.xlsx"

        # Speichern der Tabellen
        output_dir = "output"  # Ersetze dies mit deinem gewünschten Verzeichnis
        ul23_output_path = os.path.join(output_dir, ul23_file_name)
        ul30_output_path = os.path.join(output_dir, ul30_file_name)

        # Speichern der UL23-Tabelle
        ul23_output_df.to_excel(ul23_output_path, index=False)

        # Speichern der UL30-Tabelle
        ul30_output_df.to_excel(ul30_output_path, index=False)


def compare_virus_keys(virus_dictionary: dict, output_path: str):
    """
    Compares the keys of all virus samples with the reference dictionary and saves results to .txt files,
    including protein and effect information.

    :param virus_dictionary: Dictionary containing reference and all sample dictionaries
    :param output_path: Path where the output .txt files will be saved
    """
    reference = virus_dictionary['reference']  # Reference dictionary
    reference_keys = set(reference.keys())  # Extract reference mutation keys
    all_sample_entries = []  # List to collect sample mutations

    # Collect all sample mutations with additional metadata
    for concentration, samples in virus_dictionary.items():
        if concentration == 'reference':
            continue  # Skip reference itself
        for sample in samples:  # Each concentration contains a list of sample dictionaries
            for mutation, data in sample.items():
                protein = data.get("protein", "Unknown")
                effect = data.get("effect", "Unknown")
                all_sample_entries.append((mutation, protein, effect))

    # Convert to DataFrame
    all_sample_df = pd.DataFrame(all_sample_entries, columns=["Mutation", "Protein", "Effect"])

    # Identify found and missing mutations
    all_sample_df["Status"] = all_sample_df["Mutation"].apply(
        lambda x: "Found in Reference" if x in reference_keys else "Missing from Reference"
    )

    # Separate into found and missing mutations
    found_df = all_sample_df[all_sample_df["Status"] == "Found in Reference"]
    missing_df = all_sample_df[all_sample_df["Status"] == "Missing from Reference"]

    # Save results
    found_df.to_csv(f"{output_path}/found_mutations.txt", sep="\t", index=False)
    missing_df.to_csv(f"{output_path}/missing_mutations.txt", sep="\t", index=False)

    print(f"Saved found mutations to {output_path}/found_mutations.txt")
    print(f"Saved missing mutations to {output_path}/missing_mutations.txt")


def Mutaions_list_to_compare_published(sample_list, threshold):
    """

    :param sample_list:
    :param threshold:
    :return:
    """

    UL23_mutations = []
    UL30_mutations = []

    for replicate_index, replicate in enumerate(sample_list):  # Enumerate for index tracking
        for mutation in replicate.values():
            # Use .get() to avoid KeyError if 'AF_diff' or 'protein' is missing
            if mutation.get('AF_diff', 0) <= threshold:  # Default to 0 if 'AF_diff' is missing
                continue
            if mutation.get('protein') == 'NONE':  # Skip if 'protein' is 'NONE'
                continue
            protein = mutation.get('protein')
            if mutation.get("protein") == "UL23":
                as_mutation = mutation.get("as mutation")  # Get the 'effect' value
                if mutation:  # Ensure 'effect' is not None or missing
                    UL23_mutations.append(as_mutation)
            if mutation.get("protein") == "UL30":
                as_mutation = mutation.get("as mutation")  # Get the 'effect' value
                if as_mutation:  # Ensure 'effect' is not None or missing
                    UL30_mutations.append(as_mutation)
    return UL23_mutations, UL30_mutations
