#!/usr/bin/env python3

"""
Part of the analysis pipeline for the paper
"""


# import libs
import random
import re
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.colors import to_rgba
import pandas as pd
import seaborn as sns
from natsort import natsorted
from matplotlib.lines import Line2D
import matplotlib.patches as mpatches
from scipy.stats import lognorm, norm, gamma, weibull_min, expon, kstest


# own
from scripts import helper_functions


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

    for concentration in helper_functions.list_folder_names(virus_path):
        concentration_folder_path = f'{virus_path}/{concentration}'  # define the concentration path
        virus_dictionary[concentration] = {}  # ini list for virus dictionary
        # read in each of the files and compare to reference
        for file, file_name in zip(helper_functions.get_files(concentration_folder_path), helper_functions.get_files(concentration_folder_path, True)):
            rep_name = file_name.split('.')[0]
            sample = read_tabular(file, af_cutoff=cutoff, filter_as_effect=filter_as_effect, genbank=genbank, virus_name=virus_name)
            virus_dictionary[concentration][rep_name] = normalize_af_to_reference(reference=virus_dictionary['reference'], sample=sample)


    return virus_dictionary


def test_distributions(virus_dictionary: dict, virus_name: str):
    """
    Test different distributions for variants without selection pressure
    """
    # Extract AF_diff values from the dictionary
    af_diff_all_replicates, data_distribution_fits = [], pd.DataFrame()

    for rep in virus_dictionary['0_uM']:
        for mutation, details in virus_dictionary['0_uM'][rep].items():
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
                'Kolmogorov-Smirnov statistics': f'{ks_stat:.3e}',
                'Kolmogorov-Smirnov p-value': f'{ks_p:.3e}',
                'log_likelihood': f'{loglik:.3e}',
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
    pd.DataFrame(results).to_csv(f'output/supplement/{virus_name}_0µM_fitting.tabular', sep='\t')


def plot_variant_freq_per_genome(virus_dictionary: dict, color_def: list, virus_name: str, pdf_color: str = 'black', show_legend: bool = True):
    """
    calculate the quantile and plot cumulative frequencies
    """

    # Extract AF_diff values from the dictionary
    af_diff_all_replicates = []

    for rep in virus_dictionary['0_uM']:
        for mutation, details in virus_dictionary['0_uM'][rep].items():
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
            for mutation in virus_dictionary[concentration][replicate]:
                x_plot_2.append(x_value_counter)
                y_value = virus_dictionary[concentration][replicate][mutation]['AF_diff']
                y_values.append(y_value)
            rep_name = replicate[4:].replace('_', '.')
            x_value_labels.append(rep_name)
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
    helper_functions.set_size(1.5, 1.5)
    plt.savefig(f'output/seq_analysis/{virus_name}_cumulative_freq.pdf', bbox_inches='tight')
    plt.close(fig)

    # second plot: replicate scatter
    fig, ax = plt.subplots()
    sns.stripplot(x=x_plot_2, y=y_values, ax=ax, palette=color_list, edgecolor='k', hue=x_plot_2, linewidth=0.5,
                  legend=False, jitter=True, size=4)
    # custom legend
    if show_legend:
        custom_legend_labels = ['mock', '4 µM', '62 µM']
        custom_legend_colors = color_def
        concentration_handles = [
            Patch(color=color, label=label)
            for color, label in zip(custom_legend_colors, custom_legend_labels)
        ]
        quantile_handle = Line2D([0], [0], color=pdf_color, linestyle='--', linewidth=1, label='95 percentile')
        all_handles = concentration_handles + [quantile_handle]
        ax.legend(handles=all_handles, frameon=False, loc='upper left', ncol=4, bbox_to_anchor=(0, 1.2))
    # general formatting
    ax.set_xticks(list(set(x_plot_2)), x_value_labels, rotation=45, ha='right')
    ax.axhline(y=quantile, xmin=0, linestyle="--", color=pdf_color, linewidth=1)
    ax.text(
        ax.get_xlim()[1] + 0.05, quantile, f"{round(quantile, 2)}",
        va="center", ha="left")
    ax.set_ylim(bottom=0, top=1.05)
    ax.set_ylabel('Δ variant frequency')

    # generall settings
    sns.despine()
    helper_functions.set_size(x_value_counter / 5, 2)
    # Show the plot
    plt.savefig(f'output/seq_analysis/{virus_name}_freq_per_rep.pdf', bbox_inches='tight')
    plt.close(fig)

    return quantile


def get_mutations_over_qauntile(virus_dictionary:dict, virus_name: str, mutations_over_quantile_all:dict, quantile: float, only_as: bool = True):
    """
    get all mutations over quantile and add to dict
    """

    concentrations = ['0_uM', '4_uM', '62_uM']
    if not only_as:
        mutations_over_quantile_all[virus_name] = {}

    for concentration in concentrations:
        if not only_as:
            mutations_over_quantile_all[virus_name][concentration] = []
        for replicate in virus_dictionary[concentration]:
            if only_as:
                rep_identifier = f"{virus_name}_{concentration}_{replicate.replace('_', '.').replace('rep.', '')}"
                mutations_over_quantile_all[rep_identifier] = {}
            else:
                counts = 0

            for mutation, mutation_dict in virus_dictionary[concentration][replicate].items():
                if only_as:
                    if mutation_dict['AF_diff'] >= quantile and mutation_dict['as mutation'] != 'NONE':
                        # Reviewer 2 comment - print out specific mutations and their frequency
                        #if virus_name == 'F-Strain':
                        #    print(f"{mutation_dict['as mutation']}\t{mutation_dict['protein']}\t{mutation_dict['AF_diff']}\t{mutation_dict['AF'] - mutation_dict['AF_diff']}")
                        if mutation_dict['protein'] not in mutations_over_quantile_all[rep_identifier]:
                            mutations_over_quantile_all[rep_identifier][mutation_dict['protein']] = 1
                        else:
                            mutations_over_quantile_all[rep_identifier][mutation_dict['protein']] += 1
                else:
                    if mutation_dict['AF_diff'] >= quantile:
                        counts += 1
            if not only_as:
                mutations_over_quantile_all[virus_name][concentration].append(counts)

    return mutations_over_quantile_all


def plot_over_quantile_heatmap(mutations_over_quantile_all: dict, color_def: list, all_virus_names: list):
    """
    create heatmap with counts per gene over quantile threshold
    """
    over_quantile_matrix = pd.DataFrame(mutations_over_quantile_all).fillna(0).astype(int)
    over_quantile_matrix = over_quantile_matrix.loc[natsorted(over_quantile_matrix.index)]

    fig, ax = plt.subplots(figsize=(15, 10), nrows=2, height_ratios=[17, 1.5], sharex=True, gridspec_kw={'hspace': 0.01})

    # create the heatmap
    sns.heatmap(over_quantile_matrix, annot=False, fmt="d", cmap="Greys", ax=ax[0], cbar=False, linecolor='lightgrey', linewidths=0.5)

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
        ax[1].hlines(xmin=previous_x, xmax=i + 1, y=1, linewidth=12, color=color_dict[previous_concentration])
        previous_x = i
        previous_concentration = concentration

    # define which ticks to plot, their location and plot h lines
    x_ticks = []
    for i, (pos, name) in enumerate(zip(virus_switch_pos, all_virus_names)):
        if i + 1 != len(virus_switch_pos):
            ax[0].vlines(x=pos, ymin=0, ymax=len(over_quantile_matrix.columns), colors='black', linewidth=1)
            x_ticks.append(virus_switch_pos[i + 1] - (virus_switch_pos[i + 1] - pos) / 2 + 0.001)
            ax[1].hlines(xmin=pos,
                         xmax=virus_switch_pos[i + 1] + 1,
                         y=0,
                         linewidth=12,
                         color='slateblue' if name.endswith('_BAC') else 'black')
        else:
            ax[0].vlines(x=pos + 0.95, ymin=0, ymax=len(over_quantile_matrix.columns), colors='black', linewidth=1)
    # set ticks
    x_labels = []
    x_label_colors = []
    for name in all_virus_names:
        if name.endswith('_BAC'):
            x_labels.append(name.rstrip('_BAC').replace('_', ' '))
        else:
            x_labels.append(name.replace('_', ' '))
    # major ticks
    ax[1].set_xticks(x_ticks, minor=False)
    ax[1].set_xticklabels(x_labels, minor=False)
    # minor ticks
    ax[0].set_xticks(list(range(0,len(over_quantile_matrix.columns))), minor=True)
    ax[1].set_xticklabels([x.split('_')[-1] for x in over_quantile_matrix.columns], minor=True, rotation=90, ha='left')

    ax[1].tick_params(axis='x', which='major', pad=20)
    ax[0].tick_params(axis='x', which='both', length=0, bottom=False, top=False)
    ax[1].tick_params(axis='x', which='both', length=0, bottom=False, top=False)
    y_pos = np.arange(len(over_quantile_matrix.index))
    ax[0].set_yticks(y_pos)
    ax[0].set_yticklabels(over_quantile_matrix.index, va='top')
    ax[0].tick_params(axis='y', which='major', length=0)
    ax[1].set_yticks([])
    ax[1].set_ylim(bottom=-0.5, top=1.5)
    for xtick, color in zip(ax[1].get_xticklabels(), x_label_colors):
        xtick.set_color(color)
    ax[0].set_ylabel('HSV-1 genes')

    x_tick_legend = [
        Line2D([0], [0], color='slateblue', lw=4, label='BAC-derived'),
        Line2D([0], [0], color='black', lw=4, label='isolate-derived'),
    ]

    # create a custom legend
    cmap_legend = [
        Patch(facecolor=plt.cm.Greys(0), label='0', edgecolor='grey', linewidth=0.5),
        Patch(facecolor=plt.cm.Greys(0.33), label='1', edgecolor='grey', linewidth=0.5),
        Patch(facecolor=plt.cm.Greys(0.66), label='2', edgecolor='grey', linewidth=0.5),
        Patch(facecolor=plt.cm.Greys(0.99), label='3', edgecolor='grey', linewidth=0.5),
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
    plt.close()


def plot_mutations_over_quantile(counts_over_quantile_all: dict, color_def: list):
    fig, ax = plt.subplots(figsize=(8, 3))

    virus_names = list(counts_over_quantile_all.keys())
    concentrations = ['0_uM', '4_uM', '62_uM']
    data = []

    # Reorganize data for seaborn
    for virus in virus_names:
        for conc in concentrations:
            values = counts_over_quantile_all[virus].get(conc, [])
            for val in values:
                data.append({
                    'Virus': virus.replace('_BAC', '').replace('_', ' '),
                    'Concentration': conc.replace('0_uM', 'mock').replace('_', ' ').replace('u', 'µ'),
                    'MutationCount': val
                })

    df = pd.DataFrame(data)

    # calc statistics
    for virus in set(df['Virus']):
        df_temp = df[df['Virus'] == virus].drop(['Virus'], axis=1)
        df_temp['row'] = df_temp.groupby('Concentration').cumcount()
        df_temp = df_temp.pivot(index="row", columns="Concentration", values="MutationCount")
        multiple_comp, log = helper_functions.calc_statistics(df_temp)
        stat_file = f'output/statistics/{virus}_stats_over_quantile.txt'
        with open(stat_file, 'w') as f:
            print(log, file=f)

    # Create a color palette dictionary
    palette = {conc: color_def[i] for i, conc in enumerate([x.replace('0_uM', 'mock').replace('_', ' ').replace('u', 'µ') for x in concentrations])}

    # Violin plot
    sns.boxplot(
        data=df,
        x='Virus',
        y='MutationCount',
        hue='Concentration',
        palette=palette,
        showfliers=False,
        ax=ax
    )

    ax.set_ylabel("mutation counts over quantile")
    ax.set_xlabel("")
    ax.grid(True, axis='y', linestyle='--', alpha=0.5)

    # Legend outside plot
    ax.legend(title="concentration", frameon=False, bbox_to_anchor=(1.01, 1), loc='upper left')
    sns.despine()
    plt.tight_layout()
    plt.savefig('output/seq_analysis/mut_over_quantile.pdf')
    plt.close()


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
        if gene in ['UL23', 'UL30', 'RL1', 'RL2', 'RS1', 'UL10']:
            gene_coverage_parts = []
            for loc in locations:
                gene_coverage_parts.append(
                    coverage[(coverage['pos'] >= loc[0]) & (coverage['pos'] <= loc[1])]['coverage'].reset_index(drop=True)
                )
            if gene_coverage_parts:
                gene_coverage = pd.concat(gene_coverage_parts, ignore_index=True)
                x_positions = np.arange(1, len(gene_coverage) + 1)
                fig_cov, ax_cov = plt.subplots(figsize=(6, 2.5))
                ax_cov.plot(x_positions, gene_coverage.values, color='burlywood', linewidth=1)
                ax_cov.fill_between(x_positions, gene_coverage.values, color='burlywood', alpha=0.3)
                ax_cov.set_xlabel('position')
                ax_cov.set_ylabel('coverage')
                ax_cov.set_xlim(1, len(gene_coverage))
                ax_cov.set_yscale('log')
                ax_cov.set_ylim(bottom=1)
                sns.despine()
                plt.tight_layout()
                plt.savefig(f'output/seq_analysis/{virus_name}_{gene}_coverage.pdf')
                plt.close(fig_cov)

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
    ax.bar(x, mutations_per_gene.loc["normalized_syn"], 0.8, label='synonymous', color='gray')
    ax.bar(x, mutations_per_gene.loc["normalized_non_syn"], 0.8, bottom=mutations_per_gene.loc["normalized_syn"],
                  label='non-synonymous', color='skyblue')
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


def find_mutations_in_db(mut_dict:dict, threshold: float, virus_name: str, table_of_published_mutations: pd.DataFrame, output_dict: dict, analyse_parental: bool = True, replicate_identifier: str = None, concentration: str = None) -> dict:
    """

    Compare mutations with db

    :param mut_dict: mut dictionary to compare
    :param threshold: variant freq threshold
    :param virus_name: name of the virus
    :param table_of_published_mutations: db
    :param output_dict: output dictionary
    :param analyse_parental: analyse parental viruses
    :return: output_dict
    """


    for mutation, mutation_dict in mut_dict.items():
        if mutation_dict['AF_diff'] >= threshold and mutation_dict['as mutation'] != 'NONE' and mutation_dict['protein'] in ['UL23', 'UL30']:
            # sanitize mutation to match the db
            sanitize_mutation = mutation_dict['as mutation']
            if 'fsX' in sanitize_mutation:
                sanitize_mutation = sanitize_mutation.replace('fsX', 'fsx')
            # edge case for mutation that will not match in db because UL30 is 2 amino acids shorter than ref used in db
            if virus_name == 'FR_sensitive' and int(re.findall('\\d+', sanitize_mutation)[0]) > 664:
                sanitize_mutation = re.sub(r'\d+', lambda match: str(int(match.group()) + 2), sanitize_mutation)
            # create a new dict
            if sanitize_mutation not in output_dict[mutation_dict['protein']]:
                output_dict[mutation_dict['protein']][sanitize_mutation] = {'effect': mutation_dict['effect'], 'position': int(re.findall('\\d+', sanitize_mutation)[0]), 'unique viruses': set()}
            # check for published mutations and subset table
            if mutation_dict['protein'] == 'UL23':
                subset = table_of_published_mutations[(table_of_published_mutations['Gene'] == 'Thymidine Kinase') & (table_of_published_mutations['Drug'] == 'Aciclovir')]
            else:
                subset = table_of_published_mutations[(table_of_published_mutations['Gene'] == 'DNA Polymerase') & (table_of_published_mutations['Drug'] == 'Aciclovir')]

            if sanitize_mutation in list(subset['AA change']):
                output_dict[mutation_dict['protein']][sanitize_mutation]['resistance'] = subset[(subset['AA change'] == sanitize_mutation) & (subset['Drug'] == 'Aciclovir')]['Resistance'].iloc[0]
            else:
                output_dict[mutation_dict['protein']][sanitize_mutation]['resistance'] = None  ## not in db
            # check if mutation in parental virus
            output_dict[mutation_dict['protein']][sanitize_mutation]['unique viruses'].add(virus_name)

            if analyse_parental:
                if 'present_in_parental' not in output_dict[mutation_dict['protein']][sanitize_mutation]:
                    output_dict[mutation_dict['protein']][sanitize_mutation]['present_in_parental'] = []
                output_dict[mutation_dict['protein']][sanitize_mutation]['present_in_parental'].append(
                    (
                        True if mutation_dict['AF_diff'] != mutation_dict['AF'] else False,
                        (mutation_dict['AF'], mutation_dict['AF_diff']),
                        virus_name, replicate_identifier, concentration
                    )
                )

    return output_dict


def adjust_array_min_distance(values: list, min_distance: float, max_iterations: int = 1000, tolerance: float = 1e-6) -> list:
    """
    Adjust values in a 1D array to maintain a minimum distance while staying close to their original values. The values are adjusted
    with a maximum number of iterations. For each iteration the current index and the previous index are comapred. If they do not satisfy the
    min distance, then the missing diff is added to the current idx and substracted from the previous idx. The process is repeated
    until the adjustment is sufficient or max iterations are reached.

    :param values: (list or array)
    :param min_distance: The required minimum distance between values.
    :param max_iterations: Maximum number of iterations for convergence.
    :param tolerance: Convergence threshold for adjustments.

    :return: Adjusted values ensuring the minimum distance and minimal deviation.
    """
    values = np.array(values, dtype=float)
    n = len(values)

    # Sort indices to process values in their original order
    sorted_indices = np.argsort(values)
    original_values = values.copy()

    for _ in range(max_iterations):
        max_adjustment = 0
        # Ensure minimum distance by iterating through sorted values
        for i in range(1, n):
            idx1, idx2 = sorted_indices[i - 1], sorted_indices[i]
            if values[idx2] - values[idx1] < min_distance:
                # Calculate the midpoint for adjustment
                adjustment = (min_distance - (values[idx2] - values[idx1])) / 2

                # Adjust values to separate while minimizing deviation
                values[idx1] -= adjustment
                values[idx2] += adjustment

                # Clip adjustments to prevent large deviations from original values
                values[idx1] = max(values[idx1], original_values[idx1] - adjustment)
                values[idx2] = min(values[idx2], original_values[idx2] + adjustment)

                max_adjustment = max(max_adjustment, adjustment)

        # Check for convergence
        if max_adjustment < tolerance:
            break

    return values.tolist()


def plot_ul23_ul30_mutations(UL23_UL30_over_quantile: dict, UL23_UL30_parental:dict):
    """
    Protein overview for viral TK and Pol

    :param UL23_UL30_over_quantile: mutations in all replicates that were selected.
    :param UL23_UL30_parental: mutations in the parental strain

    """
    color_dict = {
        'NON_SYN': 'lightsteelblue',
        'FRAMESHIFT': 'darkgoldenrod',
        'OTHER': 'black'
    }

    resistance_dict = {
        'Resistant': 'o',
        'Sensitive': 'v',
        'not published': 's'
    }

    for gene, length in zip(['UL23', 'UL30'], [376, 1235]):
        for mut in UL23_UL30_over_quantile[gene]:
            UL23_UL30_over_quantile[gene][mut]['unique viruses'] = len(
                UL23_UL30_over_quantile[gene][mut]['unique viruses'])
        for mut in UL23_UL30_parental[gene]:
            UL23_UL30_parental[gene][mut]['unique viruses'] = -len(UL23_UL30_parental[gene][mut]['unique viruses'])

        colors = []
        markers = []
        x_values = []
        y_values = []
        x_values_jittered = []

        for mut_dict in [UL23_UL30_over_quantile[gene], UL23_UL30_parental[gene]]:
            x_values_jittered_temp = []
            for mut in mut_dict:
                colors.append(
                    color_dict[mut_dict[mut]['effect']] if mut_dict[mut]['effect'] in color_dict else color_dict[
                        'OTHER'])
                markers.append(
                    resistance_dict[mut_dict[mut]['resistance']] if mut_dict[mut]['resistance'] in resistance_dict else
                    resistance_dict['not published'])
                x_values.append(mut_dict[mut]['position'])
                y_values.append(mut_dict[mut]['unique viruses'])
                x_values_jittered_temp.append(mut_dict[mut]['position'])
            x_values_jittered = x_values_jittered + adjust_array_min_distance(x_values_jittered_temp, length / 10)

        plt.figure(figsize=(14, 4))

        for y, x, x_j, m, c, in zip(y_values, x_values, x_values_jittered, markers, colors):
            if y > 0:
                plt.plot([x, x], [0, 0.33], color=c)
                plt.plot([x, x_j], [0.33, 0.66], color=c)
                plt.plot([x_j, x_j], [0.66, y], color=c)
            else:
                plt.plot([x, x], [0, -0.33], color=c)
                plt.plot([x, x_j], [-0.33, -0.66], color=c)
                plt.plot([x_j, x_j], [-0.66, y], color=c)

            plt.scatter(x_j, y, color=c, marker=m, s=50, edgecolors='black', zorder=100)

        # add mutation text
        for idx, mut in enumerate(UL23_UL30_over_quantile[gene]):
            plt.text(x_values_jittered[idx], UL23_UL30_over_quantile[gene][mut]['unique viruses'] + 0.4, mut,
                     ha='center', rotation=90)

        # format genome view
        plt.ylim(bottom=-6.5, top=6.5)
        plt.yticks(np.arange(-6, 7), [str(abs(tick)) for tick in np.arange(-6, 7)])
        plt.hlines(0, 0, length, color='black')
        plt.vlines(0, 0.1, -0.1, color='black')
        plt.vlines(length, 0.1, -0.1, color='black')

        # legend
        color_legend_elements = [
            Line2D([0], [0], color=color_dict[label], lw=2, label=label.lower().replace('_', '-'))
            for label in color_dict
        ]
        marker_legend_elements = [
            Line2D([0], [0], color='black', marker=resistance_dict[label], linestyle='None', markersize=6, label=label)
            for label in resistance_dict
        ]
        legend = color_legend_elements + marker_legend_elements
        plt.legend(handles=legend, loc="lower left", ncol=2, bbox_to_anchor=(0, 0.8), frameon=False)

        # control axes
        plt.xlabel('amino acid position')
        plt.ylabel('n viruses')
        sns.despine(bottom=True)
        plt.tight_layout()
        plt.savefig(f'output/seq_analysis/{gene}_mutations.pdf')
        plt.close()


def plot_ul23_ul30_enrichment(UL23_UL30_over_quantile: dict):
    """
    :param UL23_UL30_over_quantile: dictionary with enriched mutations
    linked scatter plot for mutation enrichment compared to parental
    """
    x_values, x_labels, current_x_value = [], [], 0

    fig, ax = plt.subplots(figsize=(15, 3.5))
    with open('output/seq_analysis/UL23_UL30_mutation_enrichment.tabular', 'w') as f:
        print('gene\tmutation\tpreviously published resistance\tvirus\tparental_frequency\tconcentration\treplicate\tdetected_frequency', file=f)
        for gene in UL23_UL30_over_quantile:
            for mut in UL23_UL30_over_quantile[gene]:
                x_labels.append(f'{gene} ({mut})')
                current_x_value += 2
                x_values.append(current_x_value)
                previous_strains = set()

                for rep in UL23_UL30_over_quantile[gene][mut]['present_in_parental']:
                    if rep[1][0] >= rep[1][1]:
                        y_value = rep[1][0] - rep[1][1]
                    else:
                        y_value = rep[1][0] + rep[1][1]

                    y_value = y_value * 100
                    y_value_2 = rep[1][0] * 100
                    print(f"{gene}\t{mut}\t{UL23_UL30_over_quantile[gene][mut]['resistance']}\t{rep[2]}\t{y_value}\t{rep[4]}\t{rep[3]}\t{y_value_2}", file=f)
                    if y_value == 0:
                        y_value = 0.01
                        if rep[2] not in previous_strains:
                            y_value = 0.01 + 0.01 * len(previous_strains)

                    ax.scatter(current_x_value - 0.75, y_value, c='mediumblue' if y_value > 0.03 else 'grey', marker='s',
                               edgecolors='black', s=50)
                    ax.scatter(current_x_value + 0.75, y_value_2, c='lightsteelblue', marker='o', edgecolors='black', s=50)
                    ax.plot([current_x_value - 0.75, current_x_value + 0.75], [y_value, y_value_2], c='black', zorder=-1,
                            linewidth=0.5, linestyle='dashed')

                    previous_strains.add(rep[2])

    ax.text(current_x_value, 0.05, s='detection limit')

    ax.set_xticks(x_values)
    ax.set_xticklabels(x_labels, rotation=45, ha='right')
    ax.axhline(0.04, color='black', linestyle='--', linewidth=0.5)

    # legend
    color_legend_elements = [
        Line2D([0], [0], color=color, label=label, linestyle='', markersize=8, marker=marker, markeredgecolor='black')
        for label, color, marker in zip(
            ['parental (detected)', 'parental (not detected)', 'selected'],
            ['mediumblue', 'grey', 'lightsteelblue'],
            ['s', 's', 'o']
        )
    ]
    plt.legend(handles=color_legend_elements, loc="center", ncols=3, bbox_to_anchor=(0.5, 1.1), frameon=False)

    ax.set_yscale('log')
    plt.ylabel('variant frequency (%)')
    fig.tight_layout()
    sns.despine()
    plt.savefig(f'output/seq_analysis/UL23_UL30_mutation_enrichment.pdf')
    plt.close()


def analyse_patterns(virus_name: str, virus_dictionary: dict) -> dict:
    """
    :param virus_name: virus name
    :param virus_dictionary: virus dictionary

    :return: mutation_patterns
    """

    mutation_patterns = {}
    for mut_type in ['INS', 'DEL', 'SNP', 'random positions']:
        mutation_patterns[mut_type] = {
            'total': 0,
            'homopolymer_len': [],
            'homopolymer_type': [],
            'flanking_homopolymer_len': [],
            'flanking_homopolymer_type': [],
            'dinucleotide_repeats_len': [],
            'dinucleotide_repeats_type': [],
            'trinucleotide_repeats_len': [],
            'trinucleotide_repeats_type': [],
            'quadronucleotide_repeats_len': [],
            'quadronucleotide_repeats_type': [],
            'gc': [],
            'delta_g': []
        }

    fasta_seq = helper_functions.read_fasta(f'data/sequencing_results/reference/genbank/{virus_name}.fasta')[1]

    # sample random position reproducible over the genome and test
    # analogous to actual mutations
    random.seed(42 + len(virus_name))  # reproducible random seed
    random_positions = random.sample(range(0, len(fasta_seq) + 1), 500)
    for position in random_positions:
        if fasta_seq[position] == 'N':
            continue
        mutation_patterns['random positions']['total'] += 1
        # check different patterns
        helper_functions.check_seq_patterns(mutation_patterns['random positions'], fasta_seq, position)

    # check the actual positions
    for mutation, mutation_data in virus_dictionary['reference'].items():
        mutation_patterns[mutation_data['type']]['total'] += 1
        position = int(mutation_data['pos']) - 1  # convert to zero based
        # for INDELs check the following nucleotide and not the actual position because:
        # T_100_TA means an insertion of A after the T at position 100 and TA_100_T means the deletion
        # of the A after position 100
        if mutation_data['type'] in ['INS', 'DEL']:
            position = position + 1
        # check different patterns
        helper_functions.check_seq_patterns(mutation_patterns[mutation_data['type']], fasta_seq, position)

    return mutation_patterns


def plot_seq_patterns(mutation_patterns_all: dict):
    """
    Plot detected mutation patterns

    :param mutation_patterns_all: dict with mutation patterns
    """
    for pattern in ['homopolymer_len', 'flanking_homopolymer_len', 'dinucleotide_repeats_len', 'trinucleotide_repeats_len', 'quadronucleotide_repeats_len', 'gc', 'delta_g']:
        main_y_values = []
        additional_y_values = []
        mutation_types = []

        for virus in mutation_patterns_all:
            for mutation_type in mutation_patterns_all[virus]:
                additional_data = None
                if pattern in ['gc', 'delta_g']:
                    data = sum(mutation_patterns_all[virus][mutation_type][pattern]) / mutation_patterns_all[virus][mutation_type]['total']
                else:
                    additional_data = sum(mutation_patterns_all[virus][mutation_type][pattern]) / len(mutation_patterns_all[virus][mutation_type][pattern]) if len(mutation_patterns_all[virus][mutation_type][pattern]) > 0 else None
                    data = len(mutation_patterns_all[virus][mutation_type][pattern]) / mutation_patterns_all[virus][mutation_type]['total'] * 100
                main_y_values.append(data)
                additional_y_values.append(additional_data)
                mutation_types.append(mutation_type)

        for y_values, length in zip([main_y_values, additional_y_values], [False, True]):
            if y_values[0] is None:
                continue
            # calc statistics
            multiple_comp, log = helper_functions.calc_statistics(y_values, mutation_types)

            fig, ax = plt.subplots(figsize=(3, 4))

            sns.stripplot(x=mutation_types,
                          y=y_values,
                          edgecolor='black',
                          color='grey',
                          ax=ax,
                          linewidth=0.5,
                          size=6)
            sns.boxplot(showmeans=True,
                        meanline=True,
                        meanprops={'color': 'k', 'ls': '-', 'lw': 2},
                        medianprops={'visible': False},
                        whiskerprops={'visible': False},
                        zorder=10,
                        x=mutation_types,
                        y=y_values,
                        showfliers=False,
                        showbox=False,
                        showcaps=False,
                        ax=ax)
            plt.ylabel('%')
            if pattern == 'delta_g':
                plt.ylim(-2000, 0)
                plt.ylabel(r'$kg·m^{2}·s^{−2}$')
            elif pattern == 'gc':
                plt.ylim(50, 100)
            elif length:
                plt.ylim(0, 10)
                plt.ylabel('average number of repeats')
            elif pattern == 'homopolymer_len':
                plt.ylim(0, 100)
            else:
                plt.ylim(0, 40)
            plt.xticks(rotation=45, ha='right')

            title = pattern.replace('_len', '').replace('_', ' ') if not length else pattern.replace('_len',' length').replace('_',' ')
            plt.tight_layout()
            sns.despine()
            plt.savefig(f'output/supplement/{title}.pdf')
            plt.close()

            # export stats
            with open(f'output/statistics/{title}.txt', 'w') as f:
                print(log, file=f)


def plot_mutation_types_per_virus(mutation_patterns_all: dict):
    """
    Plot the distribution of mutation types per virus.
    :param mutation_patterns_all: dict with mutation patterns
    """
    plt.figure(figsize=(3, 5))

    legend = []
    bar_positions = []
    virus_labels = []

    for idx, virus in enumerate(mutation_patterns_all):
        y_value = 0
        total_number = mutation_patterns_all[virus]['INS']['total'] + mutation_patterns_all[virus]['DEL']['total'] + \
                       mutation_patterns_all[virus]['SNP']['total']
        for mutation_type, color in zip(['INS', 'DEL', 'SNP'], ['grey', 'steelblue', 'peru']):
            # for the first virus create the legend
            if virus == list(mutation_patterns_all.keys())[0]:
                legend.append(mpatches.Patch(color=color, label=mutation_type))
            new_y_value = mutation_patterns_all[virus][mutation_type]['total'] / total_number * 100
            virus_sanitized = virus.replace('_BAC', ' (BAC)').replace('_', ' ')
            plt.bar(virus_sanitized, new_y_value, bottom=y_value, color=color, edgecolor='black')
            y_value += new_y_value

        bar_positions.append(idx)
        virus_labels.append(virus_sanitized)

        # add total number
        plt.text(idx, 50, f'n={total_number}', va='center', ha='center', color='white', rotation=90)

    plt.legend(handles=legend, bbox_to_anchor=(0, 1.3), loc='upper left', frameon=False, ncol=1)
    sns.despine()

    plt.ylabel('%')
    plt.xticks(bar_positions, virus_labels, rotation=45, ha='right')
    plt.tight_layout()
    plt.savefig('output/supplement/detected_mutation_types.pdf')
    plt.close()
