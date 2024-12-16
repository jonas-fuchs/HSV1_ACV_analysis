#!/usr/bin/env python3

"""
Here will be some info about this script in the future!
"""


# import libs
import os
from os import listdir
from os.path import isfile, join, isdir
import numpy as np
from scipy.stats import expon
import matplotlib.pyplot as plt
import matplotlib.colors
import pandas as pd
import seaborn as sns
from natsort import natsort_keygen


def get_files(mypath: str) -> list:
    """
    list alignment files
    :rtype: object
    """
    return sorted([f"{mypath}/{f}" for f in listdir(mypath) if isfile(join(mypath, f))])


def list_folder_names(folder):
    """
    list all subfolders
    """
    return [name for name in listdir(folder) if isdir(join(folder, name))]


def read_tabular(data_path: str, af_cutoff: float, filter_as_effect: bool) -> dict:
    """
    reads in tabular files from BAMdash
    :param data_path: path to tabular file
    :param af_cutoff: cutoff for variant frequency
    :param filter_as_effect: filter for variants that have an as effect
    :return: mutations for each replicate as dictionary
    """

    replacements = {"YP_009137140.1": "US5", "TK": "UL23", "MCP": "UL13", "YP_009137090.1": "UL16"}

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
                data_dict[mutation] = {}
            # write to nested dictionary and convert af to float
            for key_value, line_value in zip(key_values[3:], line_values[3:]):
                if key_value == 'AF':
                    line_value = float(line_value.replace(',', '.'))
                    data_dict[mutation]['AF_diff'] = line_value

                data_dict[mutation][key_value] = line_value

                if key_value == 'protein':
                    if line_value in replacements.keys():
                        data_dict[mutation][key_value] = replacements[line_value]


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

    # check if a reference mutation is not present in sample
    for ref_mutation in reference.keys():
        if ref_mutation not in sample.keys():
            sample[ref_mutation] = reference[ref_mutation]
            sample[ref_mutation]['AF'] = 0

    return sample


def create_virus_dictionary(virus_path: str, reference_path: str, cutoff: float, filter_as_effect: bool) -> dict:
    """
    creates a dictionary containing reference and all replicates for all concentration

    :param virus_path: folder for virus
    :param reference_path: path for reference.tabular
    :param cutoff: calling cutoff
    :param filter_as_effect: filter for variants that have an as effect

    :return: virus dictionary
    """

    virus_dictionary = {}
    virus_dictionary['reference'] = read_tabular(reference_path, af_cutoff=cutoff, filter_as_effect=filter_as_effect)  # add reference file to dict

    for concentration in list_folder_names(virus_path):
        concentration_folder_path = f'{virus_path}/{concentration}'  # define the concentration path
        virus_dictionary[concentration] = []  # ini list for virus dictionary
        # read in each of the files and compare to reference
        for file in get_files(concentration_folder_path):
            sample = read_tabular(file, af_cutoff=cutoff, filter_as_effect=filter_as_effect)
            virus_dictionary[concentration].append(
                normalize_af_to_reference(reference=virus_dictionary['reference'],
                                               sample=sample)
            )

    return virus_dictionary


def plot_counts_per_rep(sample_list: dict, ax: plt.axes, concentration: str, color: str, bin_size: float,
                        return_quantil: bool, quantil: tuple | None = None):
    """
    calculation for histograms and pdf plots

    :param sample_list:
    :param ax:
    :param concentration:
    :param color:
    :param bin_size:
    :param return_quantil:
    :param quantil:
    :return: quantil
    """

    def calculate_pdf(all_counts, bins):
        # Initialize a list to store PDFs for each replicate
        pdfs, quantiles = [], []
        # Calculate PDF
        for count_data in all_counts:
            data = [[x] * count_data[i] for i, x in enumerate(bins[:-1]) if count_data[i] > 0]
            data = [item for row in data for item in row]  # Flatten the list
            # Calculate the PDF based on the bin edges (bins[:-1])
            pdfs.append(
                expon.pdf(bins[:-1], loc=0, scale=np.mean(data))
            )
            # calculate 95% quantile
            quantiles.append(expon.ppf(0.95, loc=0, scale=np.mean(data)))
        # Convert to numpy array
        pdfs, quantiles = np.array(pdfs), np.array(quantiles)

        # Calculate the mean and standard deviation of the PDFs
        pdf_mean, pdf_std = pdfs.mean(axis=0), pdfs.std(axis=0)

        return (pdf_mean, pdf_std), (quantiles.mean(axis=0), quantiles.std(axis=0))


    # argument check
    if return_quantil and quantil is not None:
        raise ValueError('only use return_quantil or plot_vline')

    if concentration not in ['0_uM', '4_uM', '62_uM']:
        raise ValueError('concentration must be 0_uM, 4_uM or 62_uM')
    else:
        # Beautify concentration name for the legend
        concentration = concentration.replace('_', ' ')
        concentration = concentration.replace('u', 'µ')

    # arrange bins and open empty all_counts list
    bins = np.arange(0, 1.01, bin_size)
    all_counts = []

    # Collect all counts and calculate cumulative counts
    for dict_idx, entry in enumerate(sample_list):
        if not entry:  # skip empty dict
            continue
        af_diff = []
        for mutation, details in entry.items():
            af_diff.append(details["AF_diff"])
        counts = np.histogram(af_diff, bins=np.arange(0, 1.01, bin_size))
        all_counts.append(counts[0])

    all_counts = np.array(all_counts)  # Convert to array for easier manipulation

    # Plot histogram for counts (mean)
    ax.hist(bins[:-1], bins, weights=all_counts.mean(axis=0), histtype='bar', density=False, color=color,
               alpha=0.6,
               label=f'{concentration} histogram')

    # plot curve and/or quantil
    if return_quantil or quantil is not None:
        if return_quantil:
            pdf, quantil = calculate_pdf(all_counts, bins)
            ax.plot(bins[:-1], pdf[0], linestyle='-', linewidth=0.5, color=color,
                       label="mean pdf")  # PDF aligned with histogram bins

            ax.fill_between(bins[:-1], pdf[0] - pdf[1], pdf[0] + pdf[1], color=color,
                               alpha=0.1)  # Shade the std dev area
        # plot quantile and stdv
        ax.axvline(x=np.mean(quantil[0]), color='darkorange', linestyle='-', linewidth=0.9,
                   label=f'95% percentile: {quantil[0]:.2f} ± {quantil[1]:.2f}')

        ax.fill_betweenx(
            y=[0, ax.get_ylim()[1]],
            x1=quantil[0] - quantil[1],
            x2=quantil[0] + quantil[1],
            color='darkorange', alpha=0.2)

    # Format axis
    ax.set_xlabel('Variant Frequency Difference Compared to Reference')
    ax.set_xlim([0, 1])
    ax.set_ylim(ymin=0)
    ax.set_ylabel('mean')

    # Customize the plot labels and legend
    ax.legend(frameon=False)

    return quantil


def plot_scatter(sample_list: dict, ax: plt.axes, color: str, quantil: tuple):
    """
    scatter plot to compare replicates

    :param sample_list:
    :param ax:
    :param color:
    :param quantil:
    :return:
    """

    af_diff_values_by_group = []

    # skip empty dict
    for entry in sample_list:
        if not entry:
            continue

        af_diff = []
        # collect values for each mutation
        for mutation, details in entry.items():
            af_diff.append(details["AF_diff"])
        af_diff_values_by_group.append(af_diff)

    transparent_color = matplotlib.colors.to_rgba(color, 0.7)
    # Stripplot
    group = 1
    for af_group in af_diff_values_by_group:
        sns.stripplot(
            y=af_group,
            x=group,
            color=transparent_color,
            size=1.5,
            jitter=True,  # no overlays
            ax=ax,
        )
        group += 1
    # Format axis
    ax.set_xlabel('replicate')
    ax.set_ylabel('variant frequency')

    xmax=len(af_diff_values_by_group)
    ax.set_xticks(np.arange(len(af_diff_values_by_group)))
    ax.set_xticklabels(list(np.arange(len(af_diff_values_by_group))+1))
    ax.set_ylim(0, 1)
    ax.axhline(y=quantil[0], xmin=0, xmax=xmax, linestyle="--", color="darkorange", alpha=0.6, linewidth=1)
    ax.text(
        xmax + 1,  # Position text in the middle of the x-axis range
        quantil[0] - 0.02,  # Slightly above the line (adjust as needed)
        "95% percentile",  # Text to display
        color="black",
        fontsize=7,  # Match the font size of the plot
        ha="center",  # Horizontally centered
        va="bottom",  # Vertical alignment at the bottom of the text
        fontweight="bold"
    )


# bar chart for mean mutations per gene over replicates
def mean_mutations_per_gene(sample_list: dict, concentration: str, threshold: float):
    """

    :param sample_list:
    :param concentration:
    :param threshold:
    :return:
    """


    filtered_mutations = {}

    # Process each mutation in the sample list
    for replicate in sample_list:
        for mutation in replicate.values():
            # Use .get() to avoid KeyError if 'AF_diff' is missing
            if mutation.get('AF_diff', 0) <= threshold:  # Default to 0 if 'AF_diff' is missing
                continue
            if mutation.get('protein') == 'NONE':  # Avoid KeyError if 'protein' is missing
                continue
            protein = mutation.get('protein')
            if protein:  # Proceed only if 'protein' is not None
                if protein not in filtered_mutations:
                    filtered_mutations[protein] = 1
                else:
                    filtered_mutations[protein] += 1

    # Normalize the filtered mutations after all mutations have been processed
    if filtered_mutations:
        total_counts = sum(filtered_mutations.values())
        filtered_mutations = {protein: count / total_counts for protein, count in filtered_mutations.items()}

    # Convert the filtered mutations to a DataFrame for the current concentration
    df = pd.DataFrame(filtered_mutations.items(), columns=['Protein', 'Normalized Count'])
    df['concentration'] = concentration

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


def analyse_and_plot_passage_1_per_virus(virus_path, cutoff):
    """
    Analyses passage 1 per virus
    :param virus_path: path to virus subfolder
    :param cutoff: variant freq cutoff
    """

    virus_name = os.path.basename(os.path.normpath(virus_path))
    reference_path = f"data/references/{virus_name}.tabular"

    # Global settings for fonts
    plt.rcParams.update({
        'font.family': 'Arial',  # Set font to Arial
        'font.size': 10,  # Set font size to 10
        'axes.titlesize': 10,  # Title font size
        'axes.labelsize': 10,  # Axes label font size
        'xtick.labelsize': 10,  # X-tick label size
        'ytick.labelsize': 10,  # Y-tick label size
        'legend.fontsize': 10,  # Legend font size
    })

    # define colors and concentrations
    color_list = ['#808080', '#FF0080', '#55AAAA']
    concentrations = ['0_uM', '4_uM', '62_uM']

    print(f'Analysing passage 1 of {virus_name}')

    # read files
    virus_dictionary = create_virus_dictionary(
        virus_path=virus_path,
        reference_path=reference_path,
        cutoff=cutoff,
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

    # generate plot for histogram
    fig, axes = plt.subplots(nrows=number_of_subplots, ncols=2, width_ratios=[9, 1])

    # iteration through concentration folders
    for idx, (concentration, color) in enumerate(zip(concentrations, color_list)):

        ax_counts = axes[idx, 0]  # left: Histogram
        ax_violin = axes[idx, 1]  # right: Violinplot

        sample_list = virus_dictionary[concentration]
        if not sample_list:
            continue

        # Histogramm
        quantil = plot_counts_per_rep(
            sample_list=sample_list,
            ax=ax_counts,
            concentration=concentration,
            color=color,
            bin_size=0.02,
            return_quantil=True if concentration == '0_uM' else False,
            quantil=quantil if concentration != '0_uM' else None,
        )

        # Violinplot
        plot_scatter(sample_list=sample_list, ax=ax_violin, color=color, quantil=quantil)
        # Format concentration name (replace underscores and u)
        formatted_concentration = concentration.replace('_', ' ').replace('u', 'µ')
        ax_counts.set_title(f"{formatted_concentration} ", loc="left", fontweight="bold", fontsize=14)

    # no frame
    sns.despine()
    fig.set_size_inches(18, 5*number_of_subplots)
    plt.savefig(f'output/{virus_name}_freq_histo.pdf')


    # Analyse and plot counts per gene
    print(f'\t- Analysing counts per gene')
    # Mutations per gene plot
    df_list = []

    # iteration through concentration folders
    for idx, (concentration, color) in enumerate(zip(concentrations, color_list)):
        sample_list = virus_dictionary.get(concentration, [])
        if not sample_list:
            continue
        # generate a df with gene and mean counts per gene and replicate
        df_list.append(mean_mutations_per_gene(sample_list=sample_list,
                                                    concentration=concentration,
                                                    threshold=quantil[0])
                       )
    final_df = pd.concat(df_list)
    # sorts via gene and adds color information to df
    df_sorted = sort_and_map_colors(df=final_df, color_list=color_list, concentration_column="concentration")
    # plot dependend from gene numbers
    plt.figure(figsize=(8, 0.4 * len(df_sorted)))
    # order of bars always 0,4,62
    hue_order = ["0_uM", "4_uM", "62_uM"]

    # Create a dictionary to map 'concentration' to colors
    color_dict = {concentration: color for concentration, color in
                  zip(df_sorted['concentration'].unique(), df_sorted['color'].unique())}

    # Create the barplot with hue order changed and correct color mapping
    sns.barplot(
        data=df_sorted,
        x='Normalized Count',
        y='Protein',
        palette=color_dict,  # Use the color dictionary for correct mapping
        hue='concentration',
        hue_order=hue_order,  # Change the order of hues per protein
        alpha=0.7
    )
    plt.xlabel('mean counts of mutations per replicate over 95th percentile')
    plt.ylabel("gene")

    handles, labels = plt.gca().get_legend_handles_labels()
    labels = [x.replace('_', ' ') for x in labels]
    labels = [x.replace('u', 'µ') for x in labels]
    plt.legend(framealpha=0.7, loc="lower right", frameon=False, handles=handles, labels=labels)

    plt.tight_layout()
    sns.despine()
    plt.savefig(f'output/{virus_name}_counts_per_gene.pdf')

