#!/usr/bin/env python3

"""
Here will be some info about this script in the future!
"""


# import libs
from os import listdir
from os.path import isfile, join, isdir

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import expon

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
    Creates a dictionary for all results of a particular virus isolate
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
                        return_quantil: bool, show_x_label: bool, quantil: tuple | None = None):
    """

    :param virus_dict:
    :param ax:
    :param concentration:
    :param color:
    :param return_quantil:
    :param plot_vline:
    :return:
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
               alpha=0.3,
               label=f'{concentration} Histogram')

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
                   label=f'95% Quantil: {quantil[0]:.2f} ± {quantil[1]:.2f}')

        ax.fill_betweenx(
            y=[0, ax.get_ylim()[1]],
            x1=quantil[0] - quantil[1],
            x2=quantil[0] + quantil[1],
            color='darkorange', alpha=0.2)

    # Format axis
    if show_x_label:
        ax.set_xlabel('Variant Frequency Difference Compared to Reference')
    ax.set_xlim([0, 1])
    ax.set_ylim(ymin=0)
    ax.set_ylabel('mean')

    # Customize the plot labels and legend
    ax.legend(frameon=False)

    return quantil





