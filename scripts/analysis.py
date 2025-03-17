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

    replacements = {"YP_009137073.1": "RL1", "YP_009137074.1": "RL2", "YP_009137075.1": "UL1", "YP_009137076.1": "UL2", "YP_009137077.1": "UL3",
                    "YP_009137078.1": "UL4", "YP_009137079.1": "UL5", "YP_009137080.1": "UL6", "YP_009137081.1": "UL7", "YP_009137082.1": "UL8",
                    "YP_009137083.1": "UL9", "YP_009137084.1": "UL10", "YP_009137085.1": "UL11", "YP_009137086.1": "UL12", "YP_009137087.1": "UL13",
                    "YP_009137088.1": "UL14", "YP_009137089.1": "UL15", "YP_009137090.1": "UL16", "YP_009137091.1": "UL17", "YP_009137092.1": "UL18",
                    "YP_009137093.1": "UL19", "YP_009137094.1": "UL20", "YP_009137095.1": "UL21", "YP_009137096.1": "UL22", "YP_009137097.1": "UL23",
                    "YP_009137098.1": "UL24", "YP_009137099.1": "UL25", "YP_009137100.1": "UL26", "YP_009137101.1": "UL26.5", "YP_009137102.1": "UL27",
                    "YP_009137103.1": "UL28", "YP_009137104.1": "UL29", "YP_009137105.1": "UL30", "YP_009137106.1": "UL31", "YP_009137107.1": "UL32",
                    "YP_009137108.1": "UL33", "YP_009137109.1": "UL34", "YP_009137110.1": "UL35", "YP_009137111.1": "UL36", "YP_009137111.1": "UL37",
                    "YP_009137113.1": "UL38", "YP_009137114.1": "UL39", "YP_009137115.1": "UL40", "YP_009137116.1": "UL41", "YP_009137117.1": "UL42",
                    "YP_009137118.1": "UL43", "YP_009137119.1": "UL44", "YP_009137120.1": "UL45", "YP_009137121.1": "UL46", "YP_009137122.1": "UL47",
                    "YP_009137123.1": "UL48", "YP_009137124.1": "UL49", "YP_009137125.1": "UL49A", "YP_009137126.1": "UL50", "YP_009137127.1": "UL51",
                    "YP_009137128.1": "UL52", "YP_009137129.1": "UL53", "YP_009137130.1": "UL54", "YP_009137131.1": "UL55", "YP_009137132.1": "UL56",
                    "YP_009137135.1": "RS1", "YP_009137136.1": "US1", "YP_009137137.1": "US2", "YP_009137138.1": "US3", "YP_009137139.1": "US4",
                    "YP_009137140.1": "US5", "YP_009137141.1": "US6", "YP_009137142.1": "US7", "YP_009137143.1": "US8", "YP_009137144.1": "US8A",
                    "YP_009137145.1": "US9", "YP_009137146.1": "US10", "YP_009137147.1": "US11", "YP_009137148.1": "US12", "YP_009137149.1": "US13",
                    "YP_009137133.1": "RL2", "YP_009137089.1 | YP_009137091.1": "UL15|UL17", "YP_009137075.1 | YP_009137076.1": "UL1|UL2",
                    "YP_009137100.1 | YP_009137101.1": "UL26|UL26.5", "YP_009137089.1 | YP_009137090.1": "UL15|UL16"}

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
    #for ref_mutation in reference.keys():
    #    if ref_mutation not in sample.keys():
    #        sample[ref_mutation] = reference[ref_mutation]
    #        sample[ref_mutation]['AF'] = 0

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
        print(concentration_folder_path)
        virus_dictionary[concentration] = []  # ini list for virus dictionary
        # read in each of the files and compare to reference
        for file in get_files(concentration_folder_path):
            sample = read_tabular(file, af_cutoff=cutoff, filter_as_effect=filter_as_effect)
            virus_dictionary[concentration].append(
                #sample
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
               alpha=0.6, linewidth=2,

               label=f'{concentration} histogram')

    # plot curve and/or quantil
    if return_quantil or quantil is not None:
        if return_quantil:
            pdf, quantil = calculate_pdf(all_counts, bins)
            ax.plot(bins[:-1], pdf[0], linestyle='-', linewidth=1, color=color,
                       label="mean pdf")  # PDF aligned with histogram bins

            ax.fill_between(bins[:-1], pdf[0] - pdf[1], pdf[0] + pdf[1], color=color,
                               alpha=0.1)  # Shade the std dev area
        # plot quantile and stdv
        ax.axvline(x=np.mean(quantil[0]), color='black', linestyle='--', linewidth=1,
                   label=f'95th percentile: {quantil[0]:.2f} ± {quantil[1]:.2f}')



    # Format axis
    ax.set_xlabel('variant frequency difference to reference (bin size 0.001)')
    ax.set_xlim([0, 1])
    ax.set_ylim(0, 12)
    ax.set_ylabel('mean counts of mutations per replicate')
    ymin, ymax = ax.get_ylim()
    ax.set_yticks(np.arange(np.floor(ymin), np.ceil(ymax) + 1, 2))


    # Customize the plot labels and legend
    ax.legend(frameon=False, loc="upper right")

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
            size=6,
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
    ax.axhline(y=quantil[0], xmin=0, xmax=xmax, linestyle="--", color="black", linewidth=1)
    ax.text(
        1,
        y=quantil[0],  # Slightly above the line (adjust as needed)
        s="95th percentile",  # Text to display
        color="black",
        fontsize=10,  # Match the font size of the plot
        ha="left",  # Horizontally centered
        va="center",  # Vertical alignment at the bottom of the text
        fontweight="bold",
        transform=ax.get_yaxis_transform()
    )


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
