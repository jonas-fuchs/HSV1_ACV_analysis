"""
some general helper functions
"""

import primer3
import matplotlib.pyplot as plt
from scipy import stats
import pingouin as pg
import pandas as pd
from os import listdir
from os.path import isfile, join, isdir


def get_files(mypath: str, output_file_name: bool = False) -> list:
    """
    list alignment files
    :rtype: object
    """

    if output_file_name:
        return sorted([f for f in listdir(mypath) if isfile(join(mypath, f))])

    return sorted([f"{mypath}/{f}" for f in listdir(mypath) if isfile(join(mypath, f))])


def list_folder_names(folder):
    """
    list all subfolders
    """
    return [name for name in listdir(folder) if isdir(join(folder, name))]

def set_size(w, h, ax=None):
    """
    set size of the axis rather than the plot - circumvents weird plotting issues that automatically scales white space
    w, h: width, height in inches
    """
    if not ax: ax=plt.gca()
    l = ax.figure.subplotpars.left
    r = ax.figure.subplotpars.right
    t = ax.figure.subplotpars.top
    b = ax.figure.subplotpars.bottom
    figw = float(w)/(r-l)
    figh = float(h)/(t-b)
    ax.figure.set_size_inches(figw, figh)


def parse_gb(file_path) -> dict:
    """
    parse a genebank file to dictionary - primarily retained are the informations
    for qualifiers as these will be used for plotting.

    :param file_path: path to genebank file
    :return: nested dictionary

    """

    def sanitize_gb_location(string: str) -> tuple[list, str]:
        """
        see: https://www.insdc.org/submitting-standards/feature-table/
        """
        strand = '+'
        locations = []
        # check the direction of the annotation
        if 'complement' in string:
            strand = '-'
        # sanitize operators
        for operator in ['complement(', 'join(', 'order(']:
            string = string.replace(operator, '')
        # sanitize possible chars for splitting start stop -
        # however in the future might not simply do this
        # as some useful information is retained
        for char in ['>', '<', ')']:
            string = string.replace(char, '')
        # check if we have multiple location e.g. due to splicing
        if ',' in string:
            raw_locations = string.split(',')
        else:
            raw_locations = [string]
        # try to split start and stop
        for location in raw_locations:
            for sep in ['..', '.', '^']:
                if sep in location:
                    sanitized_locations = [int(x) for x in location.split(sep)]
                    sanitized_locations[0] = sanitized_locations[0] - 1  # enforce 0-based starts
                    locations.append(sanitized_locations)
                    break

        return locations, strand

    records = {}
    with open(file_path, "r") as file:
        record = None
        in_features = False
        counter_dict = {}
        for line in file:
            line = line.rstrip()
            parts = line.split()
            # extract the locus id
            if line.startswith('LOCUS'):
                if record:
                    records[record['locus']] = record
                record = {
                    'locus': parts[1],
                    'features': {}
                }

            elif line.startswith('FEATURES'):
                in_features = True

            # ignore the sequence info
            elif line.startswith('ORIGIN'):
                in_features = False

            # now write useful feature information to dictionary
            elif in_features:
                if not line.strip():
                    continue
                if line[5] != ' ':
                    # as multi line locations are possible, remember that we are
                    # checking a location line
                    location_line = True
                    feature_type, qualifier = parts[0], parts[1]
                    if feature_type not in record['features']:
                        record['features'][feature_type] = {}
                        counter_dict[feature_type] = 0
                    locations, strand = sanitize_gb_location(qualifier)
                    record['features'][feature_type][counter_dict[feature_type]] = {
                        'location': locations,
                        'strand': strand
                    }
                    counter_dict[feature_type] += 1
                else:
                    # is it a multi location line?
                    if location_line and not line.strip().startswith('/'):
                        locations, strand = sanitize_gb_location(parts[0])
                        # append locations to already present locations
                        for loc in locations:
                            record['features'][feature_type][counter_dict[feature_type]-1]['location'].append(loc)
                    else:
                        location_line = False
                        try:
                            qualifier_type, qualifier = parts[0].split('=')
                        except ValueError:  # we are in the coding sequence
                            qualifier = qualifier + parts[0]

                        qualifier_type, qualifier = qualifier_type.lstrip('/'), qualifier.strip('"')
                        last_index = counter_dict[feature_type] - 1
                        record['features'][feature_type][last_index][qualifier_type] = qualifier

    records[record['locus']] = record

    return records


def read_fasta(c_file):
    """
    reads lines and return the line after the header
    """
    with open(c_file, "r") as f:
        for line in f:
            if line.startswith(">"):
                seq_id = line[1:].rstrip("\n")
                seq_id = seq_id.split(" ")[0]
            else:
                sequence = line.rstrip("\n")

    return seq_id, sequence


def is_homopolymeric_run(sequence, position, min_length=4):
    """
    Check if pos is in homopolymer stretch
    """
    char = sequence[position]
    start, end = position, position

    while start > 0 and sequence[start - 1] == char:
        start -= 1
    while end < len(sequence) - 1 and sequence[end + 1] == char:
        end += 1
    run_length = end - start + 1

    return run_length, run_length >= min_length, char


def calc_gc(position, sequence, window):
    """
    calc gc in window slice of sequence
    """

    left = max(0, position-window)
    right = min(position + window + 1, len(sequence))
    seq = sequence[left:right]

    return 100 * (seq.count("G") + seq.count("C")) / len(seq)


def is_repeat(position: int, sequence: str, repeat_length: int, min_repeats: int) -> dict:
    """
    :param position: nt position to check for repeat
    :param sequence: sequence to check
    :param repeat_length: length of repeat sequence (e.g. 2 for dinucleotide-repeats)
    :param min_repeats: how many times the repeat has to be present

    return: dict (repeat True/False, repeat count, sequence that was repeated)
    """

    repeat_dict = {
        'is repeat': False,
        'repeat count': 0,
        'repeat sequence': ''
    }


    current_repeat_count = 0
    current_repeat_sequence = None

    for i in range(repeat_length):
        # check if the current window lies outside sequence bounds
        if position - i < 0:
            continue
        if position-i+repeat_length > len(sequence):
            continue
        # ini the windows
        window_start = position - i
        window_end = position -i + repeat_length
        window_seq = sequence[window_start:window_end]

        # exclude mono-stretches and ambiguous nucleotides
        if len(set(window_seq)) == 1 or not set(window_seq).issubset(set('ATCG')):
            continue
        # check the left side if we find the same sequence
        n = 1
        while sequence[window_start-repeat_length*n:window_end-repeat_length*n] == window_seq and window_start-repeat_length*n >= 0:
            current_repeat_sequence = sequence[window_start:window_end]
            current_repeat_count += 1
            n += 1
        # check the right side if we find the same sequence
        n = 1
        while sequence[window_start+repeat_length*n:window_end+repeat_length*n] == window_seq and window_start+repeat_length*n <= len(sequence):
            current_repeat_sequence = sequence[window_start:window_end]
            current_repeat_count += 1
            n += 1
        # check if the current repeat is larger than the previous repeat and if it has the min length
        if current_repeat_count > repeat_dict['repeat count'] and current_repeat_count >= min_repeats:
            repeat_dict['is repeat'] = True
            repeat_dict['repeat count'] = current_repeat_count
            repeat_dict['repeat sequence'] = current_repeat_sequence

        # reset repeat counter
        current_repeat_count = 0


    return repeat_dict


def check_seq_patterns(mut_dict: dict, fasta_seq: str, position: int):
    """
    check sequence patterns around a position
    """
    # check deltaG
    mut_dict['delta_g'].append(primer3.calc_hairpin(fasta_seq[position - 10:position + 10]).dg)
    # check homopolymers
    homo_pol = is_homopolymeric_run(fasta_seq, position)
    if homo_pol[1]:
        mut_dict['homopolymer_len'].append(homo_pol[0])
        mut_dict['homopolymer_type'].append(homo_pol[2])
    else:
        # check flanking homopolymers
        for flanking in [-1, +1]:
            homo_pol_flank = is_homopolymeric_run(fasta_seq, position + flanking)
            if homo_pol_flank[1]:
                mut_dict['flanking_homopolymer_len'].append(
                    homo_pol_flank[0])
                mut_dict['flanking_homopolymer_type'].append(
                    homo_pol_flank[2])
                break

    # check gc
    mut_dict['gc'].append(calc_gc(position, fasta_seq, 10))
    dinuc_repeats = is_repeat(position, fasta_seq, repeat_length=2, min_repeats=3)
    if dinuc_repeats['is repeat']:
        mut_dict['dinucleotide_repeats_len'].append(dinuc_repeats['repeat count'])
        mut_dict['dinucleotide_repeats_type'].append(dinuc_repeats['repeat sequence'])
    else:
        trinuc_repeats = is_repeat(position, fasta_seq, repeat_length=3, min_repeats=2)
        if trinuc_repeats['is repeat']:
            mut_dict['trinucleotide_repeats_len'].append(trinuc_repeats['repeat count'])
            mut_dict['trinucleotide_repeats_type'].append(trinuc_repeats['repeat sequence'])
        else:
            four_nuc_repeats = is_repeat(position, fasta_seq, repeat_length=4, min_repeats=1)
            if four_nuc_repeats['is repeat']:
                mut_dict['quadronucleotide_repeats_len'].append(four_nuc_repeats['repeat count'])
                mut_dict['quadronucleotide_repeats_type'].append(four_nuc_repeats['repeat sequence'])


def calc_statistics(data, custom_labels=None):
    """
    Perform ANOVA or Welch's ANOVA depending on the equality of variances,
    along with a post-hoc analysis if the test is significant.
    """
    log, post_hoc_results = "", None

    # Detect input type
    if isinstance(data, pd.DataFrame):
        # Process DataFrame input
        flat_data = data.melt(var_name='group', value_name='score').dropna()
        flat_data['score'] = pd.to_numeric(flat_data['score'], errors='coerce')  # Ensure numeric scores
        flat_scores = flat_data['score'].tolist()
        group_labels = flat_data['group'].tolist()
    elif isinstance(data, list):
        if custom_labels is None:
            raise ValueError("For list input, `custom_labels` must be provided.")
        if len(data) != len(custom_labels):
            raise ValueError("Length of `data` and `custom_labels` must be the same.")
        flat_scores = data
        group_labels = custom_labels
    else:
        raise ValueError("`data` must be either a pandas DataFrame or a list.")

    # Combine data into a DataFrame for analysis
    values_to_test = pd.DataFrame({
        'score': flat_scores,
        'group': group_labels
    })

    # Group data by unique labels for variance testing
    grouped_data = [values_to_test[values_to_test['group'] == group]['score'].values
                    for group in values_to_test['group'].unique()]

    # Check for sufficient group size
    group_sizes = [len(group) for group in grouped_data]
    if any(size < 2 for size in group_sizes):
        raise ValueError("Each group must contain at least two observations.")

    # Test for equal variances using Levene's test
    levene_stat, levene_p = stats.levene(*grouped_data, center='mean')
    log += f"Levene's test for equal variances: stat={levene_stat:.4f}, p={levene_p:.4f}\n"

    if levene_p > 0.05:
        log += "Variances are equal. Using one-way ANOVA.\n"
        f_statistic, p_value = stats.f_oneway(*grouped_data)
    else:
        log += "Variances are not equal. Using Welch's ANOVA.\n"
        welch_result = pg.welch_anova(dv='score', between='group', data=values_to_test)
        f_statistic = welch_result['F'][0]
        p_value = welch_result['p-unc'][0]

    log += f"ANOVA Results: F={f_statistic:.4f}, p={p_value:.4f}\n"

    # Perform post-hoc test if ANOVA is significant
    if p_value <= 0.05:
        log += f"ANOVA was significant (p={p_value:.5f}). Performing post-hoc test.\n"

        if levene_p > 0.05:
            log += "Using Tukey's HSD for post-hoc analysis.\n"
            post_hoc_results = pg.pairwise_tukey(dv='score', between='group', data=values_to_test)
        else:
            log += "Using Games-Howell for post-hoc analysis.\n"
            post_hoc_results = pg.pairwise_gameshowell(dv='score', between='group', data=values_to_test)

        # Convert full DataFrame to string and append to log
        log += f"\nFull Post-Hoc Results:\n{post_hoc_results.to_string(index=False)}\n"
    else:
        log += "ANOVA was not significant. No post-hoc test performed.\n"

    return post_hoc_results, log