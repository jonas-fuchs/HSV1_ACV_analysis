"""
some general helper functions
"""

import matplotlib.pyplot as plt
from os import listdir
from os.path import isfile, join, isdir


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


def is_homopolymeric_run(sequence, position, min_length=3):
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

