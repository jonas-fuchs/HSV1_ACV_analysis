from natsort import natsorted
from scripts import helper_functions
from matplotlib_venn import venn3
from pySankey import sankey
from matplotlib.lines import Line2D
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Patch
import pandas as pd
import numpy as np
from matplotlib.cm import ScalarMappable
import re



def read_in_cell_culture_passages(path_line_1, path_line_2, path_line_3):
    """
    read in all the files of the passages 1-3
    """
    # import files
    files_line_1 = natsorted(helper_functions.get_files(path_line_1))
    files_line_2 = natsorted(helper_functions.get_files(path_line_2))
    files_line_3 = natsorted(helper_functions.get_files(path_line_3))

    df_list_1, df_list_2, df_list_3 = [], [], []

    # read in everything and create a new column with unique mut
    for i, (file_1, file_2, file_3) in enumerate(zip(files_line_1, files_line_2, files_line_3)):
        variants_1_df, variants_2_df, variants_3_df = pd.read_table(file_1), pd.read_table(file_2), pd.read_table(
            file_3)
        # add mutation from ref - pos - alt to end to df
        for variant_df in [variants_1_df, variants_2_df, variants_3_df]:
            unique_mut = []
            for row in variant_df.iterrows():
                unique_mut.append(f'{row[1]["reference"]}{row[1]["position"]}{row[1]["mutation"]}')
            variant_df['mut'] = unique_mut
        df_list_1.append(variants_1_df), df_list_2.append(variants_2_df), df_list_3.append(variants_3_df)

    return [df_list_1, df_list_2, df_list_3]


def plot_venn_diagramm(df_lists, name_extension, to_exclude=None):
    """
    create venn diagrams for the passage overlaps
    """
    for i, _ in enumerate(df_lists[0]):
        set1 = set(df_lists[0][i]['mut'])
        set2 = set(df_lists[1][i]['mut'])
        set3 = set(df_lists[2][i]['mut'])
        if to_exclude is not None:
            set1 = set1.difference(to_exclude)
            set2 = set2.difference(to_exclude)
            set3 = set3.difference(to_exclude)
        venn3([set1, set2, set3], ('Line 1', 'Line 2', 'Line 3'))
        plt.title(f'passage {i + 1}')
        plt.savefig(f'output/seq_analysis_15_passages/venn_passage_{i + 1}_{name_extension}.pdf')
        plt.close()


def track_variants_over_passages(df_lists_cell_culture_passages, table_of_published_mutations):
    """
    For each mutation check if its resistant, track in which passage it appears and in which line
    """

    # track each mutation over passages
    UL23_subset = table_of_published_mutations[(table_of_published_mutations['Gene'] == 'Thymidine Kinase') & (
            table_of_published_mutations['Drug'] == 'Aciclovir')]
    UL30_subset = table_of_published_mutations[(table_of_published_mutations['Gene'] == 'DNA Polymerase') & (
            table_of_published_mutations['Drug'] == 'Aciclovir')]

    variant_track = {}
    for index_1, variant_df_list in enumerate([df_lists_cell_culture_passages[0], df_lists_cell_culture_passages[1],
                                               df_lists_cell_culture_passages[2]]):
        for index_2, variant_df in enumerate(variant_df_list):
            for row in variant_df.iterrows():
                if row[1]['mut'] not in variant_track:
                    variant_track[row[1]['mut']] = {
                        'as mutation': row[1]['as mutation'],
                        'protein': row[1]['protein'],
                        'effect': row[1]['effect'],
                        'line': {}
                    }
                    if row[1]['protein'] in ['YP_009137097.1', 'YP_009137105.1']:
                        if row[1]['protein'] == 'YP_009137097.1':
                            variant_track[row[1]['mut']]['protein'] = 'UL23'
                            subset = UL23_subset
                        else:
                            variant_track[row[1]['mut']]['protein'] = 'UL30'
                            subset = UL30_subset
                        if row[1]['as mutation'] in list(subset['AA change']):
                            variant_track[row[1]['mut']]['resistance'] = subset[
                                (subset['AA change'] == row[1]['as mutation']) & (subset['Drug'] == 'Aciclovir')][
                                'Resistance'].iloc[0]
                        elif row[1]['effect'] == 'FRAMESHIFT':
                            variant_track[row[1]['mut']]['resistance'] = 'unpublished frameshift'
                        elif row[1]['effect'] == 'SYN':
                            variant_track[row[1]['mut']]['resistance'] = None
                        else:
                            variant_track[row[1]['mut']]['resistance'] = 'unknown'
                    else:
                        variant_track[row[1]['mut']]['resistance'] = None

                if index_1 not in variant_track[row[1]['mut']]['line']:
                    variant_track[row[1]['mut']]['line'][index_1] = {'passage_nr': [], 'af': []}

                variant_track[row[1]['mut']]['line'][index_1]['passage_nr'].append(index_2 + 1)
                variant_track[row[1]['mut']]['line'][index_1]['af'].append(row[1]['AF']*100)

    return variant_track


def plot_sankey_passages(variant_track, name_extension):
    """
    track which mutations are maintained over the passages
    """
    sankey_df = pd.DataFrame(columns=['first passage', 'last passage'])
    first, last = [], []
    for mut in variant_track:
        for line in [0, 1, 2]:
            if line not in variant_track[mut]['line']:
                continue
            if len(variant_track[mut]['line'][line]['af']) > 1:
                first.append(variant_track[mut]['line'][line]['passage_nr'][0])
                last.append(variant_track[mut]['line'][line]['passage_nr'][-1])

    sankey_df['first passage'] = first
    sankey_df['last passage'] = last

    sankey_df = sankey_df.sort_values(['first passage', 'last passage'], ascending=[True, True])

    sankey.sankey(left=sankey_df['first passage'], right=sankey_df['last passage'], fontsize=10)
    plt.savefig(f'output/seq_analysis_15_passages/sankey_{name_extension}.pdf')
    plt.close()


def subset_variant_track(variant_track):
    keys_to_drop = set()
    for mut in variant_track:
        # check if the mutation is present in all lines
        if len(variant_track[mut]['line']) == 3:
            for line in variant_track[mut]['line']:
                # check if the mutation is present for one line in at least 12 passages --> likely not relevant
                if variant_track[mut]['line'][line]['passage_nr'][-1] - \
                        variant_track[mut]['line'][line]['passage_nr'][0] > 12:
                    keys_to_drop.add(mut)
                # expect if the variants frequency is increasing at least 5 fold --> likely selected
                if max(variant_track[mut]['line'][line]['af']) >= min(variant_track[mut]['line'][line]['af']) * 5:
                    if mut in keys_to_drop:
                        keys_to_drop.remove(mut)
                        break

    return {k: v for k, v in variant_track.items() if k not in keys_to_drop}, keys_to_drop


def plot_variant_freq_over_passages(variant_track, name_extension):
    """
    track all mutations over the passages for all lines
    """
    # check for mutations that increase in af
    fig, ax = plt.subplots(nrows=3, ncols=3, figsize=(15, 8), sharex=True, sharey=True)

    for line in [0, 1, 2]:
        no_selection, neg_selection, pos_selection = 0, 0, 0
        for mut in variant_track:
            if line not in variant_track[mut]['line']:
                continue
            if variant_track[mut]['line'][line]['af'][-1] > variant_track[mut]['line'][line]['af'][0] * 5 and len(
                    variant_track[mut]['line'][line]['passage_nr']) >= 2:
                color = 'red'
                alpha = 0.6
                zorder = 2
                axis_1 = 2
                linewidth = 0.6
                pos_selection += 1
            elif variant_track[mut]['line'][line]['af'][-1] > variant_track[mut]['line'][line]['af'][0] * 2 and len(
                    variant_track[mut]['line'][line]['passage_nr']) >= 2:
                color = 'black'
                alpha = 0.4
                zorder = 1
                axis_1 = 2
                linewidth = 0.3
                pos_selection += 1
            elif variant_track[mut]['line'][line]['af'][0] > variant_track[mut]['line'][line]['af'][-1] * 5 and len(
                    variant_track[mut]['line'][line]['passage_nr']) >= 2:
                color = 'red'
                alpha = 0.6
                zorder = 2
                axis_1 = 1
                linewidth = 0.6
                neg_selection += 1
            elif variant_track[mut]['line'][line]['af'][0] > variant_track[mut]['line'][line]['af'][-1] * 2 and len(
                    variant_track[mut]['line'][line]['passage_nr']) >= 2:
                color = 'black'
                alpha = 0.6
                zorder = 1
                axis_1 = 1
                linewidth = 0.3
                neg_selection += 1
            else:
                color = 'grey'
                alpha = 0.4
                zorder = 0
                axis_1 = 0
                linewidth = 0.3
                no_selection += 1

            ax[axis_1][line].plot(variant_track[mut]['line'][line]['passage_nr'],
                                  variant_track[mut]['line'][line]['af'], color=color, alpha=alpha, zorder=zorder,
                                  linewidth=linewidth)

        for axis, title in zip([0, 1, 2], [f'no increase (n={no_selection})', f'frequency decrease (n={neg_selection})',
                                           f'frequency increase (n={pos_selection})']):
            ax[axis][line].set_title(title, loc='left')
            ax[axis][line].semilogy()
            ax[axis][line].set_ylabel('variant frequency')

        ax[2][line].set_xlabel('passage number')

        custom_lines = [
            Line2D([0], [0], color='grey', lw=2),
            Line2D([0], [0], color='black', lw=2),
            Line2D([0], [0], color='red', lw=2)
        ]

        ax[0][line].legend(custom_lines,
                           ['<2-fold', '>2-fold', '>5-fold'],
                           loc='lower center',
                           bbox_to_anchor=(0.5, 1.1),
                           ncol=3,
                           frameon=False)

    sns.despine()
    plt.tight_layout()
    plt.savefig(f'output/seq_analysis_15_passages/mutation_tracking_{name_extension}.pdf')
    plt.close()


def plot_mutation_types(variant_track, name_extension):
    """
    plot mutation types that are maintained or not maintained during the passages
    """

    for line in [0, 1, 2]:
        # track mutation types
        maintained = {
            'syn': 0,
            'non-syn': 0,
            'frameshift': 0,
            'other': 0,
        }
        maintained_and_increasing = {
            'syn': 0,
            'non-syn': 0,
            'frameshift': 0,
            'other': 0,
        }
        maintained_and_decreasing = {
            'syn': 0,
            'non-syn': 0,
            'frameshift': 0,
            'other': 0,
        }
        non_maintained = {
            'syn': 0,
            'non-syn': 0,
            'frameshift': 0,
            'other': 0,
        }

        frequency_maintained = []
        frequency_non_maintained = []

        for mut in variant_track:
            if line not in variant_track[mut]['line']:
                continue
            if len(variant_track[mut]['line'][line]['passage_nr']) > 1:
                if variant_track[mut]['line'][line]['af'][0] > variant_track[mut]['line'][line]['af'][-1] * 2:
                    if variant_track[mut]['effect'] == 'SYN':
                        maintained_and_increasing['syn'] += 1
                    elif variant_track[mut]['effect'] == 'NON_SYN':
                        maintained_and_increasing['non-syn'] += 1
                    elif variant_track[mut]['effect'] == 'FRAMESHIFT':
                        maintained_and_increasing['frameshift'] += 1
                    else:
                        maintained_and_increasing['other'] += 1
                elif variant_track[mut]['line'][line]['af'][-1] > variant_track[mut]['line'][line]['af'][0] * 2:
                    if variant_track[mut]['effect'] == 'SYN':
                        maintained_and_decreasing['syn'] += 1
                    elif variant_track[mut]['effect'] == 'NON_SYN':
                        maintained_and_decreasing['non-syn'] += 1
                    elif variant_track[mut]['effect'] == 'FRAMESHIFT':
                        maintained_and_decreasing['frameshift'] += 1
                    else:
                        maintained_and_decreasing['other'] += 1
                else:
                    frequency_maintained.append(np.mean(variant_track[mut]['line'][line]['af']))
                    if variant_track[mut]['effect'] == 'SYN':
                        maintained['syn'] += 1
                    elif variant_track[mut]['effect'] == 'NON_SYN':
                        maintained['non-syn'] += 1
                    elif variant_track[mut]['effect'] == 'FRAMESHIFT':
                        maintained['frameshift'] += 1
                    else:
                        maintained['other'] += 1
            else:
                frequency_non_maintained.append(np.mean(variant_track[mut]['line'][line]['af'][0]))
                if variant_track[mut]['effect'] == 'SYN':
                    non_maintained['syn'] += 1
                elif variant_track[mut]['effect'] == 'NON_SYN':
                    non_maintained['non-syn'] += 1
                elif variant_track[mut]['effect'] == 'FRAMESHIFT':
                    non_maintained['frameshift'] += 1
                else:
                    non_maintained['other'] += 1

        for dict_to_plot, title in zip(
                [maintained, non_maintained, maintained_and_decreasing, maintained_and_increasing],
                ['maintained unchanged', 'non-maintained', 'maintained and decreasing', 'maintained and increasing']):
            plt.pie(dict_to_plot.values(), labels=dict_to_plot.keys(), autopct='%1.1f%%',
                    colors=['cornflowerblue', 'goldenrod', 'dimgrey', 'silver'])
            plt.title(title)
            plt.savefig(
                f'output/seq_analysis_15_passages/mutation_types_{title.replace(" ", "_")}_{line + 1}_{name_extension}.pdf')
            plt.close()

        # plot mean variant freq between maintained and non-maintained
        sns.stripplot([frequency_non_maintained, frequency_maintained])
        sns.boxplot(
            [frequency_non_maintained, frequency_maintained],
            medianprops={"color": "black", "linewidth": 1}, zorder=10, showfliers=False,
        )
        plt.xticks([0, 1], ['non-maintained', 'maintained'])
        sns.despine()
        plt.semilogy()
        plt.ylabel('mean variant frequency')
        plt.savefig(f'output/seq_analysis_15_passages/maintained_non_maintained_freq_{line + 1}_{name_extension}.pdf')
        plt.close()


def plot_UL23_UL30_mutations_in_passages(variant_track):
    """
    plot a annotated heatmap of mutations that increase 5 fold, lead to a amino acis change and are not known
    ACV sensitive mutations in UL23 and UL30
    """

    def _natsort_by_gene_pos(idx: str):
        gene, mutation, resistance, line = idx.split("_", 3)
        m = re.match(r"[A-Za-z]*?(\d+)", mutation)  # grab the number in e.g. S1186I
        pos = int(m.group(1)) if m else float("inf")
        # sort by gene, numeric position; then tie-break naturally on the rest
        return (gene, pos, mutation, resistance, int(line))

    subset = {}

    for mut in variant_track:
        if variant_track[mut]['protein'] in ['UL30', 'UL23'] and variant_track[mut]['effect'] != 'SYN' and variant_track[mut]['resistance'] != 'Sensitive':
            for line in variant_track[mut]['line']:
                if max(variant_track[mut]['line'][line]['af']) > min(variant_track[mut]['line'][line]['af']) * 5:
                    subset[mut] = variant_track[mut]
                    break

    row_names = []
    values = []
    for key, value in subset.items():

        current_id = f'{value["protein"]}_{value["as mutation"]}_{value["resistance"]}'

        for line in [0,1,2]:
            row_names.append(f"{current_id}_{line}")
            af_values = [np.nan] * 15
            if line not in value["line"]:
                values.append(af_values)
            else:
                for af, passage in zip(value["line"][line]['af'], value["line"][line]['passage_nr']):
                    af_values[passage-1] = af
                values.append(af_values)

    df = pd.DataFrame(values, index=row_names, columns=[f"passage_{i + 1}" for i in range(15)])
    df = df.loc[natsorted(df.index, key=_natsort_by_gene_pos)]



    parts = df.index.to_series().str.split("_", expand=True)
    parts.columns = ["gene", "mutation", "resistance", "replicate"]

    unique_genes = parts["gene"].unique()
    unique_res = parts["resistance"].unique()
    unique_rep = parts["replicate"].unique()

    gene_palette = sns.color_palette("Set2", len(unique_genes))
    res_palette = sns.color_palette("Paired", len(unique_res))
    rep_palette = sns.color_palette("Greys", len(unique_rep))

    gene_colors = parts["gene"].map(dict(zip(unique_genes, gene_palette)))
    res_colors = parts["resistance"].map(dict(zip(unique_res, res_palette)))
    rep_colors = parts["replicate"].map(dict(zip(unique_rep, rep_palette)))

    row_colors = pd.DataFrame(
        {"gene": gene_colors, "resistance": res_colors, "replicate": rep_colors},
        index=df.index
    )

    cmap = plt.cm.Reds.copy()
    cmap.set_bad(color="lightgrey")
    positive_vals = df.to_numpy().astype(float)
    positive_vals = positive_vals[np.isfinite(positive_vals) & (positive_vals > 0)]
    vmin = positive_vals.min() if positive_vals.size else 1e-12
    vmax = positive_vals.max() if positive_vals.size else 1.0
    norm = LogNorm(vmin=vmin, vmax=vmax)

    g = sns.clustermap(
        df,
        row_cluster=False, col_cluster=False,
        cmap=cmap,
        norm=norm,
        row_colors=row_colors,
        xticklabels=True, yticklabels=False,
        figsize=(12, 6),
        dendrogram_ratio=(0.001, 0.001),
        colors_ratio=0.08,
        linewidths=0.25,
        cbar_pos=None  # turn off seaborn’s colorbar
    )
    col_labels = [f"P{j}" for j in range(1, 16)]
    plt.xticks(ticks=np.arange(len(col_labels))+0.5, labels=col_labels, rotation=45)
    # Hide dendrograms
    g.ax_row_dendrogram.set_visible(False)
    g.ax_col_dendrogram.set_visible(False)

    # Flush row_colors
    pos_hm = g.ax_heatmap.get_position()
    pos_rc = g.ax_row_colors.get_position()
    g.ax_row_colors.set_position([pos_rc.x0, pos_hm.y0, pos_rc.width, pos_hm.height])

    for i in range(3, len(df), 3):
        g.ax_heatmap.axhline(i, color="white", lw=3)

    for i in range(0, len(parts), 3):
        mutation = parts["mutation"].iloc[i]
        g.ax_heatmap.text(
            -0.5, i + 1.5, mutation,  # center of triplet
            ha="right", va="center", fontsize=8, color="black"
        )

    sm = ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])

    cbar_ax = g.figure.add_axes([0.9, 0.2, 0.03, 0.3])  # x, y, width, height
    cbar = g.figure.colorbar(sm, cax=cbar_ax)
    cbar.set_label("variant frequency", rotation=270, labelpad=15)

    # legend
    legend_handles = (
            [Patch(facecolor=gene_palette[i], label=f"{g_}") for i, g_ in enumerate(unique_genes)] +
            [Patch(facecolor=res_palette[i], label=f"{r_}") for i, r_ in enumerate(unique_res)] +
            [Patch(facecolor=rep_palette[i], label=f"line {int(rep_) + 1}") for i, rep_ in enumerate(unique_rep)]
    )

    g.ax_heatmap.legend(
        handles=legend_handles,
        loc="upper left",
        bbox_to_anchor=(1.05, 0.95),
        frameon=False,
        fontsize=9,
        title_fontsize=10
    )


    plt.tight_layout()
    plt.savefig(f'output/seq_analysis_15_passages/heatmap.pdf')
    plt.close()