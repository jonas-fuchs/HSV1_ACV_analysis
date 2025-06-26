"""
Functions to plot and analyse viral growth
"""

import re
import numpy as np
import seaborn as sns
from matplotlib.patches import Rectangle, Patch
from os.path import basename, splitext
from matplotlib.lines import Line2D
from scripts import helper_functions
import matplotlib.pyplot as plt
import pandas as pd
from scipy.stats import gmean, gstd


def parental_IC50(path, outdir):
    """
    plot IC50 of the parental strain
    """
    IC50 = pd.read_csv(path, sep='\t', header=0, index_col=0, decimal=',')

    g_means = gmean(IC50)

    # Plot setup
    fig, ax = plt.subplots(figsize=(6, 2))

    virus_names = []

    # Plot horizontal bars starting from -6
    for i, (mean, name) in enumerate(zip(g_means, IC50.columns)):
        if name.endswith('_BAC'):
            bar_color = 'slateblue'
            virus_names.append(name[:-4])
        else:
            bar_color = 'grey'
            virus_names.append(name)

        ax.barh(i, mean, capsize=5, ec='black', linewidth=0.5, fc=bar_color)

    # Add scatter points for each replicate
    y = np.arange(len(IC50.columns))
    for i, rep in enumerate(IC50.index):
        x_vals = IC50.loc[rep]
        ax.scatter(x_vals, y, label=rep, c='white', ec='black', linewidth=0.5)

    # Labels and formatting
    ax.set_yticks(y)
    ax.set_yticklabels(virus_names)
    ax.set_xlabel(r'$IC_{50}$')
    ax.invert_yaxis()
    ax.set_xscale('log')
    ax.set_xlim(left=0.005, right=30)
    # ax.legend()
    helper_functions.set_size(3.9, 1.5)
    sns.despine()
    plt.tight_layout()
    plt.savefig(f'{outdir}/IC50_parental.pdf')
    plt.close()


def growth_and_ic50(folder: str, ic50_dir: str, color_def: list, outdir: str, max_IC50 = None) -> None:
    """
    :param folder: folder with data
    :param color_def: list of colors for molarity
    :param outdir: where to save the file
    :return:
    """
    growth_files = helper_functions.get_files(folder)

    if not growth_files:
        return None

    y_pos, hline_pos, y_ticks, y_tick_labels, y_tick_label_color, bars, bar_colors = 0, [0], [], [], [], [], []

    fig, ax = plt.subplots(ncols=2, width_ratios=[2, 1], sharey=True)

    # create dot plots for growth
    for file in growth_files:
        growth = pd.read_csv(file, sep='\t', header=0, index_col=0, decimal=',')
        growth = np.log10(growth)
        growth = growth.transpose()
        x, y = np.meshgrid(range(growth.shape[1]), range(y_pos, y_pos + growth.shape[0]))
        colors = np.array([[[x] * 8] * 3 for x in color_def])

        # Scatter plot with circular markers
        ax[0].scatter(
            x.flatten(),
            y.flatten(),
            s=10 * growth.values.flatten(),  # Size of circles
            c=colors.flatten(),
            alpha=[1 if x > 1 else 0.3 for x in growth.values.flatten()],
            zorder=100,
            edgecolors='black',
            linewidth=0.5,
        )
        # remember ticks
        y_ticks.append(y_pos + growth.shape[0] / 2)

        virus_name = str(splitext(basename(file))[0])

        if re.match(r'^\d', virus_name):
            virus_name = virus_name[2:]

        if virus_name.endswith('_BAC'):
            y_tick_label_color.append('slateblue')
            virus_name = virus_name.replace('_BAC', ' ')
        else:
            y_tick_label_color.append('black')

        virus_name = virus_name.replace('_', ' ')

        y_tick_labels.append(virus_name)
        hline_pos.append(y_pos)
        y_pos += growth.shape[0]

        # add bar data for the second plot to one list
        ic50 = pd.read_csv(f'{ic50_dir}/{basename(file)}', sep='\t', header=0, index_col=0, decimal=',')
        # ic50 values are log normally distributed. transform prior testing
        multiple_comp, log = helper_functions.calc_statistics(ic50.map(lambda x: np.log10(x) if x > 0 else np.nan))
        for molarity, color in zip(['0 µM', '4 µM', '62 µM'], color_def):
            bar_colors = bar_colors + [color] * 3
            try:
                bars = bars + list(ic50[molarity])
            except KeyError:
                bars = bars + [np.nan] * 3
        # print stats to log file
        stat_file = f'output/statistics/{virus_name}_BAC_IC50.txt' if virus_name.endswith(' ') else f'output/statistics/{virus_name}_IC50.txt'

        with open(stat_file, 'w') as f:
            print(log, file=f)

    # Add alternating row shadows
    for i in range(3, y_pos, 9):
        rect = Rectangle(
            (0 - 0.5, i - 0.5),
            growth.shape[1],
            3,
            color="grey",
            alpha=0.2,
            zorder=0
        )
        ax[0].add_patch(rect)

    # Set axis labels and ticks
    ax[0].set_ylim(-0.5, y_pos - 0.5)
    ax[0].set_xticks(range(growth.shape[1]))
    ax[0].set_xticklabels(growth.columns)
    ax[0].set_yticks(y_ticks)
    ax[0].set_yticklabels(y_tick_labels, rotation='vertical', va='center')
    # Set y label color
    for label, color in zip(ax[0].get_yticklabels(), y_tick_label_color):
        label.set_color(color)
    ax[0].tick_params(axis='y', which='both', length=0)
    # Invert y-axis for proper heatmap orientation
    ax[0].invert_yaxis()
    ax[0].set_xlim(-0.5, growth.shape[1] - 0.5)
    ax[0].set_xlabel('d.p.i')
    ax[1].barh(range(len(bars)), bars, color=bar_colors, linewidth=0.5, edgecolor='black')
    ax[1].plot(bars, range(len(bars)), c='black', linestyle='none', marker='o', markersize=3, markerfacecolor='white', markeredgecolor='black', markeredgewidth=0.5)
    ax[1].set_xscale('log')
    ax[1].set_xlim(right=max_IC50)
    ax[1].set_xlabel(r'$IC_{50}$' + ' day 7')
    ax[1].tick_params(axis='y', which='both', length=0)
    # handle nan values
    for i, bar in enumerate(bars):
        if np.isnan(bar):
            ax[1].text(x=ax[1].get_xlim()[0], y=i + 0.5, s='n.d.', va='bottom')
    # Create custom legend
    size_legend = []
    color_patches = [
        Patch(facecolor=color_def[0], label="untreated", edgecolor='black', linewidth=0.5),
        Patch(facecolor=color_def[1], label="4 µM", edgecolor='black', linewidth=0.5),
        Patch(facecolor=color_def[2], label="62 µM", edgecolor='black', linewidth=0.5)
    ]
    for size in [1,2,3,4,5,6]:
        if size == 1:
            label = '< detection limit'
        else:
            label = rf'$10^{size}$'
            label = f'{label} pfu/ml'
        size_legend.append(
            Line2D([0], [0], marker='o', color='w', markerfacecolor='black', markersize=np.sqrt(10 * size), label=label,
                   markeredgecolor='black' if size == 1 else None, alpha=0.3 if size == 1 else 1)
        )
    ax[1].legend(handles=color_patches + size_legend, loc='upper left', frameon=False, bbox_to_anchor=(1.05, 1))

    # add h lines to ax1 and ax2
    for y in hline_pos:
        ax[0].axhline(y - 0.5, linewidth=0.5, c='black')
        ax[1].axhline(y - 0.5, linewidth=0.5, c='black')

    # export figure
    plt.tight_layout()
    sns.despine(left=True)
    helper_functions.set_size(4, 1.3*len(growth_files))
    plt.savefig(f'{outdir}/growth_{basename(folder)}.pdf')
    plt.close()
