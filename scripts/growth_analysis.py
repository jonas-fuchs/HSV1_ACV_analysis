"""
Functions to plot and analyse viral growth
"""

import numpy as np
import seaborn as sns
from matplotlib.patches import Rectangle, Patch
from os.path import basename, splitext
from matplotlib.lines import Line2D
from scripts import helper_functions
import matplotlib.pyplot as plt
import pandas as pd


def growth_and_ic50(folder: str, color_def: list, outdir: str) -> None:
    """
    :param folder: folder with data
    :param color_def: list of colors for molarity
    :param outdir: where to save the file
    :return:
    """
    growth_files = helper_functions.get_files(folder)

    if not growth_files:
        return None

    y_pos, hline_pos, y_ticks, y_tick_labels, bars, bar_colors = 0, [0], [], [], [], []

    fig, ax = plt.subplots(figsize=(10, 1.5 * len(growth_files)), ncols=2, width_ratios=[2, 1.5], sharey=True)

    # create dot plots for growth
    for file in growth_files:
        growth = pd.read_csv(file, sep='\t', header=0, index_col=0)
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
            edgecolors='k'  # Black edges
        )
        # remember ticks
        y_ticks.append(y_pos + growth.shape[0] / 2)
        y_tick_labels.append(splitext(basename(file))[0].lstrip('ACV_sensitive'))
        hline_pos.append(y_pos)
        y_pos += growth.shape[0]

        # add bar data for the second plot to one list
        ic50 = pd.read_csv(f'data/IC50/passage_1/{basename(file)}', sep='\t', header=0, index_col=0, decimal=',')

        for molarity, color in zip(['0 µM', '4 µM', '62 µM'], color_def):
            bar_colors = bar_colors + [color] * 3
            try:
                bars = bars + list(ic50[molarity])

            except KeyError:
                bars = bars + [np.nan] * 3

    # Add alternating row shadows
    for i in range(0, y_pos, 6):
        rect = Rectangle(
            (0 - 0.5, i - 0.5),
            growth.shape[1],
            3,
            color="grey",
            alpha=0.2
        )
        ax[0].add_patch(rect)

    # Set axis labels and ticks
    ax[0].set_ylim(-0.5, y_pos - 0.5)
    ax[0].set_xticks(range(growth.shape[1]))
    ax[0].set_xticklabels(growth.columns)
    ax[0].set_yticks(y_ticks)
    ax[0].set_yticklabels(y_tick_labels)
    ax[0].tick_params(axis='y', which='both', length=0)
    # Invert y-axis for proper heatmap orientation
    ax[0].invert_yaxis()
    ax[0].set_xlim(-0.5, growth.shape[1] - 0.5)
    ax[0].set_xlabel('days post infection')

    # create bar chart on the right
    bars = [np.log2(x) for x in bars]
    # handle nan values
    for i, bar in enumerate(bars):
        if np.isnan(bar):
            ax[1].text(x=0, y=i+0.5, s='n.d.', va='bottom')


    ax[1].barh(range(len(bars)), bars, color=bar_colors)
    ax[1].set_xlabel('IC50 day 7 (log2)')
    ax[1].tick_params(axis='y', which='both', length=0)
    # Create custom legend
    size_legend = []
    color_patches = [
        Patch(color=color_def[0], label="untreated"),
        Patch(color=color_def[1], label="4 µM"),
        Patch(color=color_def[2], label="62 µM")
    ]
    for size in [1, 3, 5]:
        if size == 1:
            label = 'detection limit'
        else:
            label = "{:.0e}".format(10 ** size)
            label = f'{label} pfu/ml'
        size_legend.append(
            Line2D([0], [0], marker='o', color='w', markerfacecolor='white', markersize=np.sqrt(10 * size), label=label,
                   markeredgecolor='black')
        )
    ax[1].legend(handles=color_patches + size_legend, loc='upper left', frameon=False, bbox_to_anchor=(1.05, 1) )

    # add h lines to ax1 and ax2
    for y in hline_pos:
        ax[0].axhline(y - 0.5, linewidth=0.5, c='black')
        ax[1].axhline(y - 0.5, linewidth=0.5, c='black')


    # export figure
    plt.tight_layout()
    sns.despine(left=True)
    plt.savefig(f'{outdir}/growth_{basename(folder)}.pdf')

