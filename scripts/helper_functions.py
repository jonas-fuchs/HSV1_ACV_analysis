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
