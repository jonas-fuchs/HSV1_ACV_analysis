## HSV-1 ACV resistance analysis

This repo contains the code and raw data to reproduce the figures in the publication:

**to be anounced!**

You are welcome to adopt the code under the GPL3 licence. Please cite the manuscript if you reuse (part of) the code provided in this repository.

## Installation
All raw data is given in the `data` folder. The mutation database from [Herpes simplex virus and drug resistance—comprehensive update on resistance mutations and implications for clinical management: a narrative review](https://doi.org/10.1016/j.cmi.2025.04.046) is automatically downloaded to compare known mutations in UL23/UL30

To reproduce the analysis (requires: `>=python3.11`), clone this repo and:

```shell
cd HSV_resistance_analysis
pip install -r requirements.txt
python3 main.py
```
The script will produce a `output` folder with most of the figures of the publication and tables for performed statistics.
