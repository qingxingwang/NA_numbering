# NA Numbering Tool

[**中文**](README_zh.md) | [**English**](README.md)

## Overview
This tool is designed to map input Influenza A Virus (IAV) Neuraminidase (NA) amino acid sequences to the standard N1 and N2 numbering schemes using Multiple Sequence Alignment (MSA).

Considering the insertion and deletion mutations that occur during the evolution of different influenza strains, this script utilizes alignment algorithms (PROBCONS or MUSCLE) for global alignment. This ensures that missing sites are accurately aligned with a `-` gap and outputs a structured CSV file, facilitating subsequent statistical analysis, illustration (e.g., bioRender structural annotation), or site-specific research.

* **Reference N1 sequence**: H1N1 strain A/California/04/2009
* **Reference N2 sequence**: H3N2 strain A/Aichi/2/1968

---

## Prerequisites

1.  **Python 3.x**: Ensure Python 3 is installed on your system. The script only uses Python standard libraries (`os`, `sys`, `subprocess`, `csv`, `argparse`, `tempfile`), so no additional packages need to be installed via `pip`.
2.  **Aligner Software**: You must install **one of the following** on your local machine or server and know the directory path of its executable file:
    * [PROBCONS](http://probcons.stanford.edu/) (Recommended for high-accuracy alignment)
    * [MUSCLE](https://www.drive5.com/muscle/) (Faster execution)

---

## Input File Format

The tool executes the task by reading a plain text configuration file (e.g., `PR8.txt`). This file **must strictly contain exactly three non-empty lines**:

* **Line 1**: Specifies the path to the aligner directory.
    * Format: `probconspath /path/to/executable/directory` (or use `musclepath`)
* **Line 2**: Specifies the input NA amino acid sequence (use single-letter abbreviations).
    * Format: `na_sequence MNPNQKITTIG...` (Supports upper or lower case; the script automatically converts to uppercase)
* **Line 3**: Specifies the amino acid sites to output.
    * To output the full sequence: `sites all`
    * To output specific sites (space-separated): `sites 1 5 10 15 274`

### Example File (`PR8.txt`)
```text
probconspath /home/ubuntu/anaconda3/envs/name/bin
na_sequence MNPNQKITTIGSICLVVGLISLILQIGNIISIWISHSIQTGSQNHTGICNQNIITYKNSTWVKDTTSVILTGNSSLCPIRGWAIYSKDNSIRIGSKGDVFVIREPFISCSHLECRTFFLTQGALLNDKHSNGTVKDRSPYRALMSCPVGEAPSPYNSRFESVAWSASACHDGMGWLTIGISGPDNGAVAVLKYNGIITETIKSWRKKILRTQESECACVNGSCFTIMTDGPSDGLASYKIFKIEKGKVTKSIELNAPNSHYEECSCYPDTGKVMCVCRDNWHGSNRPWVSFDQNLDYQIGYICSGVFGDNPRPEDGTGSCGPVYVDGANGVKGFSYRYGNGVWIGRTKSHSSRHGFEMIWDPNGWTETDSKFSVRQDVVAMTDWSGYSGSFVQHPELTGLDCMRPCFWVELIRGRPKEKTIWTSASSISFCGVNSDTVDWSWPDGAELPFSIDK
sites all