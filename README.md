# FlavoAnalyzer - Flavoprotein PDB Structure Analysis Tool
## Features
This Python tool allows users to input a **PDB file** containing a **flavoprotein** and generate a **structure analysis report** (.txt file) which includes:
- Total number of residues 
- Residue composition:
    - Nonpolar 
    - Polar - charged and uncharged
- Key properties:
    - Isoelectric point
    - Net charge at pH 7.0
    - Hydrophobicity (Kyte and Doolittle GRAVY)
- Number of chain and chain IDs
- Heteroatoms (excluding water and solvents)
    - Includes ligands, metal ions and organic cofactors 

FlavoAnalyzer also identifies residues within 4.0 Å of the FAD or FMN cofactor and classifies them into four groups:
- Aromatic residues
- Polar charged residues
- Polar uncharged residues
- Nonpolar residues


## Installation
### Requirements
(Tested with Python 3.10)
- Biopython
- MDAnalysis



Necessary packages and dependencies can be installed using **Conda** or **pip**.

To install using Conda, run the following command:

``` bash
conda env create --file environment.yml
conda activate FlavoAnalyzer
```

To install using pip, run the following command:
```bash
pip install -r requirements.txt
```

The files can be found in the repository. 

## Usage
FlavoAnalyzer takes the following command-line arguments:
| Argument         | Description                                                     |
| ---------------- | --------------------------------------------------------------- |
| `-i` `--input`   | Path to the input PDB file (required)                           |
| `-o` `--output`  | Analysis report .txt filename (optional, default = report.txt)  |



Example usage of FlavoAnalyzer without specifying the output filename:
```bash
python flavin_tool.py -i input.pdb
```

Example usage with specified output filename:
```bash
python flavin_tool.py -i input.pdb -o output.txt
```

## Biological Significance 
The FlavoAnalyzer tool:
- Enables rapid analysis of flavoprotein structures without manual PDB inspection or visualization tools such as PyMol
- Reports key characteristics that can help predict protein solubility, stability and folding behavior
- Identifies residues near FAD/FMN that may contribute to cofactor binding 
- Provides structural insight into the chemical environment of the flavin-binding pocket
- Helps predict possible interactions such as hydrogen bonding, π–π stacking and electrostatic interactions 

The generated report provides insight into general flavoprotein features and can potentially support downstream workflows, such as molecular dynamics simulations, flavin binding site mutation studies, ligand docking and protein design.