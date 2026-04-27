#----------------------------------------------------------------------------------------------
#                                      IMPORT MODULES
#----------------------------------------------------------------------------------------------
import argparse
from Bio.PDB import PDBParser
import MDAnalysis as mda
from Bio.PDB.Polypeptide import PPBuilder
from Bio.SeqUtils.ProtParam import ProteinAnalysis

#----------------------------------------------------------------------------------------------
#                          LOAD BIOPYTHON STRUCTURE AND GET SEQUENCE
#----------------------------------------------------------------------------------------------
def load_biopython_structure(input_file):
    parser = PDBParser(QUIET=True)
    # QUIET suppresses warnings
    return parser.get_structure("protein", input_file)


def get_sequence(biopython_structure):
    seq = []
    ppb = PPBuilder()
    # Get all polypeptides in protein structure and add aa sequence to one list
    for pp in ppb.build_peptides(biopython_structure):
        seq += list(pp.get_sequence())
    # Output is a list ['A', 'H', 'R', 'M'] etc one letter aa codes
    return seq

#----------------------------------------------------------------------------------------------
#                       RESIDUE COMPOSITION, IP, CHARGE, HYDROPHOBICITY
#----------------------------------------------------------------------------------------------
def biopython_analysis(sequence):
    total = len(sequence)
    if total == 0:
        return {
        "Total Number of Residues": 0,
        "Error": "Empty sequence - no analysis performed"
        }
    
    seq_str = "".join(sequence)
    # ProteinAnalysis requires input in the format of a string "ACCHQRGP" etc
    X = ProteinAnalysis(seq_str)
    ip = X.isoelectric_point()
    net_charge = X.charge_at_pH(7.0)
    hydrophobicity = X.gravy(scale='KyteDoolitle')

    charged = {'H', 'R', 'K', 'D', 'E'}
    uncharged = {'N', 'Q', 'S', 'T', 'Y'}
    nonpolar = {'A', 'G', 'V', 'L', 'I', 'P', 'F', 'M', 'W', 'C'}

    charged_count = 0
    uncharged_count = 0
    nonpolar_count = 0
    
    for aa in sequence:
        if aa in charged:
            charged_count += 1
        elif aa in uncharged:
            uncharged_count += 1
        elif aa in nonpolar:
            nonpolar_count += 1

    charged_percent = (charged_count / total) * 100
    uncharged_percent = (uncharged_count / total) * 100
    nonpolar_percent = (nonpolar_count / total) * 100

    return {
    "Total Number of Residues": total,
    "Percentage of Polar Charged Residues": f"{charged_percent:.1f}%",
    "Percentage of Polar Uncharged Residues": f"{uncharged_percent:.1f}%",
    "Percentage of Nonpolar Residues": f"{nonpolar_percent:.1f}%",
    "Isoelectric Point": round(ip, 2),
    "Net Charge at pH 7.0": round(net_charge, 2),
    "Kyte and Doolittle GRAVY (Grand Average of Hydropathy)": round(hydrophobicity, 2),
    }

#----------------------------------------------------------------------------------------------
#                        FIND HETEROATOMS EXCLUDING WATER AND SOLVENTS
#----------------------------------------------------------------------------------------------
def get_relevant_hetatms(biopython_structure):
    exclude = {"HOH", "WAT", "SO4", "PO4", "CL", "NA", "K", "GOL", "EDO", "PEG", 
               "PG4", "PGE", "TRS", "MES", "HEPES", "MOPS", "ACT", "CIT"}   
    
    components = set()

    # The id of a residue is a tuple (hetero flag, sequence identifier, insertion code)
    # Access the hetero flag using residue.id[0]
    for residue in biopython_structure.get_residues():
        hetflag = residue.id[0] 
        #  " "  -> standard amino acid 
        #  "H_" -> heteroatom 
        #  "W"  -> water 
        if hetflag == " ":
            continue  # skip standard amino acid 

        resname = residue.get_resname() 
        
        if resname.strip() in exclude: # strip removes any spaces 
            continue
        
        components.add(resname)

    return sorted(list(components))

#----------------------------------------------------------------------------------------------
#          LOAD MDANALYSIS STRUCTURE, FIND CHAINS AND FLAVIN BINDING SITE RESIDUES
#----------------------------------------------------------------------------------------------
def load_md_structure(input_file):
    md_structure = mda.Universe(input_file)
    return md_structure


def md_analysis(md_structure):
    chain_dict = {}
    
    chain_id_set = set(md_structure.atoms.chainIDs) 
    # Set gets unique chain IDs
    # Otherwise IDs found for each atom 
    chain_ids = sorted(list(chain_id_set))
    # Order not specified, list could be ['B', 'A'] -> use sorted
    
    for id in chain_ids:
        chain_atoms = md_structure.select_atoms(f"chainID {id}")
        chain_dict[id] = chain_atoms
        # chain_dict stores chainID (letter) as key and that chain's AtomGroup as value 
    
    chain_output = {}
    chain_output["Number of Chains"] = len(chain_ids)
    chain_output["Chain IDs"] = ", ".join(chain_ids)
    
    res_output = {}
    for chain_id, chain_atoms in chain_dict.items():
        output = []
        cofactor_select = chain_atoms.select_atoms("resname FMN or resname FAD")
        if len(cofactor_select) == 0:
            res_output[chain_id] = f"No Flavin Cofactor Bound"
        else:
            flavin = chain_atoms.select_atoms("byres (protein and around 4.0 (resname FMN or resname FAD))")
            # Select residues that are within 4 Angstroms of the flavin cofactor
            for res in flavin.residues:
                output.append(f"{res.resname}{res.resid}")
            
            aromatic_res = {'TRP', 'TYR', 'PHE', 'HIS'}
            nonpolar_res = {'ALA', 'VAL', 'LEU', 'ILE', 'MET', 'PRO', 'GLY'}
            charged_res = {'ARG', 'LYS', 'ASP', 'GLU'}
            uncharged_res = {'SER', 'THR', 'ASN', 'GLN'}
            
            res_classes = {"Aromatic Residues" : [], 
                           "Polar Charged Residues" : [],
                           "Polar Uncharged Residues" : [],
                           "Nonpolar Residues" : []}

            for res in output:
                if res[:3] in aromatic_res:
                    res_classes["Aromatic Residues"].append(res)
                elif res[:3] in charged_res:
                    res_classes["Polar Charged Residues"].append(res)
                elif res[:3] in uncharged_res:
                    res_classes["Polar Uncharged Residues"].append(res)
                elif res[:3] in nonpolar_res:
                    res_classes["Nonpolar Residues"].append(res)
            
            res_output[chain_id] = res_classes
            
    return (chain_output, res_output) # Return a tuple with dictionaries

#----------------------------------------------------------------------------------------------
#                                GENERATE PROTEIN REPORT
#----------------------------------------------------------------------------------------------
def analysis_report(biopython_results, md_results, hetatoms, output_file):
    with open(output_file, "w") as f:
        f.write("PROTEIN PDB STRUCTURE ANALYSIS REPORT \n")
        spacer = 100*"-"

        f.write(f"{spacer}\nResidue Composition, Isoelectric Point, Net Charge and Hydrophobicity:\n{spacer}\n")

        for k, v in biopython_results.items():
            f.write(f"{k}: {v}\n")
        
        f.write(f"\n{spacer}\nChain Info, Heteroatoms and Flavin Cofactor Binding Site Residues if Any:\n{spacer}\n")
        
        # Unpack tuple and assign dictionaries to chain and res variables 
        chain, res = md_results
        
        for k, v in chain.items():
            f.write(f"{k}: {v}\n")
        
        f.write("\n")
        
        if not hetatoms:
            f.write("No Heteroatoms Found")
        else:
            f.write("Heteroatoms Excluding Water and Solvents:\n")
            for comp in hetatoms:
                f.write(f"- {comp}\n")
    
        f.write("\nResidues Possibly Involved in Binding (within 4.0 Å) if Flavin Cofactor is Present:\n")
        
        for k, v in res.items():
            f.write(f"Chain {k}:\n")
            
            # Check if chain_id key has a string value (no FMN or FAD bound case)
            if isinstance(v, str): 
                f.write(f"{v}\n")
            else:
                for k1, v1 in v.items():
                    v1 = ", ".join(v1)
                    f.write(f"   {k1}: {v1}\n")
            f.write("\n")

#----------------------------------------------------------------------------------------------
#                                 COMMAND LINE INTERFACE SETUP
#----------------------------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="PDB Structure Protein Analysis")

    # User must provide an input PDB file
    parser.add_argument("-i", "--input", required=True, help="Input PDB file")
    # Not required, user can provide file name for protein analysis report, default name is report.txt
    parser.add_argument("-o", "--output", default="report.txt", help="Input name of report file")
    
    # Reads what the user typed into the terminal
    args = parser.parse_args()

    # Input file is the pdb file typed after -i
    input_file = args.input
    # Output file if specified by the user after -o
    output_file = args.output

    # Run all functions
    biopython_structure = load_biopython_structure(input_file)
    sequence = get_sequence(biopython_structure)
    biopython_results = biopython_analysis(sequence)
    hetatoms = get_relevant_hetatms(biopython_structure)
    md_structure = load_md_structure(input_file)
    md_results = md_analysis(md_structure)

    # Generate analysis report and save to report.txt if file name not specificed after -o
    analysis_report(biopython_results, md_results, hetatoms, output_file)

    print(f"Done. Report saved to {output_file}")


if __name__ == "__main__":
    main()