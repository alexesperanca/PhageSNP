from Bio import SeqIO
import pandas as pd

PROTEINS_SAVE_FILE = "./data/results/rpb_proteins_v03.txt"
DNA_SAVE_FILE = "./data/results/rpb_dna_v03.txt"
EXCEL_OUTPUT_FILE = "./data/results/RBPs_Data_v03.xlsx"


def read_txt_file(txt_file_path: str) -> dict:
    """Read FASTA text to dictionary.

    Args:
        txt_file_path (str): FASTA text file.

    Returns:
        dict: ID and sequence dictionary.
    """
    return {rec.id: rec.seq for rec in SeqIO.parse(txt_file_path, "fasta")}


def read_excel_file(excel_file_path: str) -> list:
    """Read excel file to a list.

    Args:
        excel_file_path (str): Excel file path.

    Returns:
        list: Final list of the excel values.
    """
    df = pd.read_excel(excel_file_path)
    return df.values.tolist()


def save_text(
    data: dict,
    type: str = "w",
    save_proteins_file: str = PROTEINS_SAVE_FILE,
    save_dna_file: str = DNA_SAVE_FILE,
):
    """Save protein and DNA sequences in a file text.

    Args:
        data (dict): Gene information.
        type (str): Text writing type. Defaults to "w".
        save_proteins_file (str): Protein sequences writing file. Defaults to PROTEINS_SAVE_FILE variable.
        save_dna_file (str): DNA sequences writing file. Defaults to DNA_SAVE_FILE variable.
    """
    assert type in ["w", "a"], "Writing type defined is invalid!"
    # Open files
    protein_file = open(save_proteins_file, type)
    if save_dna_file:
        dna_file = open(save_dna_file, type)

    # Write content
    for protein_id, info in data.items():
        protein_file.write(f">{protein_id} | {info[0]}\n{info[1]}\n\n")
        if save_dna_file:
            dna_file.write(f">{protein_id} | {info[0]}\n{info[2]}\n\n")

    # Close files
    protein_file.close()
    if save_dna_file:
        dna_file.close()


def write_excel(data: list, excel_path: str = EXCEL_OUTPUT_FILE):
    """Create an Excel file with the list of dictionaries passed.

    Args:
        data (list): List of dictionaries.
    """
    df = pd.DataFrame.from_dict(data)
    df.to_excel(excel_path)
