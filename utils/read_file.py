from Bio import SeqIO
import pandas as pd

def read_txt_file(txt_file_path: str) -> dict:
    """Read FASTA text to dictionary.

    Args:
        txt_file_path (str): FASTA text file.

    Returns:
        dict: ID and sequence dictionary.
    """
    return {rec.id : rec.seq for rec in SeqIO.parse(txt_file_path, "fasta")}

def read_excel_file(excel_file_path: str) -> list:
    """Read excel file to a list.

    Args:
        excel_file_path (str): Excel file path.

    Returns:
        list: Final list of the excel values.
    """
    df = pd.read_excel(excel_file_path)
    return df.values.tolist()