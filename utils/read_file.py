from Bio import SeqIO

def read_txt_file(txt_file_path: str) -> dict:
    """Read FASTA text to dictionary.

    Args:
        txt_file_path (str): FASTA text file.

    Returns:
        dict: ID and sequence dictionary.
    """
    return {rec.id : rec.seq for rec in SeqIO.parse(txt_file_path, "fasta")}