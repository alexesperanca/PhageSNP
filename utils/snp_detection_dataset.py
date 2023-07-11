from Bio import AlignIO

def dataset_construction(alignment_files: list):
    for alignment_file in alignment_files:
        alignment = read_alignment(alignment_file)
        agrouped_nucleotides = list(zip(*alignment.values()))
        print(agrouped_nucleotides)
    return


def read_alignment(alignment_file_path: str) -> dict:
    """Method to read the alignment of a FASTA file format.

    Args:
        alignment_file_path (str): File path to the CLUSTAL alignment.

    Returns:
        dict: Dictionary with the id and sequence aligned.
    """
    alignment = AlignIO.read(open(alignment_file_path), "fasta")
    print("Alignment length %i" % alignment.get_alignment_length())
    res = {record.id : record.seq for record in alignment}
    return res


# Fórmula: MAX(n. ocorrências alelo alternativo mais frequente) / n. seqs
def calculate_alternative_allele_freq(nucleotides: list, allele_ref: str) -> bool:
    return