from Bio import AlignIO
import numpy as np


DEFAULT_THRESHOLD = 30
MINIMUM_HETER_THRESHOLD = 40
MAXIMUM_HETER_THRESHOLD = 60


def dataset_construction(alignment_files: list):
    for alignment_file in alignment_files:
        alignment = read_alignment(alignment_file)
        # Ignore alignments with less than 4 sequences aligned
        if len(list(alignment.keys())) < 4:
            continue

        for accession_id, sequence in alignment.items():
            sequence_snp_extraction(accession_id, alignment)
            break
        break
    return


def sequence_snp_extraction(accession_id: str, sequences: dict):
    ref_seq = sequences.pop(accession_id)
    agrouped_nucleotides = list(zip(*sequences.values()))
    heterozygous_sites = obtain_heterozygous_sites(agrouped_nucleotides, ref_seq)
    for idx, nucleotide in enumerate(ref_seq):
        entry_nucleotides = agrouped_nucleotides[idx]
        if not calculate_alternative_allele_freq(entry_nucleotides, nucleotide) or nucleotide == "-":
            continue
        pileup_snps = get_pileup_snps(idx, agrouped_nucleotides, heterozygous_sites)
        print(entry_nucleotides)
        print(pileup_snps)
        print()
    return


def get_pileup_snps(index: int, agrouped_nucleotides: list, heterozygous_sites: list) -> list:
    """Method to obtain the pileupped image of the Single Nucleotide Polymorphism position.

    Args:
        index (int): Index of the possible Single Nucleotide Polymorphism.
        agrouped_nucleotides (list): All the zipped nucleotides from the alignment.
        heterozygous_sites (list): All heterozygous sites uncouvered.

    Returns:
        list: Pileupped image of the Single Nucleotide Polymorphism position.
    """
    if index in heterozygous_sites:
        idx = heterozygous_sites.index(index)
        init_pos = idx - 20 if idx - 20 >= 0 else 0
        end_pos = idx + 21 if idx + 21 <= len(heterozygous_sites) else len(heterozygous_sites)
        positions = heterozygous_sites[init_pos : end_pos]
    else:
        idx = min(range(len(heterozygous_sites)), key=lambda i: abs(heterozygous_sites[i]-index))
        reduce_value = 20 if index > idx else 22
        add_value = 21 if index > idx else 19
        init_pos = idx - reduce_value if idx - reduce_value >= 0 else 0
        end_pos = idx + add_value if idx + add_value <= len(heterozygous_sites) else len(heterozygous_sites)
        positions = heterozygous_sites[init_pos : idx] + [index] + heterozygous_sites[idx + 1: end_pos]

    return np.array(map(lambda x: agrouped_nucleotides[x], positions))


def obtain_heterozygous_sites(agrouped_nucleotides: list, ref_seq: str) -> list:
    """Method to obtain all the positions that represent an heterozygous site.

    Args:
        agrouped_nucleotides (list): List of agrouped nucleotides.
        ref_seq (str): Sequence of reference.

    Returns:
        list: List of possible heterozygous site.
    """
    res = []
    for idx, nucleotide in enumerate(ref_seq):
        entry_nucleotides = agrouped_nucleotides[idx]
        if nucleotide != "-" and calculate_alternative_allele_freq(entry_nucleotides, nucleotide, False):
            res.append(idx)
    return res


def read_alignment(alignment_file_path: str) -> dict:
    """Method to read the alignment of a FASTA file format.

    Args:
        alignment_file_path (str): File path to the CLUSTAL alignment.

    Returns:
        dict: Dictionary with the id and sequence aligned.
    """
    alignment = AlignIO.read(open(alignment_file_path), "fasta")
    print("Alignment length %i" % alignment.get_alignment_length())
    res = {record.id: record.seq for record in alignment}
    return res


# Fórmula: MAX(n. ocorrências alelo alternativo mais frequente) / n. seqs
def calculate_alternative_allele_freq(
    entry_nucleotides: tuple, allele_ref: str, use_default_threshold: bool = True
) -> bool:
    """Method used to infer in a nucleotide should be considered a possible Single Nucleotide Polymorphism.
    Threshold used for the alternative allele is 30% (despite in the article using 15%).

    Args:
        entry_nucleotides (tuple): All the nucleotides in the alignments except for the referenced.
        allele_ref (str): Reference allele.
        use_default_threshold (bool): Indication to use the default threshold or the heterozygous threshold.

    Returns:
        bool: Referencing if the position may be a Single Nucleotide Polymorphism.
    """
    counts = dict(map(lambda x: (x, entry_nucleotides.count(x)), entry_nucleotides))
    if allele_ref in entry_nucleotides:
        del counts[allele_ref]
    ordered_list = sorted(counts.items(), key=lambda item: item[1], reverse=True)
    if not ordered_list:
        return False
    ocorrence_nuc, n_ocorrences = ordered_list[0]
    value = n_ocorrences / (len(entry_nucleotides) + 1) * 100
    if ocorrence_nuc == "-":
        return False
    if use_default_threshold:
        return True if value >= DEFAULT_THRESHOLD else False
    else:
        return (
            True
            if value >= MINIMUM_HETER_THRESHOLD and value <= MAXIMUM_HETER_THRESHOLD
            else False
        )
