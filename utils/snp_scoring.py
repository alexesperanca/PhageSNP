import re, operator, os
from minineedle import needle
from Bio import AlignIO
from Bio.Seq import Seq
from subprocess import PIPE, Popen
from utils.matrice_scores import SnpMatricesScores


# Files
CLUSTAL_EXE_PATH = r"dependencies\clustal-omega-1.2.2\clustalo.exe"
TEMP_FILE_PATH = r"data\temp.txt"
CLUSTERS_FILE = r"data\clustering\clusters.clstr"
TEMP_ALIGNMENT = r"data\temp_align.fasta"

# Thresholds for alignments
DEFAULT_THRESHOLD = 30
MINIMUM_HETER_THRESHOLD = 40
MAXIMUM_HETER_THRESHOLD = 60

# Matrix Weights
W1 = 50
W2 = 25
W3 = 12.5
W4 = 7.5
W5 = 5

# Score Weights
S1 = 30
S2 = 30
S3 = 20
S4 = 10


def sequence_snps(sequence: str, samples: dict):
    cluster = get_best_cluster(sequence, samples)
    seqs_to_align = {sample_id: samples[sample_id] for sample_id in cluster} | {
        "Input_Sequence": sequence
    }
    perform_alignment(seqs_to_align)
    alignment = read_alignment()
    snps = extract_sequence_snps("Input_Sequence", alignment)
    return


def extract_sequence_snps(accession_id: str, sequences: dict) -> dict:
    res = {}
    sequences_dict = sequences.copy()
    ref_seq = sequences_dict.pop(accession_id)
    agrouped_nucleotides = list(zip(*sequences.values()))
    for idx, nucleotide in enumerate(ref_seq):
        entry_nucleotides = agrouped_nucleotides[idx]

        # Verify if it is a snp candidate
        if (
            not calculate_alternative_allele_freq(entry_nucleotides, nucleotide)
            or nucleotide == "-"
        ):
            continue

        # Score parameters
        snp_scores = get_snp_scores(ref_seq, sequences_dict.values(), idx)
        res[idx] = snp_scores
    return res


def get_snp_scores(sequence: str, cluster: list, position: int):
    """Method that obtains all the matrices scores from the SnpMatricesScores class.
    Here we consider BLOSUM and PAM matrices as the most trustworthy due to their worldwide usage and different values of sequence proximity.
    GONNET matrix is mostly used for evolutionary long distances, being based on PAM250 who behaves similarly.
    The higher the BLOSUM matrix or the lower the PAM matrix, more closely related the sequences should be -> Better for the tool in question.

    Args:
        sequence (str): _description_
        cluster (list): _description_
        position (int): _description_
    """
    snp = SnpMatricesScores(Seq(sequence), cluster, position)
    print(snp.get_all_scores())
    return


def get_best_cluster(sequence: str, samples: dict) -> list:
    """Method to select the cluster where the sequence has the most similarity with.

    Args:
        sequence (str): Input sequence.
        samples (dict): Dataset sequences.

    Returns:
        list: Best cluster.
    """
    clusters = extract_clusters(CLUSTERS_FILE)
    scores = {}
    for cluster_number, data in clusters.items():
        _, main_seq_id = data
        main_seq = samples[main_seq_id]

        # Use global alignment to verify which cluster should the sequence be inserted to
        alignment = needle.NeedlemanWunsch(main_seq, sequence)
        alignment.align()

        # Get the score
        scores[cluster_number] = alignment.get_score()

    # Get the best cluster
    best_cluster_number = max(scores.items(), key=operator.itemgetter(1))[0]
    return clusters[best_cluster_number][0]


def extract_clusters(clusters_file: str) -> dict:
    """Method to read the clusters file and split clusters correctly to a dictionary.

    Args:
        clusters_file (str): Clusters file to read.

    Returns:
        dict: Dictionary of each cluster's list of sequences and main sequence.
    """
    file = open(clusters_file, "r")
    data = file.readlines()
    file.close()

    cluster_main_seq = {}
    clusters = {}
    cluster = -1
    for line in data:
        if ">Cluster" in line:
            cluster += 1
            clusters[cluster] = []
            continue
        match = re.search(r">[^...]+", line).group() + ".1"
        list_to_add = clusters[cluster]
        list_to_add.append(match[1:])

        # Identify the "main" sequence
        if "*" in line:
            cluster_main_seq[cluster] = match[1:]

    # Filter the datasets by the number of sequences inside each cluster
    res = {k: (v, cluster_main_seq[k]) for k, v in clusters.items() if len(v) > 3}
    return res


# Fórmula: MAX(n. ocorrências alelo alternativo mais frequente) / n. seqs
def calculate_alternative_allele_freq(
    entry_nucleotides: tuple, allele_ref: str
) -> bool:
    """Method used to infer in a nucleotide should be considered a possible Single Nucleotide Polymorphism.
    Threshold used for the alternative allele is 30% (despite in the article using 15%).

    Args:
        entry_nucleotides (tuple): All the nucleotides in the alignments except for the referenced.
        allele_ref (str): Reference allele.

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
    return True if value >= DEFAULT_THRESHOLD else False


def read_alignment() -> dict:
    """Method to read the alignment of a FASTA file format.

    Returns:
        dict: Dictionary with the id and sequence aligned.
    """
    alignment = AlignIO.read(open(TEMP_ALIGNMENT), "fasta")
    print("Alignment length %i" % alignment.get_alignment_length())
    res = {record.id: record.seq for record in alignment}

    # Delete the files
    os.remove(TEMP_FILE_PATH)
    os.remove(TEMP_ALIGNMENT)
    return res


def perform_alignment(sequences: dict):
    """Method to perform the alignment and create the correct to command for Clustal Omega operation.

    Args:
        sequences (dict): Sequences to align.
    """
    create_temp_file(sequences)
    command = f"{CLUSTAL_EXE_PATH} -i {TEMP_FILE_PATH} --out {TEMP_ALIGNMENT}"
    run_cmd(command)


def create_temp_file(sequences: dict):
    """Method to create a temporary file with the sequences to align.

    Args:
        sequences (dict): Sequences to align.
    """
    temp_file = open(TEMP_FILE_PATH, "w")

    # Write content
    for accession_id, seq in sequences.items():
        temp_file.write(f">{accession_id}\n{seq}\n\n")

    # Close files
    temp_file.close()


def run_cmd(command: str):
    """Method to run in the CMD the command argument provided.

    Args:
        command (str): Command to run in the CMD.
    """
    stream = Popen(command, shell=True, stdout=PIPE, stderr=PIPE)
    stdout, stderr = stream.communicate()
    stdout = stdout.decode("utf-8")
    stderr = stderr.decode("utf-8")
    print(stdout)
    print(stderr)
