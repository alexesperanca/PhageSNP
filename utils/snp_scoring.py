import re, operator, os
from minineedle import needle
from Bio import AlignIO
from Bio.Seq import Seq
from subprocess import PIPE, Popen
from utils.matrice_scores import SnpMatricesScores
from utils.rw_data import read_txt_file

# Files
CLUSTAL_EXE_PATH = r"dependencies\clustal-omega-1.2.2\clustalo.exe"
TEMP_FILE_PATH = r"data\temp.txt"
CLUSTERS_FILE = r"data\clustering\clusters.clstr"
TEMP_ALIGNMENT = r"data\temp_align.fasta"

# Threshold for alignments
DEFAULT_THRESHOLD = 40

# Threshold for scoring
MAX_SCORING_THRESHOLD = 1
MIN_SCORING_THRESHOLD = -4

# Matrix Weights for 5 submatrices
W1 = 50
W2 = 25
W3 = 12.5
W4 = 7.5
W5 = 5

# Matrix Weights for 3 submatrices
W6 = 50
W7 = 30
W8 = 20

# Score Weights
S1 = 20
S2 = 15
S3 = 5


def sequence_snps(sequence: str, threshold: float, matrices: dict) -> dict:
    """Method that obtain the best cluster to insert the given sequence.
    Hereon, an alignment of the complete cluster is performed.
    Finally, its extracted all the Single-Nucleotide Polymorphism (SNP) encountered within the alignment and respective substitution score.

    Args:
        sequence (str): Sequence for analysis.
        threshold (float): Threshold value for the selection of candidate polymorphisms.
        matrices (dict): All df matrices loaded.

    Returns:
        dict: Position and score of the SNP.
    """
    global DEFAULT_THRESHOLD
    if threshold:
        DEFAULT_THRESHOLD = threshold

    samples = read_txt_file("./data/results/positive_samples.txt")
    cluster = get_best_cluster(sequence, samples)
    seqs_to_align = {
        sample_id: fix_sequence_size(samples[sample_id]) for sample_id in cluster
    } | {"Input_Sequence": fix_sequence_size(sequence)}
    perform_alignment(seqs_to_align)
    alignment = read_alignment()
    snps = extract_sequence_snps("Input_Sequence", alignment, matrices)
    return snps


def extract_sequence_snps(accession_id: str, sequences: dict, matrices: dict) -> dict:
    """Identification of the Single-Nucleotide Polymorphism (SNP) in the sequence of the accession ID after alignment with the sequences cluster alignment provided.

    Args:
        accession_id (str): Accession ID of the sequence inputted.
        sequences (dict): Sequences cluster alignment.
        matrices (dict): All df matrices loaded.

    Returns:
        dict: SNPs positions and substitutions details.
    """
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
        snp_details = get_snp_scores(ref_seq, sequences_dict.values(), idx, matrices)

        if not snp_details:
            continue

        # Get the real position of the SNP
        number_removed = ref_seq[:idx].count("-")
        res[idx - number_removed] = snp_details
    return res


def get_snp_scores(sequence: str, cluster: list, position: int, matrices: dict) -> tuple:
    """Method that obtains all the matrices scores from the SnpMatricesScores class.
    Here we consider BLOSUM and PAM matrices as the most trustworthy due to their worldwide usage and different values of sequence proximity.
    GONNET matrix is mostly used for evolutionary long distances, being based on PAM250 who behaves similarly.
    The higher the BLOSUM matrix or the lower the PAM matrix, more closely related the sequences should be -> Better for the tool in question.

    Args:
        sequence (str): Inputted aligned sequence.
        cluster (list): Cluster aligned sequences.
        position (int): Single-Nucleotide Polymorphism (SNP) position.
        matrices (dict): All df matrices loaded.

    Returns:
        tuple: Final SNP score and substitutions details.
    """
    snp = SnpMatricesScores(Seq(sequence), cluster, position, matrices)
    blosum_scores = snp.blosum_scores()
    pam_scores = snp.pam_scores()
    pfasum_scores = snp.pfasum_scores()
    vtml_scores = snp.vtml_scores()
    gonnet_score = snp.gonnet_score()
    nuc44_score = snp.nuc44_score()

    five_weight_list = [W5, W4, W3, W2, W1]
    three_weight_list = [W8, W7, W6]

    # Get BLOSUM final score
    blosum_score = 0
    for idx, blosum in enumerate(blosum_scores.keys()):
        blosum_score += blosum_scores[blosum] * five_weight_list[idx]
    blosum_score /= sum(five_weight_list)

    # Get PAM final score
    pam_score = 0
    for idx, pam in enumerate(pam_scores.keys()):
        pam_score += pam_scores[pam] * five_weight_list[idx]
    pam_score /= sum(five_weight_list)

    # Get PFASUM final score
    pfasum_score = 0
    for idx, pfasum in enumerate(pfasum_scores.keys()):
        pfasum_score += pfasum_scores[pfasum] * three_weight_list[idx]
    pfasum_score /= sum(three_weight_list)

    # Get VTML final score
    vtml_score = 0
    for idx, vtml in enumerate(vtml_scores.keys()):
        vtml_score += vtml_scores[vtml] * three_weight_list[idx]
    vtml_score /= sum(three_weight_list)

    # Calculate final value
    final_score = (
        (S1 * blosum_score)
        + (S1 * pam_score)
        + (S1 * pfasum_score)
        + (S1 * vtml_score)
        + (S2 * nuc44_score)
        + (S3 * gonnet_score)
    ) / 100

    # If greater than the threshold, ignore
    if final_score >= MAX_SCORING_THRESHOLD or final_score <= MIN_SCORING_THRESHOLD:
        return

    return (float("{:.4f}".format(final_score)), snp.get_details())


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


def fix_sequence_size(sequence: str) -> str:
    """Method to fix the sequence size if not a valid divisor of 3.

    Args:
        sequence (str): Sequence to fix.

    Returns:
        str: Fixed sequence.
    """
    rest = len(sequence) % 3
    if rest != 0:
        value = 3 - rest
        for _ in range(value):
            sequence += "N"
    return sequence
