import re
from subprocess import PIPE, Popen


ALIGNMENTS_FOLDER = r"data\alignments"
CLUSTAL_EXE_PATH = r"dependencies\clustal-omega-1.2.2\clustalo.exe"
TEMP_FILE_PATH = r"data\temp.txt"


def clustering(clusters_file: str, sequences: dict):
    """Method to align all the clusters created through the CD-HIT tool.
    Alignment threshold similarity was estabilished at a minimum of 70%.

    Args:
        clusters_file (str): File of clusters.
        sequences (dict): All the sequences from the dataset.
    """
    clusters = extract_clusters(clusters_file)
    for cluster_number, list_ids in clusters.items():
        print("Aligning Cluster Number " + str(cluster_number))
        cluster_sequences = {accession_id: seq for accession_id, seq in sequences.items() if accession_id in list_ids}
        perform_alignment(f"Alignment_n{str(cluster_number)}", cluster_sequences)


def perform_alignment(file_name: str, sequences: dict):
    """Method to perform the alignment and create the correct to command for Clustal Omega operation.

    Args:
        file_name (str): File name.
        sequences (dict): Sequences to align.
    """
    create_temp_file(sequences)
    file_store = f"{ALIGNMENTS_FOLDER}\{file_name}.fasta"
    command = f"{CLUSTAL_EXE_PATH} -i {TEMP_FILE_PATH} --out {file_store}"
    run_cmd(command)


def extract_clusters(clusters_file: str) -> dict:
    """Method to read the clusters file and split clusters correctly to a dictionary.

    Args:
        clusters_file (str): Clusters file to read.

    Returns:
        dict: Dictionary with the cluster number and list of sequences.
    """
    file = open(clusters_file, "r")
    data = file.readlines()
    file.close()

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
    return clusters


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
    stdout=stdout.decode('utf-8')
    stderr=stderr.decode('utf-8')
    print(stdout)
    print(stderr)
