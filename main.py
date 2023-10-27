import sys, logging, time, os
import pandas as pd
from utils import predict_rbp_sequences, snp_scoring, display

logging.basicConfig(level=logging.DEBUG, format="%(levelname)s: %(message)s")
DOWNLOAD_FOLDER = os.path.join(os.getenv("USERPROFILE"), "Downloads")
MATRICES_FOLDER_PATH = "data\matrices"
MATRICES = (
    "gonnet",
    "nuc44",
    "PAM100",
    "PAM120",
    "PAM160",
    "PAM200",
    "PAM250",
    "PFASUM31",
    "PFASUM43",
    "PFASUM60",
    "VTML20",
    "VTML80",
    "VTML160",
)


def _load_matrices() -> dict:
    """Method to load all the matrices to apply in the SNP scoring.

    Returns:
        dict: Dictionary with the loaded matrices.
    """
    res = {}
    for matrix in MATRICES:
        res[matrix] = pd.read_csv(
            f"{MATRICES_FOLDER_PATH}\{matrix}.csv", header=0, index_col=0
        )
    return res


def main(input_seq: str, genome_check: bool, threshold: float):
    """Main method to extract the Receptor Binding Protein sequences from the inputted sequence and uncover the inherent single-nucleotide polymorphisms (SNP).

    Args:
        input_seq (str): Sequence inputted.
        genome_check (bool): Boolean that indicates if we are analyzing a genome or not.
        threshold (float): Threshold value for the selection of candidate polymorphisms.
    """
    predictions = {"No Details": (input_seq, "No Classification")}
    logging.info("Running Receptor Binding Protein sequences extraction.")
    if genome_check:
        predictions, _ = predict_rbp_sequences.rbp_sequences(input_seq)
    else:
        predictions = predict_rbp_sequences.predict_sequence(input_seq)

    logging.info("Running polymorphisms identification.")
    matrices_df = _load_matrices()
    
    # Get filename
    i = 1
    while os.path.exists(f"{DOWNLOAD_FOLDER}/output_{i}.txt"):
        i += 1
    filename = f"{DOWNLOAD_FOLDER}/output_{i}.txt"

    for location, data in predictions.items():
        sequence, prediction = data
        snps = snp_scoring.sequence_snps(sequence, threshold, matrices_df)
        display.pretty_output(location, prediction, sequence, snps, filename)


if __name__ == "__main__":
    logging.info("Use --help for more informations.")
    start = time.time()
    sequence, genome_check, threshold = display.arguments_parser(sys.argv)
    main(sequence, genome_check, threshold)
    end = time.time()
    print("TIME:", end - start)
