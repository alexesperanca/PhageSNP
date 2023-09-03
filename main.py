import sys, logging
from utils import predict_rbp_sequences, snp_scoring, display

logging.basicConfig(level=logging.DEBUG, format="%(levelname)s: %(message)s")


def main(input_seq: str, genome_check: bool, threshold: float):
    """Main method to extract the Receptor Binding Protein sequences from the inputted sequence and uncover the inherent single-nucleotide polymorphisms (SNP).

    Args:
        input_seq (str): Sequence inputted.
        genome_check (bool): Boolean that indicates if we are analyzing a genome or not.
        threshold (float): Threshold value for the selection of candidate polymorphisms. 
    """
    predictions = {"No Details": (input_seq, "No Classification")}
    if genome_check:
        logging.info("Running Receptor Binding Protein sequences extraction.")
        predictions, _ = predict_rbp_sequences.rbp_sequences(input_seq)

    logging.info("Running polymorphisms identification.")
    filename = display.get_filename()
    for location, data in predictions.items():
        sequence, prediction = data
        snps = snp_scoring.sequence_snps(sequence, threshold)
        display.pretty_output(location, prediction, sequence, snps, filename)


if __name__ == "__main__":
    logging.info("Use --help for more informations.")
    sequence, genome_check, threshold = display.arguments_parser(sys.argv)
    main(sequence, genome_check, threshold)
