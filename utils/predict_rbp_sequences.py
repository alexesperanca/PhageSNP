import pyrodigal, pickle, warnings
import numpy as np
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from sklearn.feature_extraction.text import CountVectorizer


warnings.filterwarnings("ignore")

OUTPUTS = {"1": "Tail Fiber", "2": "Tail Spike", "0": "No Classification"}


def rbp_sequences(genome_sequence: str) -> tuple:
    """Method to predict all the sequences present in a genome.

    Args:
        genome_sequence (str): Genome to predict the RBP sequences.

    Returns:
        tuple: Dictionary of the position, sequence, and prediction obtained. Beyond that, returns the number of analyzed ORFs.
    """
    # Get the gene sequences
    gene_sequences = get_gene_sequences(genome_sequence)

    # Load models
    model, loaded_vectorizer = load_models()

    # Get each sequence prediction
    features = extract_feature_matrix(
        list(gene_sequences.values()), loaded_vectorizer, kmer_size=5
    )
    predictions = model.predict(features)
    idx = 0
    res = {}
    for key, sequence in gene_sequences.items():
        prediction = predictions[idx]
        if prediction != "0":
            res[key] = (sequence, OUTPUTS[prediction])
        idx += 1
    return res, len(predictions)


def predict_sequence(sequence: str) -> list:
    """Method to predict an unique sequence.

    Args:
        sequence (str): Input sequence.

    Returns:
        list: Prediction.
    """
    # Load models
    model, loaded_vectorizer = load_models()

    features = extract_feature_matrix([sequence], loaded_vectorizer, kmer_size=5)
    predictions = model.predict(features)
    return {(0, len(sequence), 1): (sequence, OUTPUTS[predictions[0]])}


def load_models() -> object:
    """Method to load the SVC model and Vectorizer for the ML prediction.

    Returns:
        object: SVC model and Vectorizer object
    """
    # Load the model
    with open(r"models\SVC.pkl", "rb") as file:
        model = pickle.load(file)

    # Load the CountVectorizer model
    with open(r"models\count_vectorizer_model.pkl", "rb") as file:
        loaded_vectorizer = pickle.load(file)

    return model, loaded_vectorizer


def get_gene_sequences(genome_sequence: str) -> dict:
    """Extract the gene sequences from the inputted genome.

    Args:
        genome_sequence (str): Inputted genome to extract the gene sequences.

    Returns:
        dict: Position, strand, and gene sequence.
    """
    record = SeqRecord(Seq(genome_sequence))
    orf_finder = pyrodigal.OrfFinder()
    orf_finder.train(bytes(genome_sequence, "utf-8"))
    genes = orf_finder.find_genes(bytes(genome_sequence, "utf-8"))
    res = {}
    for pred in genes:
        location = SeqFeature(
            FeatureLocation(pred.begin - 1, pred.end, strand=pred.strand), type="CDS"
        )
        gene_seq = location.extract(record).seq
        res[(pred.begin - 1, pred.end, pred.strand)] = str(gene_seq)
    return res


def extract_feature_matrix(
    sequences: list, cv_obj: CountVectorizer, kmer_size: int = 6
) -> np.ndarray:
    """Method to extract the feature matrix of each s passed.

    Args:
        sequence (list): Sequences to predict.
        cv_obj (CountVectorizer): CountVectorizer object created when training the model.
        kmer_size (int, optional): Size of each kmer. Defaults to 6.

    Returns:
        np.ndarray: Feature matrix of the sequences.
    """
    kmers_list = [" ".join(kmers(sequence, kmer_size)) for sequence in sequences]
    return cv_obj.transform(kmers_list).toarray()


def kmers(sequence: str, kmer_size: int = 6) -> list:
    """Method to extract the kmers from the sequence using the inputted kmer_size.

    Args:
        sequence (str): Sequence to extract the kmers from.
        kmer_size (int, optional): Size of each kmer. Defaults to 6.

    Returns:
        list: List of kmers in the sequence.
    """
    return [
        sequence[pos : pos + kmer_size].lower()
        for pos in range(len(sequence) - kmer_size + 1)
    ]
