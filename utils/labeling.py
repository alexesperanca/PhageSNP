from Bio import AlignIO
from Bio.Align import AlignInfo
from typing import Callable


WRITE_TEXT_FUNC = None


def labeling(sequences: dict, write_text_func: Callable):
    global WRITE_TEXT_FUNC
    WRITE_TEXT_FUNC = write_text_func
    max_size = len(max(sequences.values(), key=lambda seq: len(seq)))

    for protein_id, sequence in sequences.items():
        n_to_increase = max_size - len(sequence)
        sequence = sequence + "".join("." for _ in range(n_to_increase))
        sequences[protein_id] = sequence

    alignments_info = wr_sequences_info(sequences)
    print(alignments_info)
    return


def wr_sequences_info(content: dict):
    temp_file = "./data/temp_file.txt"
    WRITE_TEXT_FUNC(content, temp_file, "w")
    alignments = AlignIO.read(temp_file, "fasta")
    return AlignInfo.SummaryInfo(alignments)
