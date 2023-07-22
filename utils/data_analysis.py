import re
from Bio.Seq import Seq


def verify_sequences(sequences: dict) -> dict:
    """Verify similar sequences and sequence truncations.

    Args:
        sequences (dict): All the sequences retrieved from the database.

    Returns:
        dict: Final dictionary of protein ID and sequence.
    """
    res = {}
    added_seqs = []

    for protein_id, sequence in sequences.items():
        # Boolean to check if we should add the sequence or not
        add = True
        sequence = str(sequence)

        # Check the other sequences
        for new_id, new_seq in sequences.items():
            new_seq = str(new_seq)
            # If the same ID, skip
            if protein_id == new_id:
                continue
            # Verify if the sequences match or is contained in other
            if re.search(sequence, new_seq):
                add = False
                # If sequence not added and not contained in other
                if new_seq not in added_seqs and not any(
                    new_seq in added_seq for added_seq in added_seqs
                ):
                    res[new_id] = new_seq
                    added_seqs.append(new_seq)
                    break
        if add:
            res[protein_id] = sequence
            added_seqs.append(sequence)
    return res


def reverse_sequences(sequences: dict) -> dict:
    """Method to reverse all the sequence that are oriented 3'->5'.

    Args:
        sequences (dict): Sequences to format.

    Returns:
        dict: Formatted sequences.
    """
    for accession_id, sequence in sequences.items():
        start_codon = sequence[:3]
        end_codon = sequence[-3:]
        if start_codon != "ATG" and end_codon == "CAT":
            sequences[accession_id] = sequence.reverse_complement()
        else:
            sequences[accession_id] = sequence
    return sequences
