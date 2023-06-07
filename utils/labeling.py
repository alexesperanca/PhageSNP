import itertools
from minineedle import needle


# Points attribution
KNOWN_MUTATION = 1
UNKNOWN_MUTATION = 3

# Group division number
NUMBER_OF_GROUPS = 3
NUMBER_OF_DIVISIONS = 3

# FIXME: Testing some mutations
KNOWN_MUTATIONS = {"A": "D", "K": "N"}


def labeling(sequences: dict) -> dict:
    """Perform multiple alignments to divide the sequences and obtain the final labeling mutation score.

    Args:
        sequences (dict): Sequences for labeling.

    Returns:
        dict: Final sequences with scores.
    """
    alignments = [sequences]
    for div in range(NUMBER_OF_DIVISIONS):
        print("Division number", div + 1)
        new_list_of_seqs = []
        for seqs in alignments:
            consensus = construct_consensus(seqs)
            new_list_of_seqs = new_list_of_seqs + alignment(seqs, consensus)
        alignments = new_list_of_seqs

    for align in alignments:
        consensus = construct_consensus(align)
        scores = calculate_score(align, consensus)
        for protein_id, score in scores.items():
            sequences[protein_id] = (str(sequences[protein_id]), score)
    return sequences


def calculate_score(sequences: dict, consensus: str) -> dict:
    """Calculate the labeling score of the mutations encountered in the alignment.
    Each known mutations attributes the KNOWN_MUTATION score and other cases the UNKNOWN_MUTATION score.

    Args:
        sequences (dict): Sequences to calculate the global alignment score.
        consensus (str): Consensus sequence.

    Returns:
        dict: Final global alignment score of each sequence.
    """
    res = {}
    for protein_id, sequence in sequences.items():
        align = needle.NeedlemanWunsch(sequence, consensus)
        print(align)
        matches = list(zip(*align.get_aligned_sequences()))
        score = 0
        for match in matches:
            if match[0] == match[1]:
                continue
            score += (
                KNOWN_MUTATION
                if not any(aa != "-" for aa in match)
                and match[0] in KNOWN_MUTATIONS.keys()
                and KNOWN_MUTATIONS[match[0]] == match[1]
                else UNKNOWN_MUTATION
            )
        res[protein_id] = score
    return res


def alignment(sequences: dict, consensus: str) -> list:
    """Perform global alignment with Needleman-Wunsch algorithm.

    Args:
        sequences (dict): Sequences for alignment.
        consensus (str): Consensus sequence.

    Returns:
        list: Sequences divided by score interval.
    """
    sequence_scores = {}
    for protein_id, sequence in sequences.items():
        align = needle.NeedlemanWunsch(sequence, consensus)
        sequence_scores[protein_id] = abs(align.get_score())

    res = []
    max_matches = max(sequence_scores.values())
    interval_value = max_matches / NUMBER_OF_GROUPS
    for iteration in range(NUMBER_OF_GROUPS):
        prev_interval = interval_value * iteration
        interval = interval_value * (iteration + 1)
        res.append(
            {
                k: sequences[k]
                for k, v in sequence_scores.items()
                if v > prev_interval and v <= interval
            }
        )
    return [interval for interval in res if interval]


def construct_consensus(sequences: dict) -> list:
    """Construct a list of consensus amino acids with the provided sequences.

    Args:
        sequences (dict): Sequences to construct the consensus list.

    Returns:
        list: Consensus list.
    """
    sequences_to_str = [str(sequence) for sequence in sequences.values()]
    zip_aa = list(itertools.zip_longest(*sequences_to_str))

    # Get a consensus list with the most recurrent aas for each position
    res = ""
    for aas in zip_aa:
        unique_aas = list(set(aas))
        count_aas = {aa: aas.count(aa) / len(aas) * 100 for aa in unique_aas}
        sorted_count_aas = {
            k: v
            for k, v in sorted(
                count_aas.items(), key=lambda item: item[1], reverse=True
            )
            if k != None
        }
        res = res + list(sorted_count_aas)[0]
    return res
