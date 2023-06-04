import itertools
from minineedle import needle


# Points attribution
KNOWN_MUTATION = 1
UNKNOWN_MUTATION = 3

# Group division number
NUMBER_OF_GROUPS = 25

# FIXME: Testing some mutations
KNOWN_MUTATIONS = {"A": "D", "K": "N"}


def labeling(sequences: dict):
    consensus = construct_consensus(sequences)
    alignments = alignment(sequences, consensus)
    res = {}
    for align in alignments:
        consensus = construct_consensus(align)
        res = res + alignment(align, consensus)
    return


def calculate_score(sequences: dict, consensus: str):
    res = {}
    for protein_id, sequence in sequences.items():
        align = needle.NeedlemanWunsch(sequence, consensus)
        matches = list(zip(*align.get_aligned_sequences()))
        score = 0
        # for match in matches:
        #     score += 
    return


def alignment(sequences: dict, consensus: str) -> list:
    sequence_scores = {}
    c = 0
    for protein_id, sequence in sequences.items():
        c += 1
        if c == 10:
            break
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
