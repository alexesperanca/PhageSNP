import itertools, json
from minineedle import needle


# Group division number
NUMBER_OF_GROUPS = 3
NUMBER_OF_DIVISIONS = 3


def clustering(sequences: dict) -> dict:
    """Perform multiple alignments to divide the sequences and obtain a cluster divisions by sequence similarity.
    Originates a JSON file with each 

    Args:
        sequences (dict): Sequences for clustering.

    Returns:
        dict: Final clustering.
    """
    alignments = [sequences]
    for div in range(NUMBER_OF_DIVISIONS):
        print("Division number", div + 1)
        new_list_of_seqs = []
        for seqs in alignments:
            consensus = construct_consensus(seqs)
            new_list_of_seqs = new_list_of_seqs + alignment(seqs, consensus)
        alignments = new_list_of_seqs

    res = {n + 1: list(list_seqs.keys())  for n, list_seqs in enumerate(alignments)}
    with open('./data/results/clusters.json', 'w', encoding='utf-8') as f:
        json.dump(res, f, ensure_ascii=False, indent=4)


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
