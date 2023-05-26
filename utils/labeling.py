import itertools

# Points attribution
UNKNOWN_MUTATION = 3
KNOWN_MUTATION = 1
THRESHOLD_SECOND_AA = 30
NUMBER_OF_GROUPS = 3


def labeling(sequences: dict):
    general_consensus = construct_consensus(sequences)
    first_alignment = alignment(sequences, general_consensus)
    print(first_alignment)
    #FIXME: Missing second alignment


def alignment(sequences: dict, consensus: list):
    dict_matches = {}
    # Get the values of matches for each sequence according to the consensus
    for protein_id, sequence in sequences.items():
        zipped_aas = list(itertools.zip_longest(sequence, consensus))
        matches = 0
        for aas in zipped_aas:
            if aas[0] in aas[1]:
                matches += 1
        dict_matches[protein_id] = matches

    res = []
    max_matches = max(dict_matches.values())
    interval_value = max_matches / NUMBER_OF_GROUPS
    for iteration in range(NUMBER_OF_GROUPS):
        prev_interval = interval_value * iteration
        interval = interval_value * (iteration + 1)
        print(iteration, prev_interval, interval)
        res.append(
            [
                {
                    k: sequences[k]
                    for k, v in dict_matches.items()
                    if v > prev_interval and v <= interval
                }
            ]
        )
    return res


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
    res = []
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

        most_recurrent_aas = [list(sorted_count_aas)[0]]
        # If the second aa has a percentage of occurrence greater than THRESHOLD_SECOND_AA, we considered it
        if len(list(sorted_count_aas)) > 1:
            second_aa = list(sorted_count_aas)[1]
            value = sorted_count_aas[second_aa]
            if value >= THRESHOLD_SECOND_AA:
                most_recurrent_aas.append(second_aa)
        res.append(most_recurrent_aas)
    return res
