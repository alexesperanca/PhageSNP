import itertools

# Points attribution
KNOWN_MUTATION = 1
UNKNOWN_MUTATION = 3

# Thresholds
THRESHOLD_SECOND_AA = 30
THRESHOLD_GROUP_SIZE = 50

# Group division number
NUMBER_OF_GROUPS = 2

# FIXME: Testing some mutations
KNOWN_MUTATIONS = {"A": "D", "K": "N"}


def labeling(sequences: dict):
    divided_seqs = sequences_division(sequences)
    # res = sequences
    division = list(filter(lambda x: len(x) > 5 and len(x) < 10, divided_seqs))[0]
    res = division
    # for division in divided_seqs:
    consensus = construct_consensus(division)
    print(str(consensus))
    print()
    print(alignment(division, consensus, sla=5))
    for protein_id, sequence in division.items():
        print(str(sequence))
        zipped_aas = list(itertools.zip_longest(sequence, consensus))
        value = 0
        for aas in zipped_aas:
            if aas[0] in aas[1]:
                continue
            if aas[0] in KNOWN_MUTATIONS and any(aa in aas[1] for aa in KNOWN_MUTATIONS[aas[0]]):
                value += KNOWN_MUTATION
            else:
                value += UNKNOWN_MUTATION
        # res[protein_id] = (sequences[protein_id], value)
        res[protein_id] = value
    
    # print(res)


def sequences_division(sequences: dict) -> list:
    """Divide the sequences by alignment the number maximum times possible according to the threshold size.

    Args:
        sequences (dict): Sequences to divide by similarity.

    Returns:
        list: Divided sequences.
    """
    res = [sequences]
    sizes = list(map(lambda x: len(list(x.keys())), res))
    while True:
        prev_res = res
        prev_sizes = sizes
        res = []
        for data in prev_res:
            consensus = construct_consensus(data)
            alignments = alignment(data, consensus)
            for align in alignments:
                if len(list(align.keys())) == 0:
                    continue
                res.append(align)

        # If the list of size is maintaining, we break the cycle
        sizes = list(map(lambda x: len(list(x.keys())), res))
        if prev_sizes == sizes:
            break
    print(sizes)
    return res


def alignment(sequences: dict, consensus: list, sla = None) -> list:
    """Align the sequences with the consensus and align the sequences with the closest alignment value.

    Args:
        sequences (dict): All the sequences to align.
        consensus (list): General Consensus.

    Returns:
        list: Final divided sequences according to the alignment value.
    """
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
        res.append(
            {
                k: (sequences[k] if sla == None else v)
                for k, v in dict_matches.items()
                if v > prev_interval and v <= interval
            }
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
