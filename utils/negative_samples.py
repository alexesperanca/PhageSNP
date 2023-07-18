from Bio import Entrez, SeqIO


# Extracted from the positive dataset
MAX_SIZE = 9255
MIN_SIZE = 73


def negative_samples_dataset(
    curr_dataset_details: list, keywords_to_avoid: list
) -> dict:
    phages_list = list(
        zip(*list(filter(lambda entry: "phage" in entry[4], curr_dataset_details)))
    )
    genome_ids, seq_accession_ids = (phages_list[2], phages_list[0])
    extract_negative_samples(genome_ids, seq_accession_ids, keywords_to_avoid)
    return


def extract_negative_samples(
    genome_ids: list, accession_ids: list, keywords_to_avoid: list
):
    res = {}
    Entrez.email = "pg45963@uminho.pt"
    for genome_id in genome_ids:
        print(genome_id)
        handle = Entrez.efetch(
            db="nucleotide", id=genome_id, rettype="gb", retmode="text"
        )
        sequence_record = SeqIO.read(handle, "gb")
        handle.close()

        for value in sequence_record.features:
            if value.type != "CDS":
                continue

            # If protein_id corresponds to one of the positive samples or has any keyword associated with it, continue
            protein_id = value.qualifiers.get("protein_id", [None])[0]
            protein_desc = value.qualifiers.get("product", [None])[0]
            if protein_id in accession_ids or any(
                keyword_to_avoid in protein_desc
                for keyword_to_avoid in keywords_to_avoid
            ):
                continue

            dna_seq = value.location.extract(sequence_record)
            res = validate_sequence(str(dna_seq), res, protein_id)
    return


def validate_sequence(dna_seq: str, added_seqs: dict, new_accession_id: str) -> dict:
    """Method to validate if a sequence should be added to the result dictionary or not.

    Args:
        dna_seq (str): DNA sequence to verify.
        added_seqs (dict): Dictionary with the IDs and sequences added.

    Returns:
        dict: Final result dictionary.
    """
    # If sequence already added or the size is not in the accepted intervals, skip
    if dna_seq in added_seqs.values() or len(dna_seq) < MIN_SIZE or len(dna_seq) > MAX_SIZE:
        return added_seqs

    # Dictionary to manipulate
    copy_dict = added_seqs.copy()
    for accession_id, added_seq in copy_dict.items():
        if dna_seq in added_seq:
            return added_seqs
        # If one of the added sequences is a truncation of the new one, we remove it and add the new
        if added_seq in dna_seq:
            added_seqs.pop(accession_id)

    added_seqs[new_accession_id] = dna_seq
    return added_seqs