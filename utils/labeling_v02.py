import re
from Bio import Entrez, SeqIO
from Bio.SeqFeature import SeqFeature
import swalign


def snp_search(accession_ids: list) -> dict:
    """Main function to search for single nucleotide polymorphims (SNP) in the databases.

    Args:
        accession_ids (list): List of accession IDs.

    Returns:
        dict: All the SNPs encoutered in each accession ID.
    """
    Entrez.email = "pg45963@uminho.pt"
    res = {}
    for accession_id in accession_ids:
        variations = extract_snp_positions(accession_id)
        if not variations:
            continue
        res[accession_id] = variations
    return res


def extract_snp_positions(accession_id: str) -> dict:
    """Method to extract from NCBI single nucleotide polymorphims identificated.

    Args:
        accession_id (str): Accession ID of the sequence.

    Returns:
        dict: Polymorphisms encoutered.
    """
    res = {}
    handle = Entrez.efetch(db="protein", id=accession_id, rettype="gb", retmode="text")
    sequence_record = SeqIO.read(handle, "gb")
    handle.close()

    source_genome = sequence_record.annotations.get("db_source", None)
    if source_genome:
        genome = re.search("accession (.+)", source_genome).group(1)
        handle2 = Entrez.efetch(
            db="nucleotide", id=genome, rettype="gb", retmode="text"
        )
        sequence_record2 = SeqIO.read(handle2, "gb")
        handle2.close()

        extract = False
        for value in sequence_record2.features:
            # Extract the accession_id
            if value.type == "CDS":
                dna_seq_location = value.location
                accession_id_value = value.qualifiers.get("protein_id", [None])[0]
                extract = True if accession_id_value == accession_id else False

            # Extract the variation and position in the DNA sequence
            if extract and value.type == "variation":
                description = value.qualifiers["note"][0]
                variation_type = re.search(
                    r"Variation type: ([^;]+)", description
                ).group(1)
                if "SNP" != variation_type:
                    continue
                snp_location = value.location
                variation = re.search(r"Variations: ([^;]+)", description).group(1)
                snp_position = _extract_exact_snp_position(
                    snp_location, dna_seq_location
                )
                print("Protein:", accession_id)
                print("Genome:", genome)
                if not snp_position:
                    print("---- WARNING ----")
                    print("Locations: ", snp_location, " -- ", dna_seq_location)
                    print()
                    continue

                print("---- RES ----")
                print("Variation:", variation)
                print("Position:", snp_position)
                print(
                    "Assert Equal:", variation, "==", sequence_record2.seq[snp_position]
                )
                print()
                res[snp_position] = variation
    return res


def _extract_exact_snp_position(
    snp_location: SeqFeature, dna_location: SeqFeature
) -> int:
    """Auxiliary function to extract the exact position of the SNP.

    Args:
        snp_location (SeqFeature): SNP location in the genome.
        dna_location (SeqFeature): DNA sequence location in genome

    Returns:
        int: Final SNP position in the DNA sequence.
    """
    if snp_location.strand == 1:
        return snp_location.start - dna_location.start
    return None


#FIXME: Unfinished function, maybe not needed anymore..
def homology_tagging(dna_sequences: dict, found_snps: dict):
    # Extract the sequences surrounding all the defined SNPs
    snps_interval = {}
    for accession_id, snps in found_snps.items():
        for position, snp in snps.items():
            pos = int(position)
            dna_sequence = dna_sequences[accession_id]
            snp_interval = dna_sequence[pos - 25 : pos + 25]
            snps_interval[snp_interval] = (snp, accession_id)

    # Local alignment object creation
    match = 2
    mismatch = -1
    scoring = swalign.NucleotideScoringMatrix(match, mismatch)
    sw = swalign.LocalAlignment(scoring)

    accession_ids_to_ignore = list(found_snps.keys())
    for accession_id, dna_sequence in dna_sequences.items():
        new_snps = []
        for snp_interval, details in snps_interval.items():
            snp, accession_id_snp = details
            if accession_id in accession_ids_to_ignore:
                continue
            alignment = sw.align(snp_interval, dna_sequence)
            score = alignment.score
            if score < 80:
                continue
            print("---------- ALIGNMENT ----------")
            print(accession_id, details)
            alignment.dump()
            print()
            snp_position = alignment.q_pos + 25
    return