import re
from Bio import Entrez, SeqIO
from Bio.SeqFeature import SeqFeature

def labeling(accession_ids: list):
    Entrez.email = "pg45963@uminho.pt"
    res = {}
    res_warnings = []
    for accession_id in accession_ids:
        variations, warnings = extract_snp_positions(accession_id)
        res_warnings = res_warnings + warnings
        if not variations:
            continue
        res[accession_id] = variations
    print("\n\nWARNINGS:\n", res_warnings)
    return res

def extract_snp_positions(accession_id: str):
    """_summary_

    Args:
        accession_id (str): _description_

    Returns:
        _type_: _description_
    """
    res = {}
    warnings = []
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
                snp_position = extract_exact_snp_position(
                    snp_location, dna_seq_location
                )
                print("Protein:", accession_id)
                print("Genome:", genome)
                if not snp_position:
                    warnings.append((accession_id, genome))
                    print("---- WARNING ----")
                    print("Locations: ", snp_location, " -- ", dna_seq_location)
                    print()
                    continue
                
                print("---- RES ----")
                print("Variation:", variation)
                print("Position:", snp_position)
                print("Assert Equal:", variation, "==", sequence_record2.seq[snp_position])
                print()
                res[snp_position] = variation

    return res, warnings


def extract_exact_snp_position(
    snp_location: SeqFeature, dna_location: SeqFeature
) -> int:
    if snp_location.strand == 1:
        return snp_location.start - dna_location.start
    return None
