from os import walk
from Bio import Entrez, SeqIO
from typing import Callable


DOWNLOAD_FOLDER_PATH = "data/download"
HYPOTHETICAL_PROTEIN_KEYWORD = "hypothetical"
add_hypothetical = False


def run_conserved_domains(
    added_ids: list,
    added_sequences: list,
    genus: str,
    keywords: list,
    email: str,
    get_dna_seq: Callable
) -> tuple:
    """Main method to analyze several saved conserved domains.

    Args:
        added_ids (list): Protein IDs added.
        added_sequences (list): Protein sequences already added.
        genus (str): Genus organisms to filter.
        keywords (list): Keywords that the protein description should contain.
        email (str): Entrez e-mail.

    Returns:
        tuple: Important details of the protein and sequences data.
    """
    Entrez.email = email
    accession_ids = _read_accession_files()

    cd_data = []
    cd_sequences = {}
    count = 0
    for accession_id in accession_ids:
        # If already added, skip
        if accession_id in added_ids:
            continue

        # Get the data from the conserved domain
        data = extract_data_cd(accession_id, added_sequences, genus, keywords, get_dna_seq)

        # If no data returned, skip
        if not data:
            continue

        # Obtain the data
        cd_info, sequences, description = data

        # Save the information and increment in the validation lists
        cd_data.append(cd_info)
        cd_sequences[accession_id] = [description] + sequences
        added_sequences.append(sequences[0])
        added_ids.append(accession_id)
        count += 1

    return cd_data, cd_sequences


def extract_data_cd(
    accession_id: str, added_sequences: list, genus: str, keywords: list, get_dna_seq: Callable
) -> tuple:
    """Method to extract the information from a protein ID of a conserved domain.

    Args:
        accession_id (str): Protein ID from a conserved domain.
        added_sequences (list): Protein sequences already added.
        genus (str): Genus organisms to filter.
        keywords (list): Keywords that the protein description should contain.

    Returns:
        tuple: Return of the protein information, sequence, and details.
    """
    global add_hypothetical
    handle = Entrez.efetch(db="protein", id=accession_id, rettype="gb", retmode="text")
    sequence_record = SeqIO.read(handle, "gb")
    annotations = sequence_record.annotations
    description = sequence_record.description
    sequence = sequence_record.seq

    print()
    print(accession_id, "=", description)

    # If not the desired genus or sequence added, skip
    if genus.lower() not in description.lower() or (
        sequence in added_sequences
        or any(sequence in added_seq for added_seq in added_sequences)
    ):
        return

    protein_details = annotations["molecule_type"] + " " + annotations["topology"]
    taxonomy = ", ".join(taxo for taxo in annotations["taxonomy"])
    organism = annotations["organism"]

    valid_protein = False
    for value in sequence_record.features:
        # If not a a product protein, skip
        if value.type != "Protein":
            continue

        value_details = value.qualifiers.get("product", [None])[0]

        # If any keyword matches the product or if we are facing an hypothetical protein (due to the domains, will probably be a unlabelled protein)
        if value_details and any(
            keyword in value_details or keyword in description for keyword in keywords
        ):
            valid_protein = True
            add_hypothetical = True

        # If we are facing an hypothetical protein and the last analyzed was valid, we may consider it also valid
        elif add_hypothetical and HYPOTHETICAL_PROTEIN_KEYWORD in value_details:
            valid_protein = True

    if not valid_protein:
        add_hypothetical = False
        return
    
    dna_id, dna_seq = get_dna_seq(accession_id)

    info = {
        "Protein ID": accession_id,
        "Gene ID": None,
        "Genome ID": None,
        "Description": description,
        "Organism": organism,
        "Protein Details": protein_details,
        "Taxonomy": taxonomy,
    }

    print(info)
    print("--------------------||--------------------")
    return info, [sequence, dna_seq], description


def _read_accession_files() -> list:
    """Read all the accession files downloaded of the conserved domains.

    Returns:
        list: Accession IDs for each protein associated with the conserved domain.
    """
    folder_files = next(walk(DOWNLOAD_FOLDER_PATH), (None, None, []))[2]
    filenames = [
        DOWNLOAD_FOLDER_PATH + "/" + file for file in folder_files if ".seq" in file
    ]

    res = []
    for filename in filenames:
        data = open(filename, "r").readlines()
        if len(data) > 10:
            data = list(map(lambda n: n[:-1], data))
        res = res + data

    return res
