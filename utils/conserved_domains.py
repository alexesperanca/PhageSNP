from os import walk
from Bio import Entrez, SeqIO
from Bio.Blast import NCBIWWW
from Bio.Blast import NCBIXML


DOWNLOAD_FOLDER_PATH = "data/download"


def extract_data_cd(added_ids: list, added_sequences: list, genus: str, keywords: list):
    Entrez.email = "pg45963@uminho.pt"
    accession_ids = read_accession_files()
    for accession_id in accession_ids:
        print(accession_id)
        # If already added, skip
        if accession_id in added_ids:
            continue

        handle = Entrez.efetch(
            db="protein", id=accession_id, rettype="gb", retmode="text"
        )
        sequence_record = SeqIO.read(handle, "gb")
        annotations = sequence_record.annotations
        description = sequence_record.description
        sequence = sequence_record.seq

        # If not the desired genus or sequence added, skip
        if genus.lower() not in description.lower() or (
            sequence in added_sequences
            or any(sequence in added_seq for added_seq in added_sequences)
        ):
            continue

        protein_details = annotations["molecule_type"] + " " + annotations["topology"]
        taxonomy = ", ".join(taxo for taxo in annotations["taxonomy"])
        organism = annotations["organism"]

        valid_protein = False
        for value in sequence_record.features:
            value_details = value.qualifiers.get("note", [None])[0]
            if value_details and any(keyword in value_details for keyword in keywords):
                valid_protein = True

        if not valid_protein:
            continue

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

        break


def read_accession_files() -> list:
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
        data_formatted = list(map(lambda n: n[:-1], data))
        res = res + data_formatted

    return res
