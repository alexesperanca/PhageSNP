from os import walk
from Bio import Entrez, SeqIO
from Bio.Blast import NCBIWWW
from Bio.Blast import NCBIXML


DOWNLOAD_FOLDER_PATH = "data/download"


def extract_data_cd():
    Entrez.email = "pg45963@uminho.pt"
    accession_ids = read_accession_files()
    for accession_id in accession_ids:
        handle = Entrez.efetch(db="protein", id=accession_id, rettype="gb", retmode="text")
        sequence_record = SeqIO.read(handle, "gb")
        print(sequence_record)
        
        for value in sequence_record.features:
            print(value)
        break


def read_accession_files() -> list:
    """Read all the accession files downloaded of the conserved domains.

    Returns:
        list: Accession IDs for each protein associated with the conserved domain.
    """
    folder_files = next(walk(DOWNLOAD_FOLDER_PATH), (None, None, []))[2]
    filenames = [DOWNLOAD_FOLDER_PATH + "/" + file for file in folder_files if ".seq" in file]
    
    res = []
    for filename in filenames:
        data = open(filename, "r").readlines()
        data_formatted = list(map(lambda n: n[:-1], data))
        res = res + data_formatted
    
    return res