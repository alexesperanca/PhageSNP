from Bio import Entrez, SeqIO
import pprint


SEQS_SAVE_FILE = "./data/rpb_proteins.txt"


def term_search(database: str, term: str, email: str, ret_max: int = None) -> list:
    """Retrieve all gene IDs from a given search term.

    Args:
        database (str): Database to search from.
        term (str): Term of search.
        email (str): Email to associate in Entrez.
        ret_max (int, optional): Maximum IDs retrieval. Defaults to None.

    Returns:
        list: Gene IDs retrieved.
    """
    Entrez.email = email
    handle = Entrez.esearch(
        db=database, term=term, rettype="gb", retmode="text", retmax=ret_max
    )
    record = Entrez.read(handle)
    return record["IdList"]


def filter_proteins(protein_ids: list, keywords: list):
    gene_protein = {}
    for protein_id in protein_ids:
        handle = Entrez.efetch(db="protein", id=protein_id, rettype="fasta", retmode="text")
        protein_record = SeqIO.read(handle, "fasta")
        gene_descriptions = protein_record.description

        # Verify if any of the keywords exists in the description, if not continue
        if not any(keyword in gene_descriptions for keyword in keywords):
            continue
        
        gene_protein[protein_record.id] = protein_record.seq
        
        print(protein_record)
        print()
        print("--------------------||--------------------")
        print()

    pprint.pprint(gene_protein)
    save_protein_seqs(gene_protein)
    

def save_protein_seqs(data):
    file = open(SEQS_SAVE_FILE, "w")
    for protein_id, protein_seq in data.items():
        file.write("> " + protein_id + "\n" + str(protein_seq) + "\n\n")