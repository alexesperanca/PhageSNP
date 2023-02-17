from Bio import Entrez, SeqIO
import pprint


SEQS_SAVE_FILE = "./data/rpb_proteins.txt"

def multiple_term_search(database: str, term: str, email: str, ret_max: int):
    """Controller of term_search function to retrieve multiple calls.

    Args:
        database (str): Database to search from.
        term (str): Term of search.
        email (str): Email to associate in Entrez.
        ret_max (int): Maximum IDs retrieval.
    """
    webenv = None
    query_key = None
    retstart = 0
    all_protein_ids = []
    
    while True:
        protein_ids, webenv, query_key = term_search(database, term, email, ret_max, webenv, query_key, retstart)
        retstart += ret_max
        print("REPEATED ", any(protein_id in all_protein_ids for protein_id in protein_ids))
        if not protein_ids:
            break
        all_protein_ids = all_protein_ids + protein_ids

    return all_protein_ids


def term_search(database: str, term: str, email: str, ret_max: int, webenv: str = None, query_key: int = None, retstart: int = 0) -> tuple:
    """Retrieve all gene IDs from a given search term.

    Args:
        database (str): Database to search from.
        term (str): Term of search.
        email (str): Email to associate in Entrez.
        ret_max (int): Maximum IDs retrieval.
        webenv (str, optional): Previous Entrez Web environment. Defaults to None.
        query_key (int, optional): Integer value to specify which previous UID lists have been given. Defaults to None.

    Returns:
        tuple: Gene IDs retrieved, Entrez Web environment, and integer value to specify which UID lists have been given.
    """
    Entrez.email = email
    # Check https://www.ncbi.nlm.nih.gov/books/NBK25499/#chapter4.ESearch to retrieve more than 10000 IDs
    handle = Entrez.esearch(
        db=database, term=term, rettype="gb", retmode="text", retstart=retstart, retmax=ret_max, webenv=webenv, query_key=query_key, usehistory="y"
    )
    record = Entrez.read(handle)
    handle.close()
    # print(record)
    return record["IdList"], record["WebEnv"], record["QueryKey"]


def filter_proteins(protein_ids: list, keywords: list):
    """Get all the proteins sequences and descriptions that correspond to Receptor Binding Proteins.

    Args:
        protein_ids (list): Proteins IDs retrieved.
        keywords (list): Keywords that indicate Receptor Binding Proteins.
    """
    protein_data = {}
    for protein_id in protein_ids:
        handle = Entrez.efetch(db="protein", id=protein_id, rettype="fasta", retmode="text")
        
        protein_record = SeqIO.read(handle, "fasta")
        gene_descriptions = protein_record.description

        # Verify if any of the keywords exists in the description, if not continue
        if not any(keyword in gene_descriptions for keyword in keywords):
            continue
        
        protein_data[protein_record.id] = (gene_descriptions, protein_record.seq)
        
        print(protein_record)
        print("--------------------||--------------------")

    pprint.pprint(protein_data)
    save_protein_seqs(protein_data)
    

def save_protein_seqs(data: dict):
    """Save protein sequences in a file text.

    Args:
        data (dict): Protein information.
    """
    file = open(SEQS_SAVE_FILE, "w")
    for _, protein_seq in data.items():
        file.write("> " + protein_seq[0] + "\n" + str(protein_seq[1]) + "\n\n")
    file.close()