import pandas as pd
import pprint
import json
from Bio import Entrez, SeqIO


PROTEINS_SAVE_FILE = "./data/rpb_proteins.txt"
DNA_SAVE_FILE = "./data/rpb_dna.txt"
EXCEL_OUTPUT_FILE = "./data/RBPs_Data.xlsx"


def multiple_entrez_search(database: str, term: str, email: str, ret_max: int):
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
    all_dna_ids = []
    while True:
        dna_ids, webenv, query_key = term_search(
            database, term, email, ret_max, webenv, query_key, retstart
        )
        retstart += ret_max
        print(
            "REPEATED ",
            any(dna_id in all_dna_ids for dna_id in dna_ids),
        )
        if not dna_ids:
            break
        all_dna_ids = all_dna_ids + dna_ids

    return all_dna_ids


def term_search(
    database: str,
    term: str,
    email: str,
    ret_max: int,
    webenv: str = None,
    query_key: int = None,
    retstart: int = 0,
) -> tuple:
    """Retrieve all gene IDs from a given search term.

    Args:
        database (str): Database to search from.
        term (str): Term of search.
        email (str): Email to associate in Entrez.
        ret_max (int): Maximum IDs retrieval.
        webenv (str, optional): Previous Entrez Web environment. Defaults to None.
        query_key (int, optional): Integer value to specify which previous UID lists have been given. Defaults to None.
        retstart (int, optional): Defines the value where to start the search results. Defaults to 0.

    Returns:
        tuple: Gene IDs retrieved, Entrez Web environment, and integer value to specify which UID lists have been given.
    """
    Entrez.email = email
    # Check https://www.ncbi.nlm.nih.gov/books/NBK25499/#chapter4.ESearch to retrieve more than 10000 IDs
    handle = Entrez.esearch(
        db=database,
        term=term,
        rettype="gb",
        retmode="text",
        retstart=retstart,
        retmax=ret_max,
        webenv=webenv,
        query_key=query_key,
        usehistory="y",
    )
    record = Entrez.read(handle)
    handle.close()
    return record["IdList"], record["WebEnv"], record["QueryKey"]


def filter_sequences(database: str, dna_ids: list, keywords: list, genus: str):
    """Get all the proteins sequences and descriptions that correspond to Receptor Binding Proteins.

    Args:
        database (str): Database to search from.
        dna_ids (list): DNA IDs retrieved.
        keywords (list): Keywords that indicate Receptor Binding Proteins.
        genus (str): Genus to filter the sequences.
    """
    # List for Excel construction
    gene_data = []

    # List for .txt files construction
    proteins_data = {}

    # Counter for error identification
    count_errors = 0

    for dna_id in dna_ids:
        try:
            handle = Entrez.efetch(db=database, id=dna_id, rettype="gb", retmode="text")
        except Exception as _:
            print("\Sequence ID Error=", dna_id)
            count_errors += 1
            continue

        # Get the genome information
        sequence_record = SeqIO.read(handle, "gb")
        annotations = sequence_record.annotations
        sequence = sequence_record.seq
        genome_id = sequence_record.id
        organism = annotations["organism"]
        phage_dna_details = annotations["molecule_type"] + " " + annotations["topology"]
        taxonomy = ", ".join(taxo for taxo in annotations["taxonomy"])

        # If we are not getting data from the desired genus, skip
        if genus not in organism.lower():
            continue

        gene_descriptions = ""
        for value in sequence_record.features:
            # If does not codify a protein, skip
            if value.type != "CDS":
                continue

            # Get the gene ID for maintenance
            gene_id = value.qualifiers.get("db_xref", None)
            if gene_id != None:
                gene_id = gene_id[0].split(":")[1]

            # Get the DNA sequence of the corresponding CDS
            start = value.location.start
            end = value.location.end
            dna_seq = sequence[start:end]

            # Get the protein information
            protein_id = value.qualifiers["protein_id"][0]
            protein_seq = value.qualifiers["translation"][0]
            gene_descriptions = ", ".join(desc for desc in value.qualifiers["product"])

            # Verify if any of the keywords exists in the description, if not continue
            if not any(keyword in gene_descriptions for keyword in keywords):
                continue

            # Save the data
            proteins_data[protein_id] = (gene_descriptions, protein_seq, dna_seq)
            info = {
                "Protein ID": protein_id,
                "Gene ID": gene_id,
                "Genome ID": genome_id,
                "Description": gene_descriptions,
                "Phage": organism,
                "Phage DNA Details": phage_dna_details,
                "Taxonomy": taxonomy,
            }
            gene_data.append(info)

            print(info)
            print("--------------------||--------------------")

    pprint.pprint(proteins_data)
    print("\nNUMBER OF ERRORS=", count_errors)
    print("\nNUMBER OF SEQUENCES=", len(gene_data))
    save_all_seqs(proteins_data)
    write_excel(gene_data)


def _get_protein_description(protein_description_data: dict):
    full_description = ""
    for key, value in protein_description_data.items():
        # Avoid "flag" key
        if key == "flag":
            continue

        # If facing the directly the recommendedName for the protein, add string
        if type(value) == dict:
            full_description += value["fullName"]["value"] + " "
            continue

        # Get "includes" and "alternativeNames" keys
        for entry in value:
            if "fullName" in entry.keys():
                full_description += entry["fullName"]["value"] + " "
            else:
                full_description += entry["recommendedName"]["fullName"]["value"] + " "
    return full_description


def _get_protein_id(proteinReferencesData: list):
    for database in proteinReferencesData:
        properties = database["properties"]
        if properties[0]["key"] == "ProteinId":
            return properties[0]["value"]


def uniprot_search(file_path: str, keywords: list, added_prot_ids: list):
    # FIXME: Finish protein verification and adding in Excel and .txt files
    # Load the data
    file = open(file_path, "r").read()
    data = json.loads(file)["results"]
    for protein_data in data:
        # Get the protein ID
        protein_id = _get_protein_id(protein_data["uniProtKBCrossReferences"])

        # If protein ID already added, continue
        if protein_id in added_prot_ids:
            print("REPEATED")
            continue

        # Get the data for protein information
        protein_description = _get_protein_description(
            protein_data["proteinDescription"]
        )
        # Verify if any of the keywords exists in the description, if not continue
        if not any(keyword in protein_description for keyword in keywords):
            continue

        print(protein_description)
        print()


def save_all_seqs(data: dict):
    """Save protein and DNA sequences in a file text.

    Args:
        data (dict): Gene information.
    """
    # Open files
    protein_file = open(PROTEINS_SAVE_FILE, "w")
    dna_file = open(DNA_SAVE_FILE, "w")

    # Write content
    for protein_id, info in data.items():
        protein_file.write(f">{protein_id} | {info[0]}\n{info[1]}\n\n")
        dna_file.write(f">{protein_id} | {info[0]}\n{info[2]}\n\n")

    # Close files
    protein_file.close()
    dna_file.close()


def write_excel(data: list):
    """Create an Excel file with the list of dictionaries passed.

    Args:
        data (list): List of dictionaries.
    """
    df = pd.DataFrame.from_dict(data)
    df.to_excel(EXCEL_OUTPUT_FILE)
