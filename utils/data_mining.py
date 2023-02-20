from Bio import Entrez, SeqIO
import pandas as pd
import pprint


PROTEINS_SAVE_FILE = "./data/rpb_proteins_v02.txt"
DNA_SAVE_FILE = "./data/rpb_dna_v02.txt"
EXCEL_OUTPUT_FILE = "./data/RBPs_Data_v02.xlsx"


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


def filter_sequences(database: str, protein_ids: list, keywords: list, genus: str):
    """Get all the proteins sequences and descriptions that correspond to Receptor Binding Proteins.

    Args:
        database (str): Database to search from.
        protein_ids (list): Protein IDs retrieved.
        keywords (list): Keywords that indicate Receptor Binding Proteins.
        genus (str): Genus to filter the sequences.
    """
    # List for Excel construction
    gene_data = []

    # List for .txt files construction
    seqs_data = {}

    # Counter for error identification
    count_errors = 0

    for protein_id in protein_ids:
        try:
            handle = Entrez.efetch(
                db=database, id=protein_id, rettype="gb", retmode="text"
            )
        except Exception as _:
            print("\Protein ID Error=", protein_id)
            count_errors += 1
            continue

        # Get the sequence record
        sequence_record = SeqIO.read(handle, "gb")

        # Obtain the import information
        annotations = sequence_record.annotations
        final_protein_id = sequence_record.id
        protein_seq = sequence_record.seq
        description = sequence_record.description
        organism = annotations["organism"]
        taxonomy = ", ".join(taxo for taxo in annotations["taxonomy"])

        # If we are not getting data from the desired genus, skip
        # Verify if any of the keywords exists in the description, if not continue
        if genus not in organism.lower() or not any(
            keyword in description for keyword in keywords
        ):
            continue

        for value in sequence_record.features:
            # If does not codify a protein, skip
            if value.type == "CDS":
                # Get the DNA ID and sequence
                dna_id, dna_seq = get_dna_sequence(value.qualifiers["coded_by"])

            # Obtain the Phage host
            elif value.type == "source":
                host = value.qualifiers.get("host", [None])[0]

        # If no DNA info, skip
        if not dna_id or not dna_seq:
            print("Error in DNA info search.")
            continue

        # Save the data
        seqs_data[final_protein_id] = (description, protein_seq, dna_seq)
        info = {
            "Protein ID": final_protein_id,
            "Genome ID": dna_id,
            "Description": description,
            "Phage": organism,
            "Taxonomy": taxonomy,
            "Host": host,
        }
        gene_data.append(info)

        print(info)
        print("--------------------||--------------------")

    pprint.pprint(seqs_data)
    print("\nNUMBER OF ERRORS:", count_errors)
    print("\nNUMBER OF SEQUENCES:", len(gene_data))
    save_protein_seqs(seqs_data)
    write_excel(gene_data)


def get_dna_sequence(gb_info: list) -> tuple:
    """Get the DNA sequence from the information obtained by the GenBank.

    Args:
        gb_info (list): GenBank information.

    Returns:
        tuple: DNA ID and DNA sequence.
    """
    # Get the DNA information and sequence positions
    dna_id = gb_info[0].split(":")[0]
    seq_idx = gb_info[0].split(":")[1]
    start_idx, end_idx = seq_idx.split("..")

    # Search for the ID
    try:
        handle = Entrez.efetch(
            db="nucleotide", id=dna_id, rettype="fasta", retmode="text"
        )
    except Exception as e:
        print("\DNA ID Error=", dna_id)
        return None, None

    sequence_record = SeqIO.read(handle, "fasta")
    return dna_id, sequence_record.seq[int(start_idx) : int(end_idx)]


def save_protein_seqs(data: dict, write_type: str = "w"):
    """Save protein and DNA sequences in a file text.

    Args:
        data (dict): Gene information.
        write_type (str): Writing type of the text. Defaults to "w".
    """
    assert write_type in ["w", "a"], "Writing type defined invalid."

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
