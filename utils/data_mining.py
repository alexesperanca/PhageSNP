import pandas as pd
import pprint
import json
from Bio import Entrez, SeqIO


E_VALUE_THRESH = 0.05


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


def dna_accession_search(
    database: str, dna_ids: list, keywords: list, genus: str
) -> tuple:
    """Get all the proteins sequences and descriptions that correspond to Receptor Binding Proteins with the Entrez search mechanism.

    Args:
        database (str): Database to search from.
        dna_ids (list): DNA IDs retrieved.
        keywords (list): Keywords that indicate Receptor Binding Proteins.
        genus (str): Genus to filter the sequences.

    Returns:
        tuple: List of protein information and dictionary with the Protein and DNA sequences.
    """
    # List for Excel construction
    gene_data = []

    # Dictionary for .txt files construction
    proteins_data = {}

    # Counter for error identification
    count_errors = 0

    added_sequences = []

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
            # Skip if keys not found
            if any(
                entry not in value.qualifiers.keys()
                for entry in ["product", "protein_id", "translation"]
            ):
                continue

            # Get the protein information
            protein_id = value.qualifiers["protein_id"][0]
            protein_seq = value.qualifiers["translation"][0]
            gene_descriptions = ", ".join(desc for desc in value.qualifiers["product"])

            # Verify if any of the keywords exists in the description, if not continue
            if (
                not any(keyword in gene_descriptions for keyword in keywords)
                or protein_seq in added_sequences
                or any(protein_seq in added_seq for added_seq in added_sequences)
            ):
                continue

            added_sequences.append(protein_seq)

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
    # save_text(proteins_data)
    # write_excel(gene_data)
    return gene_data, proteins_data


def uniprot_search(
    file_path: str,
    keywords: list,
    added_prot_ids: list,
    added_prot_seqs: list,
    email: str,
) -> tuple:
    """Search of the protein information and sequence from the UniProt database.

    Args:
        file_path (str): File path of the JSON UniProt details.
        keywords (list): Receptor Binding Protein suggestive keywords.
        added_prot_ids (list): Previously obtained protein IDs.
        added_prot_seqs (list): Previously obtained proteins sequences.
        email (str): Email for Entrez usage.

    Returns:
        tuple: List of protein information and dictionary with the Protein and DNA sequences.
    """
    # Load the data
    Entrez.email = email
    file = open(file_path, "r").read()
    data = json.loads(file)["results"]
    print("Total Number of Proteins Analyzed:", len(data))

    # List for Excel information condensation
    uniprot_res = []

    # Dictionary for .txt files construction
    proteins_data = {}

    # Counter for the number of protein IDs repeated
    count_rep = 0

    for protein_data in data:
        # Get the data for protein information
        protein_description = _get_protein_description(
            protein_data["proteinDescription"]
        )

        # Verify if any of the keywords exists in the description, if not continue
        if not any(keyword in protein_description for keyword in keywords):
            continue

        # Get the protein ID
        protein_id, gene_id, genome_id = _get_protein_ids_info(
            protein_data["uniProtKBCrossReferences"]
        )

        # If protein ID already added, continue
        if protein_id in added_prot_ids:
            count_rep += 1
            continue

        # Get the rest of the relevant information
        protein_seq = protein_data["sequence"]["value"]

        # If protein sequence already added, skip
        if protein_seq in added_prot_seqs or any(
            protein_seq in added_seq for added_seq in added_prot_seqs
        ):
            continue

        added_prot_seqs.append(protein_seq)

        phage = protein_data["organism"]["scientificName"]
        taxonomy = ", ".join(lineage for lineage in protein_data["organism"]["lineage"])
        _, dna_seq = _get_dna_seq(protein_id)

        # Save the data
        proteins_data[protein_id] = (protein_description, protein_seq, dna_seq)
        info = {
            "Protein ID": protein_id,
            "Gene ID": gene_id,
            "Genome ID": genome_id,
            "Description": protein_description,
            "Phage": phage,
            "Phage DNA Details": None,
            "Taxonomy": taxonomy,
        }
        uniprot_res.append(info)

        print(info)
        print("--------------------||--------------------")

    print("NUMBER OF REPEATED PROTEIN IDs:", count_rep)
    print("TOTAL OF SEQUENCES:", len(uniprot_res))

    # Save the sequences
    # save_text(proteins_data, "a")

    return uniprot_res, proteins_data


def _get_dna_seq(protein_id: str) -> tuple:
    """Search for the DNA Sequence and ID through the protein ID found. Efetch the protein ID information and get the coding details. Hereon, efetch the DNA details and retrieve the DNA ID and sequence.

    Args:
        protein_id (str): Protein ID

    Returns:
        tuple: DNA ID and DNA sequence.
    """
    # Efetch the protein ID details
    handle = Entrez.efetch(db="protein", id=protein_id, rettype="gb", retmode="text")
    sequence_record = SeqIO.read(handle, "gb")
    coded_by = None
    for value in sequence_record.features:
        # If does not codify a protein, skip
        if value.type != "CDS":
            continue
        coded_by = value.qualifiers["coded_by"]
    
    return _get_coded_by_info(coded_by)


def _get_coded_by_info(coded_by: str) -> tuple:
    # If no data found, skip
    if not coded_by:
        return None, None

    # Get the DNA information and sequence positions
    dna_id = coded_by[0].split(":")[0]
    seq_idx = coded_by[0].split(":")[1]
    start_idx, end_idx = seq_idx.split("..")

    # If the string obtained has this word, we get only the ID
    if "complement" in dna_id:
        dna_id = dna_id.split("(")[1]
        end_idx = end_idx.split(")")[0]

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


def _get_protein_description(protein_description_data: dict) -> str:
    """Get the protein description of the dictionary protein information.

    Args:
        protein_description_data (dict): Dictionary protein information.

    Returns:
        str: Protein description string.
    """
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


def _get_protein_ids_info(proteinReferencesData: list) -> tuple:
    """Get the protein ID, gene ID, and genome ID from the list protein information.

    Args:
        proteinReferencesData (list): List protein information.

    Returns:
        tuple: Protein ID, Gene ID and Genome ID.
    """
    protein_id = None
    gene_id = None
    genome_id = None
    for database in proteinReferencesData:
        # Get the gene ID
        if database["database"] == "GeneID":
            gene_id = database["id"]
            continue

        # Get the genome ID
        if database["database"] == "RefSeq":
            # Probably only 1 genome associated in the properties, then we get the first member
            genome_id = database["properties"][0]["value"]
            continue

        # Search for the protein ID
        properties = database["properties"]
        if properties[0]["key"] == "ProteinId":
            protein_id = properties[0]["value"]

    # If genome_id not found through the desired way, we get the ID associated to the EMBL
    if not genome_id:
        genome_id = proteinReferencesData[0]["id"]

    return protein_id, gene_id, genome_id


def protein_accession_search(
    database: str,
    accession_file_path: str,
    keywords: list,
    added_prot_ids: list,
    added_prot_seqs: list,
    email: str,
) -> tuple:
    """Get all the proteins sequences and descriptions that correspond to Receptor Binding Proteins with the Entrez search mechanism.
    No need for genus filtering since these sequences were filtered directly in the NCBI Search.

    Args:
        database (str): Database to search from.
        accession_file_path (str): Path for the accession IDs.
        keywords (list): Keywords that indicate Receptor Binding Proteins.
        added_prot_ids (list): Previously obtained protein IDs.
        added_prot_seqs (list): Previously obtained proteins sequences.
        email (str): Email for Entrez usage.

    Returns:
        tuple: List of protein information and dictionary with the Protein and DNA sequences.
    """
    Entrez.email = email

    # Read file
    with open(accession_file_path, "r") as file:
        protein_accession_list = list(
            map(lambda accession_id: accession_id[:-1], file.readlines())
        )

    # List for Excel construction
    gene_data = []

    count_errors = 0
    count_dna_missing = 0

    # Dictionary for .txt files construction
    proteins_data = {}

    added_sequences = added_prot_seqs

    for protein_id in protein_accession_list:
        print(protein_id)
        if protein_id in added_prot_ids:
            continue

        try:
            handle = Entrez.efetch(
                db=database, id=protein_id, rettype="gb", retmode="text"
            )
        except Exception as _:
            print("\Sequence ID Error=", protein_id)
            count_errors += 1
            continue

        # Get the genome information
        sequence_record = SeqIO.read(handle, "gb")
        annotations = sequence_record.annotations
        sequence = sequence_record.seq
        description = sequence_record.description
        organism = annotations["organism"]
        phage_dna_details = annotations["topology"]
        taxonomy = ", ".join(taxo for taxo in annotations["taxonomy"])

        gene_descriptions = description
        for value in sequence_record.features:
            if value.type != "CDS":
                continue

            # Get the protein info
            elif value.type == "Protein":
                gene_descriptions = (
                    gene_descriptions + "; " + value.qualifiers.get("product", [[]])[0]
                )
                continue

            coded_by = value.qualifiers["coded_by"]

        print("\t", gene_descriptions)

        # Verify if any of the keywords exists in the description, if not continue
        if (
            not any(keyword in gene_descriptions for keyword in keywords)
            or sequence in added_sequences
            or any(sequence in added_seq for added_seq in added_sequences)
        ):
            continue

        added_sequences.append(sequence)

        _, dna_seq = _get_coded_by_info(coded_by)

        if not dna_seq:
            count_dna_missing += 1

        # Save the data
        proteins_data[protein_id] = (description, sequence, dna_seq)
        info = {
            "Protein ID": protein_id,
            "Gene ID": None,
            "Genome ID": None,
            "Description": description,
            "Phage": organism,
            "Phage DNA Details": phage_dna_details,
            "Taxonomy": taxonomy,
        }
        gene_data.append(info)

        print("\t", info)

    pprint.pprint(proteins_data)
    print("\nNUMBER OF ERRORS", count_errors)
    print("NUMBER OF SEQS MISSING DNA SEQ=", count_dna_missing)
    print("NUMBER OF SEQUENCES=", len(gene_data))
    return gene_data, proteins_data
