import yaml
from utils import data_mining, data_analysis, conserved_domains, rw_data


def main():
    # Read YAML file to get the configurations
    with open("config.yaml", "r") as file:
        config = yaml.safe_load(file)

    entrez_config = config["entrez"]
    uniprot_config = config["uniprot"]
    pdb_config = config["pdb"]
    (
        database,
        term,
        email,
        number_seq_retrieved,
        keywords,
        genus,
        uniprot_file_path,
        pdb_querys,
    ) = (
        entrez_config["database"],
        entrez_config["term"],
        entrez_config["email"],
        entrez_config["number_seq_retrieved"],
        config["keywords"],
        config["genus"],
        uniprot_config["file_query_path"],
        pdb_config["querys"],
    )

    # # Search all the data in NCBI Database
    # dna_ids = data_mining.multiple_entrez_search(database, term, email, number_seq_retrieved)
    # ncbi_info, ncbi_seqs = data_mining.dna_accession_search(database, dna_ids, keywords, genus)

    # # Search all the data in UniProt Database
    # added_prot_ids = list(ncbi_seqs.keys())
    # added_prot_seqs = [str(seq) for seq in list(ncbi_seqs.values())[1]]
    # uniprot_info, uniprot_seqs = data_mining.uniprot_search(
    #     uniprot_file_path, keywords, added_prot_ids, added_prot_seqs, email
    # )

    # FIXME: Only saving proteins sequences
    protein_seqs = rw_data.read_txt_file("./data/results/rpb_proteins_v04.txt")

    added_ids = list(protein_seqs.keys())
    added_sequences = list(protein_seqs.values())

    # # Get the data from chosen conserved domains and PFAMs
    # cd_data, cd_sequences = conserved_domains.run_conserved_domains(
    #     added_ids, added_sequences, genus, keywords, email, data_mining._get_dna_seq
    # )
    # rw_data.save_text(cd_sequences, "w", "./data/results/cd_proteins.txt", "./data/results/cd_dna.txt")
    # rw_data.write_excel(cd_data, "./data/results/CD_Data.xlsx")

    # Read the file for Accession List IDs
    data, sequences = data_mining.protein_accession_search(
        "protein",
        "data\download\proteins_AccessionList.seq",
        keywords,
        added_ids,
        added_sequences,
        email,
    )
    rw_data.save_text(
        sequences,
        "w",
        "./data/results/rpb_proteins_v05.txt",
        "./data/results/rpb_dna_v05.txt",
    )
    rw_data.write_excel(data, "./data/results/AccessionList_Data.xlsx")


if __name__ == "__main__":
    # main()
    from Bio.Seq import Seq
    from Bio import Entrez, SeqIO

    file_path = r"data\results\rpb_dna_v05.txt"
    dna_seqs = rw_data.read_txt_file(file_path)

    seqs_filtered = {id: seq for id, seq in dna_seqs.items() if str(seq) == "None"}
    Entrez.email = "pg45963@uminho.pt"
    for protein_id in seqs_filtered.keys():
        handle = Entrez.esearch(
            db="genome",
            term="Staphylococcus aureus",
            rettype="gb",
            retmode="text",
        )
        record = Entrez.read(handle)
        # genome_id = record["IdList"][0]
        # handle2 = Entrez.efetch(db='nucleotide', id=genome_id, rettype="gb", retmode="text")
        # sequence_record = SeqIO.read(handle2, "gb")
        # print(sequence_record)
        # for value in sequence_record.features:
        #     # If does not codify a protein, skip
        #     # if value.type != "CDS":
        #     #     continue
        #     print(value)
        # break
