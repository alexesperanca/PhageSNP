import yaml
from utils import data_mining, data_analysis, conserved_domains, rw_data, pdb_search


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

    # Search all the data in NCBI Database
    # dna_ids = data_mining.multiple_entrez_search(database, term, email, number_seq_retrieved)
    # ncbi_info, ncbi_seqs = data_mining.entrez_dna_search(database, dna_ids, keywords, genus)

    # # Search all the data in UniProt Database
    # added_prot_ids = list(ncbi_seqs.keys())
    # added_prot_seqs = [str(seq) for seq in list(ncbi_seqs.values())[1]]
    # uniprot_info, uniprot_seqs = data_mining.uniprot_search(
    #     uniprot_file_path, keywords, added_prot_ids, added_prot_seqs, email
    # )

    # FIXME: Only saving proteins sequences
    # protein_seqs = rw_data.read_txt_file("./data/results/rpb_proteins_v03.txt")

    # added_ids = list(protein_seqs.keys())
    # sequences = list(protein_seqs.values())
    # cd_data, cd_sequences = conserved_domains.run_conserved_domains(
    #     added_ids, sequences, genus, keywords, email, data_mining._get_dna_seq
    # )
    # rw_data.save_text(cd_sequences, "w", "./data/results/cd_proteins.txt", "./data/results/cd_dna.txt")
    # rw_data.write_excel(cd_data, "./data/results/CD_Data.xlsx")
    
    # PDB Search
    pdb_search.search_pdb(pdb_querys, [], [])


if __name__ == "__main__":
    main()
