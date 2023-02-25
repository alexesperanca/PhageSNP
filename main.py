import yaml
from utils import data_mining, read_file, data_analysis


def main():
    # Read YAML file to get the configurations
    with open("config.yaml", "r") as file:
        config = yaml.safe_load(file)

    entrez_config = config["entrez"]
    uniprot_config = config["uniprot"]
    database, term, email, number_seq_retrieved, keywords, genus, uniprot_file_path = (
        entrez_config["database"],
        entrez_config["term"],
        entrez_config["email"],
        entrez_config["number_seq_retrieved"],
        config["keywords"],
        config["genus"],
        uniprot_config["file_query_path"],
    )

    # # Search all the data in NCBI Database
    # dna_ids = data_mining.multiple_entrez_search(database, term, email, number_seq_retrieved)
    # ncbi_info, ncbi_seqs = data_mining.filter_sequences(database, dna_ids, keywords, genus)

    # # Search all the data in UniProt Database
    # added_prot_ids = list(ncbi_seqs.keys())
    # uniprot_info, uniprot_seqs = data_mining.uniprot_search(
    #     uniprot_file_path, keywords, added_prot_ids, email
    # )
    
    # # Join all the information and write the Excel
    # all_info = ncbi_info + uniprot_info
    # data_mining.write_excel(all_info)
    
    # # Join all the sequences data
    # all_seqs = {**ncbi_seqs, **uniprot_seqs}
    # data_mining.save_text(all_seqs)
    
    prot_seqs = read_file.read_txt_file("C:\\Users\\alexa\\Desktop\\FACULDADE\\Mestrado\\2ano\\Tese\\PhageSNP\\data\\rpb_proteins.txt")
    data_analysis.verify_sequences(prot_seqs)


if __name__ == "__main__":
    main()
