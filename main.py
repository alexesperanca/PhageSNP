import yaml
from utils import data_mining, read_file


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
        uniprot_config["file_query_path"]
    )

    # Search all the gene IDs and save data
    # dna_ids = data_mining.multiple_entrez_search(database, term, email, number_seq_retrieved)
    # data_mining.filter_sequences(database, dna_ids, keywords, genus)

    
    excel_data = read_file.read_excel_file("data\\RBPs_Data.xlsx")
    added_prot_ids = list(zip(*(excel_data)))[1]
    uniprot_data = data_mining.uniprot_search(uniprot_file_path, keywords, added_prot_ids, email)
    # read_file.read_txt_file("data\\rpb_proteins.txt")


if __name__ == "__main__":
    main()
