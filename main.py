import yaml
from utils import data_mining


def main():
    # Read YAML file to get the configurations
    with open("config.yaml", "r") as file:
        config = yaml.safe_load(file)

    entrez_config = config["entrez"]
    database, term, email, number_seq_retrieved, keywords = (
        entrez_config["database"],
        entrez_config["term"],
        entrez_config["email"],
        entrez_config["number_seq_retrieved"],
        config["keywords"],
    )

    # Search all the gene IDs
    protein_ids = data_mining.term_search(database, term, email, number_seq_retrieved)
    print(data_mining.get_correct_genes(protein_ids, keywords))


if __name__ == "__main__":
    main()
