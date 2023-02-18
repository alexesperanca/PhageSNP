import yaml
from utils import data_mining


def main():
    # Read YAML file to get the configurations
    with open("config.yaml", "r") as file:
        config = yaml.safe_load(file)

    entrez_config = config["entrez"]
    database, term, email, number_seq_retrieved, keywords, genus = (
        entrez_config["database"],
        entrez_config["term"],
        entrez_config["email"],
        entrez_config["number_seq_retrieved"],
        config["keywords"],
        config["genus"],
    )

    # Search all the gene IDs
    dna_ids = data_mining.multiple_term_search(database, term, email, number_seq_retrieved)
    data_mining.filter_sequences(database, dna_ids, keywords, genus)


if __name__ == "__main__":
    main()
