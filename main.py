import yaml, json
from os import walk
from utils import (
    clustering,
    data_mining,
    data_analysis,
    conserved_domains,
    rw_data,
    labeling_v02,
    snp_detection_dataset,
    negative_samples,
    predict_rbp_sequences,
    snp_scoring,
)


def main():
    # Read YAML file to get the configurations
    with open("config.yaml", "r") as file:
        config = yaml.safe_load(file)

    entrez_config = config["entrez"]
    uniprot_config = config["uniprot"]
    (
        database,
        term,
        email,
        number_seq_retrieved,
        keywords,
        genus,
        uniprot_file_path,
    ) = (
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
    # ncbi_info, ncbi_seqs = data_mining.dna_accession_search(database, dna_ids, keywords, genus)

    # # Search all the data in UniProt Database
    # added_prot_ids = list(ncbi_seqs.keys())
    # added_prot_seqs = [str(seq) for seq in list(ncbi_seqs.values())[1]]
    # uniprot_info, uniprot_seqs = data_mining.uniprot_search(
    #     uniprot_file_path, keywords, added_prot_ids, added_prot_seqs, email
    # )

    # protein_seqs = rw_data.read_txt_file("./data/results/rpb_proteins_v04.txt")

    # added_ids = list(protein_seqs.keys())
    # added_sequences = list(protein_seqs.values())

    # # Get the data from chosen conserved domains and PFAMs
    # cd_data, cd_sequences = conserved_domains.run_conserved_domains(
    #     added_ids, added_sequences, genus, keywords, email, data_mining._get_dna_seq
    # )
    # rw_data.save_text(cd_sequences, "w", "./data/results/cd_proteins.txt", "./data/results/cd_dna.txt")
    # rw_data.write_excel(cd_data, "./data/results/CD_Data.xlsx")

    # Read the file for Accession List IDs
    # data, sequences = data_mining.protein_accession_search(
    #     "protein",
    #     "data\download\proteins_AccessionList.seq",
    #     keywords,
    #     added_ids,
    #     added_sequences,
    #     email,
    # )
    # rw_data.save_text(
    #     sequences,
    #     "w",
    #     "./data/results/rpb_proteins_v05.txt",
    #     "./data/results/rpb_dna_v05.txt",
    # )
    # rw_data.write_excel(data, "./data/results/AccessionList_Data.xlsx")

    # with open('./data/results/labeling_v02.json', 'w', encoding='utf-8') as f:
    #     json.dump(result, f, ensure_ascii=False, indent=4)
    # with open("./data/results/labeling_v02.json", "r", encoding="utf-8") as f:
    #     json_data = json.loads(f.read())

    # labeling_v02.homology_tagging(dna_seqs, json_data)

    positive_samples = rw_data.read_txt_file("./data/results/positive_samples.txt")
    # clustering.clustering(r"data\clustering\clusters.clstr", positive_samples)

    # path_to_alignments = r"data\alignments"
    # filenames = [f"{path_to_alignments}\{filename}" for filename in next(walk(path_to_alignments), (None, None, []))[2]]
    # snp_detection_dataset.dataset_construction(filenames)

    # negative_samples.negative_samples_dataset(rw_data.read_excel_file(r"data\results\RBPs_Data_v05.xlsx"), keywords)

    # reversed_seqs = data_analysis.reverse_sequences(rw_data.read_txt_file(r"data\results\negative_samples.txt"))
    # rw_data.save_text_alignments(reversed_seqs, r"data\results\negative_samples.txt")
    
    snp_scoring.sequence_snps("AAACTAGGACTACGGGAGCAA", positive_samples)

if __name__ == "__main__":
    main()
