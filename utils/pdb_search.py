from pypdb import *
import pprint


PDB_IDS_PATH = "data\download\pdb_ids.txt"


def search_pdb(keywords: list, added_ids: list, added_sequences: list):
    count = 0
    data = {}
    with open(PDB_IDS_PATH, "r") as file:
        found_pdbs = file.read().split(",")
        print(len(found_pdbs))
    
    # found_pdbs = Query(querys[0]).search()
    
    # search_operator = text_operators.ContainsPhraseOperator(value=querys[0], attribute="struct.title")
    # return_type = ReturnType.ASSEMBLY
    # found_pdbs = perform_search(search_operator, return_type)

    for pdb_id in found_pdbs:
        print(pdb_id)
        info = get_info(pdb_id)
        imp_rows = [info["struct"].get("pdbx_descriptor", ""), info["struct"].get("title", ""), info["struct_keywords"].get("pdbx_keywords", ""), info["struct_keywords"].get("text", "")]
        description = "; ".join(row for row in imp_rows)
        if any(keyword in description.lower() for keyword in keywords) and "staphylococcus" in description.lower():
            print("\t", description)
            count += 1
            data[pdb_id] = description
    
    pprint.pprint(data)
    print("PROTEINS:", count)