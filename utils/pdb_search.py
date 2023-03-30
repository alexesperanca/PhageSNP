from pypdb import *
import pprint

def search_pdb(querys: list, added_ids: list, added_sequences: list):
    count = 0
    data = {}
    # found_pdbs = Query(querys[0]).search()
    
    search_operator = text_operators.ContainsPhraseOperator(value=querys[0], attribute="struct.title")
    return_type = ReturnType.ASSEMBLY
    found_pdbs = perform_search(search_operator, return_type)

    # for pdb_id in found_pdbs[:10]:
    info = get_info("pdb_id")
    imp_rows = [info["struct"]["pdbx_descriptor"], info["struct"]["title"], info["struct_keywords"]["pdbx_keywords"], info["struct_keywords"]["text"]]
    description = "; ".join(row for row in imp_rows)
    print("pdb_id", "->", description)
    if "fiber" in description:
        count += 1
        data["pdb_id"] = description
    
    print("PROTEINS:", count)
    pprint.pprint(data)