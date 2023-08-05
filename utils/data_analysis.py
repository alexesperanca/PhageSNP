import re
from Bio.Seq import Seq
from Bio import Entrez, SeqIO


def verify_sequences(sequences: dict) -> dict:
    """Verify similar sequences and sequence truncations.

    Args:
        sequences (dict): All the sequences retrieved from the database.

    Returns:
        dict: Final dictionary of protein ID and sequence.
    """
    res = {}
    added_seqs = []

    for protein_id, sequence in sequences.items():
        # Boolean to check if we should add the sequence or not
        add = True
        sequence = str(sequence)

        # Check the other sequences
        for new_id, new_seq in sequences.items():
            new_seq = str(new_seq)
            # If the same ID, skip
            if protein_id == new_id:
                continue
            # Verify if the sequences match or is contained in other
            if re.search(sequence, new_seq):
                add = False
                # If sequence not added and not contained in other
                if new_seq not in added_seqs and not any(
                    new_seq in added_seq for added_seq in added_seqs
                ):
                    res[new_id] = new_seq
                    added_seqs.append(new_seq)
                    break
        if add:
            res[protein_id] = sequence
            added_seqs.append(sequence)
    return res


def reverse_sequences(sequences: dict) -> dict:
    """Method to reverse all the sequence that are oriented 3'->5'.

    Args:
        sequences (dict): Sequences to format.

    Returns:
        dict: Formatted sequences.
    """
    for accession_id, sequence in sequences.items():
        start_codon = sequence[:3]
        end_codon = sequence[-3:]
        if start_codon != "ATG" and end_codon == "CAT":
            sequences[accession_id] = sequence.reverse_complement()
        else:
            sequences[accession_id] = sequence
    return sequences


def recover_seqs_by_accession(hosts: dict, verified_hosts: list, missing_seqs: list):
    """Method to recover the missing sequences inputted by searching all the accession IDs corresponding to the hosts given.

    Args:
        hosts (dict): Given hosts.
        verified_hosts (list): Hosts already verified.
        missing_seqs (list): All the missing sequences to search for.
    """
    Entrez.email = "pg45963@uminho.pt"
    for host in hosts.keys():
        if host in verified_hosts:
            continue
        handle = Entrez.esearch(
            db="nucleotide", term=host, rettype="gb", retmode="text", retmax=10000
        )
        record = Entrez.read(handle)
        handle.close()
        genome_ids = record["IdList"]

        for genome_id in genome_ids:
            try:
                handle2 = Entrez.efetch(
                    db="nucleotide", id=genome_id, rettype="gb", retmode="text"
                )
            except Exception as e:
                continue
            sequence_record = SeqIO.read(handle2, "gb")
            accession_id = sequence_record.id
            handle2.close()

            for value in sequence_record.features:
                # If does not codify a protein, skip
                if value.type != "CDS":
                    continue

                protein_id = value.qualifiers.get("protein_id", [None])[0]
                if protein_id and protein_id in missing_seqs.keys():
                    location = value.location
                    try:
                        dna_seq = location.extract(sequence_record).seq
                    except Exception as e:
                        print("First error:", e)
                        new_accession = (
                            accession_id.split("NZ_")[1]
                            if "NZ_" in accession_id
                            else "NZ_" + accession_id
                        )
                        handle3 = Entrez.efetch(
                            db="nucleotide",
                            id=new_accession,
                            rettype="gb",
                            retmode="text",
                        )
                        sequence_record2 = SeqIO.read(handle3, "gb")
                        handle3.close()
                        try:
                            dna_seq = location.extract(sequence_record2).seq
                        except Exception as e:
                            print("Second error:", e)
                            continue

                    missing_seqs.pop(protein_id)
                    with open(r"/data/new_dna_missing_seqs.txt", "a") as file:
                        file.write(f">{protein_id}\n{dna_seq}\n\n")
