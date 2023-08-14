import math
import blosum as bl
from Bio.Seq import Seq
from collections import Counter
from Bio.Align import substitution_matrices


class SnpMatricesScores:
    def __init__(self, sequence: Seq, cluster: list[Seq], position: int):
        # Arguments
        self.sequence = sequence
        self.cluster = cluster
        self.position = position

        # Variables
        self.blosum_matrices = [45, 50, 62, 80, 90]
        self.cluster_aas = list(map(lambda x: self._get_snp_aa(x), cluster))
        self.aa = self._get_snp_aa(sequence)

    def blosum_scores(self) -> dict:
        """Method to obtain each blosum matrix substitution value.

        Returns:
            dict: Blosum matrix substitution values.
        """
        res = {}
        for blosum_matrice in self.blosum_matrices:
            res[f"Blosum {str(blosum_matrice)}"] = self._get_blosum_score(
                blosum_matrice
            )
        return res

    def pam_scores(self):
        pass

    def gonnet_score(self):
        # FIXME: Fix this
        occurence_count = Counter(self.cluster_aas)
        most_common_aa = occurence_count.most_common(1)[0][0]
        gonnet = substitution_matrices.load("GONNET")
        return gonnet[most_common_aa, self.aa]

    def get_all_scores(self):
        pass

    def _get_blosum_score(self, blosum_matrix: int) -> int:
        """Method to obtain the blosum matrix value of the given substitution.

        Args:
            blosum_matrix (int): Blosum matrix number.

        Returns:
            int: Blosum substitution value.
        """
        occurence_count = Counter(self.cluster_aas)
        most_common_aa = occurence_count.most_common(1)[0][0]
        matrix = bl.BLOSUM(blosum_matrix)
        return matrix[most_common_aa][self.aa]

    def _get_snp_aa(self, sequence: Seq) -> str:
        """Extract the altered amino acid of the DNA sequence polymorphism.

        Args:
            sequence (Seq): DNA Sequence.

        Returns:
            str: Altered amino acid.
        """
        number_removed = sequence[: self.position].count("-")
        sequence_format = str(sequence).replace("-", "")
        protein = Seq(sequence_format).translate()

        # Get the position of the SNP in the proteic sequence
        protein_pos = (self.position - number_removed) / 3
        protein_pos = (
            math.ceil(protein_pos) - 1
            if int(protein_pos) != math.ceil(protein_pos) and protein_pos >= 0
            else math.ceil(protein_pos)
        )
        return protein[max(protein_pos, 0)]
