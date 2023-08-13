class SnpMatricesScores:
    def __init__(self, sequence: str, cluster: list):
        self.sequence = sequence
        self.cluster = cluster

        self.blosum62 = None
        self.blosum80 = None

        # FIXME: Verify this
        self.pam = None

        self.pssm = None

    def blosum_scores(self):
        pass

    def pam_scores(self):
        pass

    def pssm_scores(self):
        pass

    def __repr__(self) -> str:
        pass

    def __str__(self) -> str:
        pass
