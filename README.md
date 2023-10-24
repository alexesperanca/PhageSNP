# PhageSNP

Tool to extract all the Receptor Binding Proteins (RBP) and uncover the inherent polymorphisms from a Staphylococcus phage genome.
It uses sequence homology to cluster similar RBPs sequences and identify existing mutations. 
Hereon, we attribute to each polymorphism a representative score through developed and widely accepted matrices.
The lower the value more impactful this alteration.

You can use the tool to analyze a complete genome sequence or a single gene sequence. "--g True" representation when looking for a genome, "--g False" otherwise.
Defaults to "--g False".

Parameters:
    --seq: Sequence string.
    --file: File path to the complete sequence. It requires the full file path and only string representation inside of it.
    --g: Parameter to check if we are analyzing a complete genome or only a sequence to uncover polymorphisms. True if genome, False otherwise.
    --t: Parameter that defines the threshold of alternative allele threshold. Higher values will reduce the number of candidate single-nucleotide polymorphisms. Therefore, we recommend to mantain it between 40 and 60. The default value is 40.

Use only one of the mentioned parameters according to your preference. Other parameters will be ignored.
