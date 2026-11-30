"""
Exercise 1 — Building a Neighbor-Joining tree

Instructions (to follow in the lab):
1. Reuse sequences from previous labs (FASTA from Lab 2 or FASTQ→FASTA from Lab 3).
2. If you only have single-sequence FASTA files, combine at least 3 into a multi-FASTA file.
3. Save the multi-FASTA file in: data/work/<handle>/lab04/your_sequences.fasta
4. Complete the steps below:
   - load the multi-FASTA file,
   - compute the distance matrix,
   - build the NJ tree,
   - save the result in Newick format (.nwk).
"""

from pathlib import Path
from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
import matplotlib.pyplot as plt


if __name__ == "__main__":
    # 1: Load your multi-FASTA file
    fasta = Path("data/work/Tavi1212/lab04/sequences.fasta")

    # 2: Compute the distance matrix
    alignment  = AlignIO.read(fasta, "fasta")

    NON_TAXON = {"voucher", "strain", "isolate", "breed", "specimen",
             "cytochrome", "gene", "partial", "complete", "mitochondrial"}

    for record in alignment:
        parts = record.description.split()
        accession = parts[0]
        name_parts = [parts[1], parts[2]]  # genus + species always
        if len(parts) > 3 and parts[3].lower() not in NON_TAXON:
            name_parts.append(parts[3])    # add subspecies if present
        species = " ".join(name_parts)
        record.id = f"{accession} {species}"
        record.name = record.id
        record.description = ""

    calculator = DistanceCalculator("identity")
    matrix     = calculator.get_distance(alignment)


    # 3: Build the NJ tree
    constructor = DistanceTreeConstructor()
    tree = constructor.nj(matrix)


    # 4: Save the tree in Newick format
    Phylo.write(tree, "labs/04_phylogenetics/submissions/Tavi1212/tree_Tavi1212.nwk", "newick")


    # 5: Visualize the tree
    fig, ax = plt.subplots(figsize=(10, 6))
    Phylo.draw(tree, axes=ax, do_show=False)
    plt.savefig("labs/04_phylogenetics/submissions/Tavi1212/tree_Tavi1212.png", dpi=150, bbox_inches="tight")