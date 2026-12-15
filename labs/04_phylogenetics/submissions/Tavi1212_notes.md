# Lab 04 — Phylogenetic Tree

## Sequences Used

10 partial COX1 (cytochrome c oxidase subunit I) mitochondrial gene sequences
retrieved from [NCBI GenBank](https://www.ncbi.nlm.nih.gov/genbank/):

| Accession  | Species                |
|------------|------------------------|
| KC694107.1 | Equus caballus         |
| PZ148507.1 | Homo sapiens           |
| OK184264.1 | Pan troglodytes        |
| KF297802.1 | Felis catus            |
| PP527103.1 | Ursus arctos           |
| PQ199711.1 | Mus musculus           |
| PQ578634.1 | Bos taurus             |
| OL589558.1 | Vulpes vulpes          |
| PQ305544.1 | Canis lupus familiaris |
| MZ061700.1 | Canis lupus            |

Sequences were aligned using Clustal Omega and trimmed to remove edge noise
before computing pairwise distances.

## Interpretation

The tree was derived from the COX1 mitochondrial gene to show the branching
and degree of relatedness of some common mammalian species. Clustering shows
how members of the same family group together, such as the Inner3 cluster which includes
canines (wolves, dogs and foxes), or Inner2 which includes primates (humans
and chimps). Interestingly, the tree places cows closer to primates than
horses, which is likely an error in the analysis (possibly a relatively small sequence size)
rather than a true evolutionary relationship.

## Phylogenetic tree vs distance matrix

A distance matrix only captures the pairwise distances between sequences in a matrix,
and while it serves as good raw data for further analysis, by itself it hardly shows any
pattern in a visual way.
A phylogenetic tree shows which species share a more recent
common ancestor, groups them into clades, and makes the relative timing
of divergence events readable at a glance. This hierarchical structure is what
allows observations like "dogs and wolves are more closely related to each
other than either is to foxes" to be made directly from the visualization,
something that would require manually comparing multiple cells in the case of
a distance matrix.