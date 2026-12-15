# Lab 05 — Clustering

## Most suitable method

The most appropriate method of visualizing the clustering results in the
breast cancer dataset seems to be K-means clustering. The plot shows a clear
distinction between the groups expected to have benign or malignant tumors,
separated on the X axis, with a well-defined boundary between the two groups.
Hierarchical clustering gives us a look at the dataset that looks more like a
distribution, rather than creating a visible pattern that should indicate the
nature of the tumor. DBSCAN was the least useful method, as the dense benign
core and the sparse malignant region are not separated by a gap in density, so
the small clusters just chain together as eps grows. In this case, it would
also be unreasonable to choose an arbitrary value for eps and consider the
noise as malignant tumors, since the noise count is too big.

## Reflection: clustering vs. phylogenetic trees

Phylogenetic trees are built on genetic sequence data and find links based on
similarity. Clustering, on the other hand, takes a data distribution and
splits it into groups based on trait measurements. In this specific
case, a phylogenetic tree might help us see how malignant and benign tumors
branch out based on DNA data, but a more realistic way of looking for results
is to take other measurements of the growth cells and plot those results against
eachother using clustering to look for patterns.