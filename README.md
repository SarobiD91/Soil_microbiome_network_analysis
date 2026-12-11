# Microbial Co-Abundance and Co-Occurrence Network Analysis for pesticide effect on the soil microbiome

An R workflow for identifying co-abundance modules in 16S amplicon data and
relating them to measured environmental variables.

The script runs two linked analyses. The first applies WGCNA to a filtered,
CLR-transformed OTU table to build a signed co-abundance network, cut it into
modules, and correlate the module eigengenes against environmental traits,
returning per-taxon module membership and trait significance alongside taxonomy.
The second carries a selected module forward into a correlation-based
co-occurrence network built in igraph and exported to Cytoscape.

Counts are converted to relative abundance and centered-log-ratio transformed
before network construction, to account for the compositional nature of
sequencing data.

**Requires:** WGCNA, tidyverse, compositions, igraph, RCy3

**Note:** input data are not included; file paths are placeholders.

# Microbial Co-Abundance and Co-Occurrence Network Analysis

An R workflow for identifying co-abundance modules in 16S amplicon sequencing data,
relating them to measured environmental variables, and carrying a module of interest
forward into a co-occurrence network.

## Table of Contents

- [Repository Structure](#repository-structure)
- [Requirements](#requirements)
- [Methods](#methods)
  - [Part 1: Weighted Co-Abundance Network Analysis (WGCNA)](#part-1-weighted-co-abundance-network-analysis-wgcna)
  - [Part 2: Co-Occurrence Network Construction](#part-2-co-occurrence-network-construction)
- [Input Data](#input-data)

## Repository Structure

| Path | Description |
| --- | --- |
| [`README.md`](README.md) | Project overview, repository structure and step-by-step methods |
| [`report/`](report/) | Analysis report and output figures |
| [`code/`](code/) | Analysis scripts |
| [`code/R_file.R`](code/R_file.R) | Raw R script containing the full workflow |
| [`code/Network_analysis_soil_microbiome.pdf`](code/Network_analysis_soil_microbiome.pdf) | Rendered PDF of the R script, for reading without an editor |

```
.
├── README.md
├── report/
└── code/
    ├── R_file.R
    └── Network_analysis_soil_microbiome.pdf
```

## Requirements

R, with the following packages:

| Package | Used for |
| --- | --- |
| `WGCNA` | Network construction, module detection, module-trait correlation |
| `tidyverse` / `dplyr` | Data handling |
| `compositions` | Centered log-ratio transformation |
| `igraph` | Co-occurrence network construction |
| `RCy3` | Export to Cytoscape |

Cytoscape must be running locally for the export step in Part 2.

## Methods

### Part 1: Weighted Co-Abundance Network Analysis (WGCNA)

**Step 1. Import and preprocess the OTU table.**
Read the OTU count table, move the `OTU` column to row names and transpose so that
samples are rows and taxa are columns.

**Step 2. Convert to relative abundance and transform.**
Divide each sample by its total count to give relative abundances, retain taxa above a
0.0001 relative abundance threshold, and apply a centered log-ratio (CLR)
transformation to account for the compositional nature of sequencing data.

**Step 3. Check data quality.**
Run `goodSamplesGenes()` to flag taxa or samples with excessive missingness, then
cluster samples with `hclust()` on Euclidean distance and inspect the dendrogram for
outliers.

**Step 4. Import and align metadata.**
Read the sample metadata, set the sample ID as row names and subset to the
environmental variables of interest. Visualize trait values against the sample
dendrogram with `numbers2colors()` and `plotDendroAndColors()`.

**Step 5. Select the soft-thresholding power.**
Run `pickSoftThreshold()` across a range of candidate powers using a signed network,
and choose the lowest power at which the scale-free topology fit plateaus, balancing
fit against mean connectivity.

**Step 6. Construct the network.**
Build the adjacency matrix at the chosen power, convert it to a topological overlap
matrix (TOM) with `TOMsimilarity()`, and take the dissimilarity as `1 - TOM`.

**Step 7. Detect modules.**
Cluster taxa on the TOM dissimilarity with average linkage, then cut the tree using
`cutreeDynamic()` with a minimum module size of 10, and convert the numeric labels to
colors with `labels2colors()`.

**Step 8. Merge similar modules.**
Summarize each module by its eigengene (the first principal component of the module's
expression matrix) using `moduleEigengenes()`, cluster the eigengenes, and merge
modules whose eigengenes correlate above the chosen cut height with
`mergeCloseModules()`.

**Step 9. Correlate modules with environmental traits.**
Correlate the merged module eigengenes against each environmental variable, compute
Student asymptotic p-values with `corPvalueStudent()`, and display the result as a
`labeledHeatmap()` of correlations and significance.

**Step 10. Quantify taxon-level associations.**
For every taxon, calculate module membership (its correlation with each module
eigengene) and taxa significance (its correlation with the trait of interest), with
p-values for both. Plot module membership against taxa significance for the modules
that correlate most strongly with the trait.

**Step 11. Annotate and export.**
Match taxa back to the annotation file, assemble a table of taxon ID, taxonomy, module
color, trait significance, p-value and module membership, order it by module and by
decreasing absolute trait significance, and write it to CSV.

### Part 2: Co-Occurrence Network Construction

**Step 1. Import the module of interest.**
Read the OTU table subset to the taxa belonging to the module selected in Part 1, and
transpose so that samples are rows.

**Step 2. Filter low-abundance taxa.**
Drop taxa falling below the abundance threshold.

**Step 3. Build the correlation matrix.**
Compute pairwise Pearson correlations between all retained taxa.

**Step 4. Threshold into an adjacency matrix.**
Convert correlations to a binary adjacency matrix by applying a correlation cutoff.

**Step 5. Construct the graph.**
Build an undirected, unweighted graph from the adjacency matrix with
`graph.adjacency()`, excluding self-loops.

**Step 6. Export for visualization.**
Pass the graph to Cytoscape with `createNetworkFromIgraph()` for layout and
visual inspection.

## Input Data

Input data are not included in this repository. File paths in the script are
placeholders and should be replaced with local paths. The workflow expects:

- An OTU count table with taxa as rows and samples as columns, with an `OTU` identifier column
- A sample metadata file keyed on sample ID, containing the environmental variables
- A taxonomy annotation file mapping feature IDs to taxonomic assignments

