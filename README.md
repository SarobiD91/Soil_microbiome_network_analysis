# Soil_microbiome_network_analysis
R workflow for microbial co-abundance and co-occurrence network analysis of 16S amplicon data. Applies CLR transformation to handle compositionality, builds a signed WGCNA network, cuts it into taxon modules, and correlates module eigengenes with environmental traits. A selected module is carried into an igraph co-occurrence network for Cytoscape.
