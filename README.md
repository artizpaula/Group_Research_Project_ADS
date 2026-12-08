# Analysis of a Biological Network Using NetworkX: The Tissue-Specific Protein-Protein Interaction Network (SNAP OhmNet)

**Group Research Project**: Algorithms and Data Structures (ADS)
Bachelor's Degree in Bioinformatics, Barcelona School of Informatics (FIB), Universitat Politècnica de Catalunya (UPC)
Professor: Caroline König

**Authors:** Biel Vicente Bou, Lídia Sánchez Fernández, Alicia Mañas Moscardi, Paula Artiz Dueñas

---

## 1. Project description

In this project we model, analyse and interpret a real biological network using graph theory and NetworkX. The goal is not only to compute graph metrics, but to show how graph algorithms can answer biological questions about the system the network represents.

**Dataset:** Tissue-specific protein-protein interaction network (PPT-Ohmnet), from SNAP Bio Networks (Stanford Biomedical Network Dataset Collection).
Page: https://snap.stanford.edu/biodata/datasets/10013/10013-PPT-Ohmnet.html
File: `PPT-Ohmnet_tissues-combined.edgelist.gz` (712 KB)
Additional file: `PPT-Ohmnet_tissues-data.txt.gz` (712 KB, network statistics for the different tissues)

The dataset is a collection of physical protein-protein interaction (PPI) networks for a large number of human tissues. Nodes are human proteins and edges are tissue-specific physical interactions between proteins. Only interactions supported by experimental evidence are included; interactions inferred from gene expression or evolutionary data are not considered.

Tissue-specific networks are built from a global (tissue-nonspecific) PPI network. An interaction is labelled as specifically co-expressed in a tissue if both proteins are specific to that tissue, or if one is tissue-specific and the other is ubiquitous. The network of a tissue is the subnetwork of the global network induced by these interactions. The combined edge list used here merges all tissues into one graph.

| Property | Value (from the SNAP page) |
|---|---|
| Nodes (human proteins) | 4,510 |
| Edges (tissue-specific physical interactions) | 70,338 |
| Nodes in largest connected component | 4,488 (fraction 1.000000, rounded) |
| Edges in largest connected component | 70,316 (fraction 0.999687) |
| Average clustering coefficient | 0.293465 |
| Number of triangles | 6,698,541 |
| Fraction of closed triangles | 0.045152 |
| Diameter (longest shortest path) | 6 |
| 90-percentile effective diameter | 3.324356 |
| Average tissues per edge | 52.13 |
| Median tissues per edge | 42 |
| Standard deviation of tissues per edge | 43.54 |

> The SNAP page reports the largest component as "SCC" (strongly connected component). Since a physical PPI network is undirected, this is the same as the largest connected component. Our own results in the report must be checked against these reference values.

References for the dataset:
- Zitnik, M. and Leskovec, J. (2017). Predicting multicellular function through multi-layer tissue networks. *Bioinformatics*, 33(14), i190-i198.
- Greene, C. S. et al. (2015). Understanding multicellular function and disease with human tissue-specific networks. *Nature Genetics*.
- Chang, A. et al. (2014). BRENDA in 2015: exciting developments in its 25th year of existence. *Nucleic Acids Research*.

---

## 2. Tasks and who did them

| Task | Description | Type | Responsible |
|---|---|---|---|
| 1 | Understand the biological network | Joint | Paula |
| 2 | Analyse global graph properties | Joint | Lidia and Alicia |
| 3.1 | Shortest-path algorithms | Individual | Paula |
| 3.2 | Degree centrality | Individual | Alicia |
| 3.3 | Connected components (BFS/DFS) | Individual | Lidia |
| 3.4 | Link prediction methods | Individual | Biel |
| 4 | Biological insights | Joint | Biel |
| 5 | Visualization (figures in the report) | Joint | Each member for their own section |

### Task 1: Understand the biological network
Describes the biological problem, what vertices and edges represent (proteins and tissue-specific physical interactions), whether the graph is directed or undirected (undirected), weighted or unweighted (unweighted; the number of tissues per edge can be kept as an edge attribute), and the biological significance of the interactions. Report Sections 1 and 2.

### Task 2: Global graph properties
Number of vertices and edges, degree distribution, density, connected components, diameter, average shortest-path length, clustering coefficient and community structure, each with its biological interpretation. Results are compared with the values reported by SNAP. Report Section 4.

### Task 3: Individual graph analysis
Each member applies a different algorithm. For each one the report explains the algorithm, its objective and computational cost, the biological question it answers, its application to the dataset and an interpretation from both a graph-theoretical and a biological perspective. Report Section 5.

- **Shortest-path algorithms (Paula):** BFS on the unweighted graph. Distances between proteins, path length distribution and how many interaction steps separate two proteins (signal propagation between proteins).
- **Degree centrality (Alicia):** ranking of the most connected proteins and analysis of the degree distribution (hub proteins).
- **Connected components (Lidia):** BFS/DFS to find the connected components of the network and check that almost all proteins belong to one giant component.
- **Link prediction (Biel):** prediction of possible missing protein-protein interactions (for example with common neighbours, Jaccard coefficient or Adamic-Adar).

### Task 4: Biological insights
Combines the results of all members: important proteins, hubs, bottlenecks, functional modules (possible protein complexes) and information flow in the network. Report Section 6.

### Task 5: Visualization
Figures that support the analysis (degree distributions, shortest paths, communities, highlighted nodes). Each figure is labelled and discussed in the report.

---

## 3. Report structure

1. Introduction and biological background
2. Description of the selected dataset
3. Graph representation of the network
4. Global network analysis
5. Individual analysis (5.1 shortest paths, 5.2 degree centrality, 5.3 connected components, 5.4 link prediction)
6. Biological insights and discussion
7. Conclusions
8. Contribution of each group member, bibliography and Annex A (source code and reproducibility)

---

## 4. Repository contents

| File | Content |
|---|---|
| `README.md` | This file |
| `Report.docx` | Written report |
| `task1.py` | Task 1: loads the graph and writes `vertices.txt` and `edges.txt` |
| `task3_shortest_path.py` | Task 3: shortest paths (Paula), also creates the figures |
| `task3.py` | Task 3: degree centrality (Ali) |
| *(add)* | Global analysis script (Task 2) |
| *(add)* | Connected components script (Lili) |
| *(add)* | Link prediction script (Biel) |

Use the real file names of the final scripts and make them match Annex A of the report.

---

## 5. How to reproduce the results

**Requirements:** Python 3 with `networkx`, `numpy` and `matplotlib`.

```bash
pip install networkx numpy matplotlib

# Download the dataset from the SNAP page above and unzip it
gunzip PPT-Ohmnet_tissues-combined.edgelist.gz

# Run the scripts from the folder that contains the dataset file
python task1.py                  # Task 1: graph loading
python task3_shortest_path.py    # Task 3: shortest paths
python task3.py                  # Task 3: degree centrality
```

All random steps use `seed = 42`, so the results can be reproduced. Each script reads the dataset file by name (`PPT-Ohmnet_tissues-combined.edgelist`), so it must be in the same folder as the scripts.

---

## 6. Important dates

| Date | Deliverable |
|---|---|
| 11 December | Report and source code |
| 14 December | Slides for the presentation |
| 15 December | Project presentation (15 minutes, all members take part) |

Presentation slides: https://canva.link/cc6dyh1f08i4udj

---

## 7. Deliverables

1. **Written report:** introduction and biological background, description of the dataset, graph representation, global analysis, individual analyses, biological insights, conclusions and the contribution of each member.
2. **Source code:** all code used in the analysis, documented so that the results can be reproduced.
3. **Presentation:** 15-minute joint presentation of the network, the graph representation, the global characteristics, the algorithms, and the main biological findings.
