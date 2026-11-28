# Analysis of a Biological Network Using NetworkX: The Gene-Function Association Network (SNAP)

**Group Research Project**: Algorithms and Data Structures (ADS)
Bachelor's Degree in Bioinformatics, Barcelona School of Informatics (FIB), Universitat Politècnica de Catalunya (UPC)
Professor: Caroline König

**Authors:** Biel Vicente Bou, Lídia Sánchez Fernández, Alicia Mañas Moscardi, Paula Artiz Dueñas

---

## 1. Project description

In this project we model, analyse and interpret a real biological network using graph theory and NetworkX. The goal is not only to compute graph metrics, but to show how graph algorithms can answer biological questions about the system the network represents.

**Dataset:** Gene-function association network (GF-Miner), from SNAP Bio Networks (Stanford Biomedical Network Dataset Collection).
Page: https://snap.stanford.edu/biodata/datasets/10024/10024-GF-Miner.html
File: `GF-Miner_miner-gene-function.tsv.gz` (2.7 MB)

The network contains the functional annotations of human genes. It is extracted from the Gene Ontology (GO) annotations and is part of the MINER multimodal biological network.

| Property | Value (from the SNAP page) |
|---|---|
| Nodes | 22,585 |
| Gene nodes | 5,957 |
| Function nodes | 16,628 |
| Edges | 16,628 |
| Vertices | Human genes and biological functions |
| Edges | Functional annotation of a gene with a function |

References for the dataset:
- Ashburner, M. et al. (2000). Gene Ontology: tool for the unification of biology. *Nature Genetics*.
- Stanford SNAP Group (2017). MINER: Gigascale multimodal biological network. https://github.com/snap-stanford/miner-data

---

## 2. Tasks and who did them

| Task | Description | Type | Responsible |
|---|---|---|---|
| 1 | Understand the biological network | Joint | Paula |
| 2 | Analyse global graph properties | Joint | Lili and Ali |
| 3.1 | Shortest-path algorithms | Individual | Paula |
| 3.2 | Degree centrality | Individual | Ali |
| 3.3 | Connected components (BFS/DFS) | Individual | Lili |
| 3.4 | Link prediction methods | Individual | Biel |
| 4 | Biological insights | Joint | Biel |
| 5 | Visualization (figures in the report) | Joint | Each member for their own section |
| Presentation | Slides (due 14 December) | Joint | Paula |

### Task 1: Understand the biological network
Describes the biological problem, what vertices and edges represent, whether the graph is directed or undirected, weighted or unweighted, and the biological significance of the relationships. Report Sections 1 and 2.

### Task 2: Global graph properties
Number of vertices and edges, degree distribution, density, connected components, diameter, average shortest-path length, clustering coefficient and community structure, each with its biological interpretation. Report Section 4.

### Task 3: Individual graph analysis
Each member applies a different algorithm. For each one the report explains the algorithm, its objective and computational cost, the biological question it answers, its application to the dataset and an interpretation from both a graph-theoretical and a biological perspective. Report Section 5.

- **Shortest-path algorithms (Paula):** BFS on the unweighted graph. Distances between genes and functions, and path length distribution.
- **Degree centrality (Ali):** ranking of the most connected nodes and analysis of the degree distribution (hubs).
- **Connected components (Lili):** BFS/DFS to find the connected components of the network.
- **Link prediction (Biel):** prediction of possible missing gene-function annotations.

### Task 4: Biological insights
Combines the results of all members: important genes and functions, hubs, bottlenecks, functional modules and information flow in the network. Report Section 6.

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
gunzip GF-Miner_miner-gene-function.tsv.gz

# Run the scripts from the folder that contains the dataset file
python task1.py                  # Task 1: graph loading
python task3_shortest_path.py    # Task 3: shortest paths
python task3.py                  # Task 3: degree centrality
```

All random steps use `seed = 42`, so the results can be reproduced. Each script reads the dataset file by name, so it must be in the same folder as the scripts.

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
