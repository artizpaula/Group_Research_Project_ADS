# Task 1: Understand the Biological Network (Joint Work)

import networkx as nx

G = nx.read_edgelist(
    "PPT-Ohmnet_tissues-combined.edgelist",
    delimiter="\t",
    nodetype=str,
    data=False
)
G.remove_edges_from(list(nx.selfloop_edges(G)))# remove self-interactions
G.remove_nodes_from(list(nx.isolates(G)))# proteins left without partners

# 1. The biological problem represented by the network
# Collection of physical protein-protein interaction networks for many human
# tissues. A generic PPI network ignores that two proteins can only interact
# where both are present, so this dataset gives the experimentally supported
# interactions that are active in each tissue. This lets us study how the same
# proteins work in different cellular contexts.

# 2. What the vertices represent (vertices saved in a .txt file), count = 4494
with open("vertices.txt", "w") as f:
    for node in G.nodes():
        f.write(f"{node}\n")
print(f"Number of nodes/vertices: {G.number_of_nodes()}")

# Vertices represent human proteins. There are 4,494 in the combined network
# (between 262 and 3,548 per tissue).

# 3. What the edges represent (edges saved in a .txt file), count = 68527
with open("edges.txt", "w") as f:
    for edge in G.edges():
        f.write(f"{edge}\n")
print(f"Number of edges: {G.number_of_edges()}")

# Edges represent tissue-specific physical interactions between proteins. The
# combined network has 68,527 unique interactions, each labelled with the
# tissues where it is active (144 in total).

# 4. Whether the graph is directed or undirected.
if nx.is_directed(G):
    print(f"Directed graph: Yes")
else:
    print(f"Directed graph: No")

# Output: Directed graph: No
# Undirected: a physical interaction is symmetric (if A binds B, B binds A)
# and each pair is stored once.

# 5. Whether the graph is weighted or unweighted.
if nx.is_weighted(G):
    print(f"Weighted graph: Yes")
else:
    print(f"Weighted graph: No")

# Output: Weighted graph: No
# Unweighted: edges carry no score or confidence value.

# 6. The biological significance of the relationships represented in the network
# The edges are experimentally supported physical protein-protein interactions,
# kept for a tissue only if they are specifically co-expressed there (both
# proteins tissue-specific, or one tissue-specific and the other ubiquitous).
# This highlights which interactions are likely functional in each tissue,
# helping explain why the same protein can have different roles, or cause
# disease, in different tissues.