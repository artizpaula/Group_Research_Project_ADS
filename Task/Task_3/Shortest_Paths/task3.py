# Task 3 (individual) - Shortest paths - Paula

# The graph is unweighted and undirected, so shortest path = BFS

import random
import networkx as nx
import matplotlib
matplotlib.use("Agg") # draw figures without opening a window
import matplotlib.pyplot as plt

random.seed(42) # fixed seed so the results can be reproduced

# Helper functions
def count_sampled_path_lengths(graph, n_sources=200):
    """Run BFS from random source proteins and count how many protein pairs
    are at each distance."""
    source_proteins = random.sample(list(graph.nodes()),
                                    min(n_sources, graph.number_of_nodes()))
    pairs_per_distance = {}
    for source in source_proteins:
        # BFS gives the shortest distance from the source to every other protein
        distances_from_source = nx.single_source_shortest_path_length(graph, source)
        for target in distances_from_source:
            distance = distances_from_source[target]
            if distance > 0:  # skip distance 0 (the source itself)
                pairs_per_distance[distance] = pairs_per_distance.get(distance, 0) + 1
    return pairs_per_distance


def average_path_length_from_counts(pairs_per_distance):
    """Average distance = sum(distance * number of pairs) / total number of pairs."""
    total_pairs = sum(pairs_per_distance.values())
    weighted_sum = sum(distance * n_pairs for distance, n_pairs in pairs_per_distance.items())
    return weighted_sum / total_pairs

# Reading the data -> file columns: protein1, protein2, tissue
ppi_graph = nx.Graph() # global network (all tissues together)
edges_by_tissue = {}  # tissue name -> list of (protein1, protein2) edges

with open("PPT-Ohmnet_tissues-combined.edgelist") as edgelist_file:
    for line in edgelist_file:
        # skip comments and empty lines
        if line.startswith("#") or line.strip() == "":
            continue
        protein_a, protein_b, tissue = line.strip().split("\t")
        ppi_graph.add_edge(protein_a, protein_b)
        # also save the edge in the list of its tissue
        if tissue not in edges_by_tissue:
            edges_by_tissue[tissue] = []
        edges_by_tissue[tissue].append((protein_a, protein_b))

print("Nodes:", ppi_graph.number_of_nodes())
print("Edges:", ppi_graph.number_of_edges())
print("Tissues:", len(edges_by_tissue))

# Paths only exist inside a connected component -> keep only the biggest one
largest_component_nodes = max(nx.connected_components(ppi_graph), key=len)
ppi_graph = ppi_graph.subgraph(largest_component_nodes).copy()
print("Largest component:", ppi_graph.number_of_nodes(), "nodes")


# 1. Distances between all pairs of proteins
distance_counts = count_sampled_path_lengths(ppi_graph)
total_pairs = sum(distance_counts.values())
avg_path_length = average_path_length_from_counts(distance_counts)
estimated_diameter = max(distance_counts)# longest distance found (estimate)

print("\n(estimated from BFS runs from 200 random proteins)")
print("Average shortest path length:", round(avg_path_length, 3))
print("Diameter (longest distance found):", estimated_diameter)

print("\nPath length -> % of pairs")
for distance in sorted(distance_counts):
    print(distance, "->", round(100 * distance_counts[distance] / total_pairs, 2), "%")

# Compare with a random graph with the same number of nodes and edges
random_graph = nx.gnm_random_graph(ppi_graph.number_of_nodes(),
                                   ppi_graph.number_of_edges(), seed=42)
random_graph = random_graph.subgraph(max(nx.connected_components(random_graph), key=len))
random_avg_path_length = average_path_length_from_counts(count_sampled_path_lengths(random_graph))
print("\nRandom graph average path length:", round(random_avg_path_length, 3))
print("Our network average path length:", round(avg_path_length, 3))


# 2. Specific paths -> top 10 hubs (nodes with most interactions)
protein_degree = dict(ppi_graph.degree())  # number of interactions of each protein
top_hubs = sorted(protein_degree, key=protein_degree.get, reverse=True)[:10]
print("\nTop 10 hubs:")
for hub in top_hubs:
    print(" ", hub, protein_degree[hub])

# Path between the two biggest hubs
hub_to_hub_path = nx.shortest_path(ppi_graph, top_hubs[0], top_hubs[1])
print("\nPath between the two biggest hubs:", hub_to_hub_path)

# Two proteins that are far apart (double BFS trick): start anywhere, go to the farthest protein, then go to the farthest from there
random_protein = random.choice(list(ppi_graph.nodes()))
distances_from_random = nx.single_source_shortest_path_length(ppi_graph, random_protein)
path_start = max(distances_from_random, key=distances_from_random.get)
distances_from_start = nx.single_source_shortest_path_length(ppi_graph, path_start)
path_end = max(distances_from_start, key=distances_from_start.get)
estimated_diameter = max(estimated_diameter, distances_from_start[path_end])
longest_path = nx.shortest_path(ppi_graph, path_start, path_end)
print("Longest shortest path found (", distances_from_start[path_end], "steps ):",
      " -> ".join(longest_path))
print("Degrees along that path:", [protein_degree[protein] for protein in longest_path])

# 3. Does the distance change between tissues? -> Build one graph per tissue (biggest component only)
tissue_graphs = {}
for tissue in edges_by_tissue:
    tissue_graph = nx.Graph(edges_by_tissue[tissue])
    tissue_largest_component = max(nx.connected_components(tissue_graph), key=len)
    tissue_graphs[tissue] = tissue_graph.subgraph(tissue_largest_component).copy()

# Keep the 5 biggest tissues (most proteins)
five_largest_tissues = sorted(tissue_graphs,
                              key=lambda t: tissue_graphs[t].number_of_nodes(),
                              reverse=True)[:5]

print("\nAverage path length per tissue:")
tissue_avg_path_length = {}
for tissue in five_largest_tissues:
    tissue_graph = tissue_graphs[tissue]
    tissue_avg_path_length[tissue] = average_path_length_from_counts(
        count_sampled_path_lengths(tissue_graph, 100))
    print(" ", tissue, "| nodes:", tissue_graph.number_of_nodes(),
          "| avg path:", round(tissue_avg_path_length[tissue], 3))

# Proteins that are present in all 5 tissue networks (intersection of node sets)
shared_proteins = set(tissue_graphs[five_largest_tissues[0]].nodes())
for tissue in five_largest_tissues:
    shared_proteins = shared_proteins & set(tissue_graphs[tissue].nodes())
shared_proteins = sorted(shared_proteins)
print("\nProteins in all 5 tissues:", len(shared_proteins))

# Take random pairs of shared proteins and compare their distance in each tissue
n_pairs_changed = 0
n_random_pairs = 100
biggest_change = 0
biggest_change_example = None
for _ in range(n_random_pairs):
    protein_1, protein_2 = random.sample(shared_proteins, 2)
    distance_per_tissue = {}
    for tissue in five_largest_tissues:
        distance_per_tissue[tissue] = nx.shortest_path_length(
            tissue_graphs[tissue], protein_1, protein_2)
    # difference between the longest and the shortest distance across tissues
    distance_change = max(distance_per_tissue.values()) - min(distance_per_tissue.values())
    if distance_change > 0:
        n_pairs_changed += 1
    if distance_change > biggest_change:
        biggest_change = distance_change
        biggest_change_example = (protein_1, protein_2, distance_per_tissue)

print("Pairs whose distance changes between tissues:", n_pairs_changed,
      "out of", n_random_pairs)
if biggest_change_example:
    print("Biggest change:", biggest_change_example)

# Figures

# Figure 1: path length distribution
plt.figure(figsize=(6, 4))
distances = sorted(distance_counts)
percent_of_pairs = [100 * distance_counts[d] / total_pairs for d in distances]
plt.bar(distances, percent_of_pairs, color="steelblue")
plt.axvline(avg_path_length, color="red", linestyle="--",
            label="mean = " + str(round(avg_path_length, 2)))
plt.xlabel("Shortest path length")
plt.ylabel("% of protein pairs")
plt.title("Shortest path length distribution")
plt.legend()
plt.tight_layout()
plt.savefig("fig_path_length_distribution.png", dpi=200)
plt.close()

# Figure 2: average path length per tissue
plt.figure(figsize=(7, 4))
plt.barh(list(tissue_avg_path_length.keys()), list(tissue_avg_path_length.values()),
         color="seagreen")
plt.xlabel("Average shortest path length")
plt.title("Average path length in the 5 biggest tissues")
plt.tight_layout()
plt.savefig("fig_tissue_avg_path.png", dpi=200)
plt.close()

# Figure 3: the longest shortest path (only the path itself)
longest_path_graph = nx.path_graph(longest_path)
node_positions = nx.spring_layout(longest_path_graph, seed=1)
plt.figure(figsize=(8, 4))
nx.draw(longest_path_graph, node_positions, with_labels=True,
        node_color="red", font_size=7, node_size=300)
plt.title("Longest shortest path (" + str(estimated_diameter) + " steps)")
plt.tight_layout()
plt.savefig("fig_longest_path.png", dpi=200)
plt.close()

print("\nDone, figures saved.")

"""
Nodes: 4510
Edges: 70338
Tissues: 144
Largest component: 4488 nodes

(estimated from BFS runs from 200 random proteins)
Average shortest path length: 2.828
Diameter (longest distance found): 7

Path length -> % of pairs
1 -> 0.72 %
2 -> 27.82 %
3 -> 59.85 %
4 -> 11.14 %
5 -> 0.46 %
6 -> 0.01 %
7 -> 0.0 %

Random graph average path length: 2.786
Our network average path length: 2.828

Top 10 hubs:
  4914 787
  351 682
  1994 623
  7157 530
  2885 493
  7514 474
  1956 459
  3320 454
  8452 424
  10482 420

Path between the two biggest hubs: ['4914', '26227', '351']
Longest shortest path found ( 7 steps ): 10512 -> 8829 -> 7046 -> 1432 -> 5829 -> 25861 -> 57689 -> 22854
Degrees along that path: [2, 30, 112, 191, 94, 9, 4, 1]

Average path length per tissue:
  nervous_system | nodes: 3531 | avg path: 2.779
  central_nervous_system | nodes: 3503 | avg path: 2.802
  brain | nodes: 3480 | avg path: 2.771
  fetus | nodes: 3459 | avg path: 2.896
  blood | nodes: 3312 | avg path: 2.772

Proteins in all 5 tissues: 2734
Pairs whose distance changes between tissues: 6 out of 100
Biggest change: ('1603', '30835', {'nervous_system': 4, 'central_nervous_system': 4, 'brain': 4, 'fetus': 2, 'blood': 2})
/Users/paulaartizduenas/Desktop/BIOINFO/3rd Year Degree/ADS/Group Project/task3_shortest_path.py:195: UserWarning: This figure includes Axes that are not compatible with tight_layout, so results might be incorrect.
  plt.tight_layout()

Done, figures saved.
"""
