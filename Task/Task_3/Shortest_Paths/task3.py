# Task 3 (individual) - Shortest paths - Paula

# The graph is unweighted and undirected, so shortest path = BFS.

import random
import statistics
import collections
import networkx as nx
import matplotlib
matplotlib.use("Agg") # draw figures without opening a window
import matplotlib.pyplot as plt

EDGELIST = "PPT-Ohmnet_tissues-combined.edgelist"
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

def tissues_of_edge(u, v):
    """Set of tissues where the interaction u-v is active."""
    return edge_tissues[frozenset((u, v))]

def describe_path_tissues(path, label):
    """Print, for each edge of a path, in how many tissues it is active, and
    return the set of tissues where the WHOLE path exists."""
    print("\n" + label, "(" + str(len(path) - 1), "steps ):", " -> ".join(path))
    tissue_sets = []
    for u, v in zip(path, path[1:]):
        tissue_sets.append(tissues_of_edge(u, v))
        print("  ", u, "-", v, ":", len(tissue_sets[-1]), "tissues")
    common_tissues = set.intersection(*tissue_sets)
    print("   Tissues where the whole path exists:", len(common_tissues),
          sorted(common_tissues)[:8])
    return common_tissues

# Reading the data -> file columns: protein1, protein2, tissue
ppi_graph = nx.Graph() # global network (all tissues together)
edges_by_tissue = {} # tissue name -> list of (protein1, protein2) edges
edge_tissues = collections.defaultdict(set)  # edge -> set of tissues where it is active

with open(EDGELIST) as edgelist_file:
    for line in edgelist_file:
        # skip comments and empty lines
        if line.startswith("#") or line.strip() == "":
            continue
        protein_a, protein_b, tissue = line.strip().split("\t")
        ppi_graph.add_edge(protein_a, protein_b)
        edge_tissues[frozenset((protein_a, protein_b))].add(tissue)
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

# 0. In how many tissues is each interaction active?
tissues_per_edge = [len(t) for t in edge_tissues.values()]
n_edges_total = len(tissues_per_edge)
n_1 = sum(1 for n in tissues_per_edge if n == 1)
n_2_5 = sum(1 for n in tissues_per_edge if 2 <= n <= 5)
n_20 = sum(1 for n in tissues_per_edge if n >= 20)
print("\nEdges by number of tissues where they are active:")
print("  only 1 tissue :", round(100 * n_1 / n_edges_total, 1), "%")
print("  2-5 tissues   :", round(100 * n_2_5 / n_edges_total, 1), "%")
print("  >= 20 tissues :", round(100 * n_20 / n_edges_total, 1), "%")
print("  median tissues per edge:", statistics.median(tissues_per_edge),
      "| max:", max(tissues_per_edge))

# 1. Distances between all pairs of proteins
distance_counts = count_sampled_path_lengths(ppi_graph)
total_pairs = sum(distance_counts.values())
avg_path_length = average_path_length_from_counts(distance_counts)
estimated_diameter = max(distance_counts)  # longest distance found (estimate)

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

# Path between the two biggest hubs, and the tissues where it exists
hub_to_hub_path = nx.shortest_path(ppi_graph, top_hubs[0], top_hubs[1])
print("\nPath between the two biggest hubs:", hub_to_hub_path)
hub_path_tissues = describe_path_tissues(hub_to_hub_path, "Hub-to-hub path")

# Two proteins that are far apart (double BFS trick)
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
longest_path_tissues = describe_path_tissues(longest_path, "Longest path")

# 3. Does the distance change between tissues? = Build one graph per tissue (biggest component only)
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
          "| edges:", tissue_graph.number_of_edges(),
          "| density:", round(nx.density(tissue_graph), 4),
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

    # Look at the pair with the biggest change: path and tissue-specific edges
    protein_1, protein_2, _ = biggest_change_example
    print("\nPath of the pair with the biggest change, in each tissue:")
    for tissue in five_largest_tissues:
        pair_path = nx.shortest_path(tissue_graphs[tissue], protein_1, protein_2)
        n_tissues_per_step = [len(tissues_of_edge(u, v))
                              for u, v in zip(pair_path, pair_path[1:])]
        print(" ", tissue, "|", len(pair_path) - 1, "steps |", " -> ".join(pair_path),
              "| tissues per edge:", n_tissues_per_step)

# 4. Are the shortest paths of the combined graph real in a single tissue?
rng = random.Random(7)
nodes_list = list(ppi_graph.nodes())
n_checked = 300
n_coherent = 0
for _ in range(n_checked):
    protein_1, protein_2 = rng.sample(nodes_list, 2)
    pair_path = nx.shortest_path(ppi_graph, protein_1, protein_2)
    tissue_sets = [tissues_of_edge(u, v) for u, v in zip(pair_path, pair_path[1:])]
    if set.intersection(*tissue_sets):
        n_coherent += 1
print("\nRandom shortest paths of the combined graph that exist entirely in at least one tissue:",
      n_coherent, "out of", n_checked,
      "(" + str(round(100 * n_coherent / n_checked)) + "%)")

# Figure generation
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
plt.savefig("fig_longest_path.png", dpi=200, bbox_inches="tight")
plt.close()

# Figure 4: in how many tissues is each edge of the two paths active?
fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
for ax, path, title, colour in [
        (axes[0], hub_to_hub_path, "Path between the two biggest hubs", "darkorange"),
        (axes[1], longest_path, "Longest shortest path", "red")]:
    step_labels = [u + "-" + v for u, v in zip(path, path[1:])]
    step_values = [len(tissues_of_edge(u, v)) for u, v in zip(path, path[1:])]
    ax.bar(range(len(step_values)), step_values, color=colour)
    ax.set_xticks(range(len(step_values)))
    ax.set_xticklabels(step_labels, rotation=45, ha="right", fontsize=7)
    ax.set_title(title)
    ax.set_ylim(0, len(edges_by_tissue))
axes[0].set_ylabel("Number of tissues where the edge is active (of " +
                   str(len(edges_by_tissue)) + ")")
fig.tight_layout()
fig.savefig("fig_tissues_per_edge_paths.png", dpi=200)
plt.close()

"""
Output = 
Nodes: 4510
Edges: 70338
Tissues: 144
Largest component: 4488 nodes

Edges by number of tissues where they are active:
  only 1 tissue : 2.6 %
  2-5 tissues   : 11.6 %
  >= 20 tissues : 63.5 %
  median tissues per edge: 42.0 | max: 144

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

Hub-to-hub path (2 steps ): 4914 -> 26227 -> 351
   4914 - 26227 : 3 tissues
   26227 - 351 : 114 tissues
   Tissues where the whole path exists: 3 ['blood', 'hematopoietic_stem_cell', 'nervous_system']
Longest shortest path found ( 7 steps ): 10512 -> 8829 -> 7046 -> 1432 -> 5829 -> 25861 -> 57689 -> 22854
Degrees along that path: [2, 30, 112, 191, 94, 9, 4, 1]

Longest path (7 steps ): 10512 -> 8829 -> 7046 -> 1432 -> 5829 -> 25861 -> 57689 -> 22854
   10512 - 8829 : 24 tissues
   8829 - 7046 : 141 tissues
   7046 - 1432 : 140 tissues
   1432 - 5829 : 135 tissues
   5829 - 25861 : 92 tissues
   25861 - 57689 : 22 tissues
   57689 - 22854 : 20 tissues
   Tissues where the whole path exists: 5 ['brain', 'central_nervous_system', 'fetus', 'nervous_system', 'spinal_cord']

Average path length per tissue:
  nervous_system | nodes: 3531 | edges: 56003 | density: 0.009 | avg path: 2.779
  central_nervous_system | nodes: 3503 | edges: 55032 | density: 0.009 | avg path: 2.802
  brain | nodes: 3480 | edges: 54806 | density: 0.0091 | avg path: 2.771
  fetus | nodes: 3459 | edges: 53683 | density: 0.009 | avg path: 2.896
  blood | nodes: 3312 | edges: 54539 | density: 0.0099 | avg path: 2.772

Proteins in all 5 tissues: 2734
Pairs whose distance changes between tissues: 6 out of 100
Biggest change: ('1603', '30835', {'nervous_system': 4, 'central_nervous_system': 4, 'brain': 4, 'fetus': 2, 'blood': 2})

Path of the pair with the biggest change, in each tissue:
  nervous_system | 4 steps | 1603 -> 1650 -> 3329 -> 1191 -> 30835 | tissues per edge: [74, 72, 122, 16]
  central_nervous_system | 4 steps | 1603 -> 1650 -> 3329 -> 1191 -> 30835 | tissues per edge: [74, 72, 122, 16]
  brain | 4 steps | 1603 -> 1650 -> 3329 -> 1191 -> 30835 | tissues per edge: [74, 72, 122, 16]
  fetus | 2 steps | 1603 -> 9641 -> 30835 | tissues per edge: [17, 6]
  blood | 2 steps | 1603 -> 9641 -> 30835 | tissues per edge: [17, 6]

Random shortest paths of the combined graph that exist entirely in at least one tissue: 279 out of 300 (93%)
"""
