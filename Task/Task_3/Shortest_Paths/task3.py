# The graph is unweighted and undirected, so shortest path = BFS.
import random
import networkx as nx
import matplotlib.pyplot as plt

EDGELIST = "PPT-Ohmnet_tissues-combined.edgelist"
random.seed(42)  # fixed seed so the results can be reproduced

def sampled_distance_counts(graph, n_sources=200):
    nodes = list(graph.nodes())
    counts = {}
    for source in random.sample(nodes, min(n_sources, len(nodes))):
        for d in nx.single_source_shortest_path_length(graph, source).values():
            if d > 0:  # skip the source itself
                counts[d] = counts.get(d, 0) + 1
    return counts

def average_length(counts): # sum(distance * number of pairs) / total number of pairs
    return sum(d * n for d, n in counts.items()) / sum(counts.values())


def path_tissues(path):
    return [edge_tissues[frozenset(edge)] for edge in zip(path, path[1:])]


def describe_path(path, label):
    print("\n" + label, "(" + str(len(path) - 1), "steps ):", " -> ".join(path))
    sets = path_tissues(path)
    for (u, v), s in zip(zip(path, path[1:]), sets):
        print("  ", u, "-", v, ":", len(s), "tissues")
    common = set.intersection(*sets)
    print("   Tissues where the whole path exists:", len(common), sorted(common)[:8])


def largest_component(graph):
    return graph.subgraph(max(nx.connected_components(graph), key=len)).copy()


# Reading the data (columns: protein1, protein2, tissue)
ppi_graph = nx.Graph()                          # all tissues together
edges_by_tissue = {}  # tissue -> list of edges
edge_tissues = {}     # edge -> tissues where it is active

with open(EDGELIST) as f:
    for line in f:
        if line.startswith("#") or line.strip() == "":
            continue
        a, b, tissue = line.strip().split("\t")
        ppi_graph.add_edge(a, b)
        edge_tissues.setdefault(frozenset((a, b)), set()).add(tissue)
        edges_by_tissue.setdefault(tissue, []).append((a, b))

print("Nodes:", ppi_graph.number_of_nodes())
print("Edges:", ppi_graph.number_of_edges())
print("Tissues:", len(edges_by_tissue))

# Paths only exist inside a connected component -> keep the biggest one
ppi_graph = largest_component(ppi_graph)
print("Largest component:", ppi_graph.number_of_nodes(), "nodes")

# 0. In how many tissues is each interaction active?
tissues_per_edge = [len(t) for t in edge_tissues.values()]
total_edges = len(tissues_per_edge)


def percent(condition):
    return round(100 * sum(1 for n in tissues_per_edge if condition(n)) / total_edges, 1)


print("\nEdges by number of tissues where they are active:")
print("  only 1 tissue :", percent(lambda n: n == 1), "%")
print("  2-5 tissues   :", percent(lambda n: 2 <= n <= 5), "%")
print("  >= 20 tissues :", percent(lambda n: n >= 20), "%")
sorted_counts = sorted(tissues_per_edge)
middle = total_edges // 2
if total_edges % 2:
    median = sorted_counts[middle]
else:
    median = (sorted_counts[middle - 1] + sorted_counts[middle]) / 2
print("  median tissues per edge:", median, "| max:", max(tissues_per_edge))

# 1. Distances between all pairs of proteins
distance_counts = sampled_distance_counts(ppi_graph)
total_pairs = sum(distance_counts.values())
avg_path_length = average_length(distance_counts)
estimated_diameter = max(distance_counts)  # longest distance found (estimate)

print("Average shortest path length:", round(avg_path_length, 3))
print("Diameter (longest distance found):", estimated_diameter)
print("\nPath length -> % of pairs")
for d in sorted(distance_counts):
    print(d, "->", round(100 * distance_counts[d] / total_pairs, 2), "%")

# Compare with a random graph with the same number of nodes and edges
random_graph = nx.gnm_random_graph(ppi_graph.number_of_nodes(),
                                   ppi_graph.number_of_edges(), seed=42)
random_graph = random_graph.subgraph(max(nx.connected_components(random_graph), key=len))
random_avg = average_length(sampled_distance_counts(random_graph))
print("\nRandom graph average path length:", round(random_avg, 3))
print("Our network average path length:", round(avg_path_length, 3))

# 2. Specific paths
degree = dict(ppi_graph.degree())
top_hubs = sorted(degree, key=degree.get, reverse=True)[:10]
print("\nTop 10 hubs:")
for hub in top_hubs:
    print(" ", hub, degree[hub])

hub_path = nx.shortest_path(ppi_graph, top_hubs[0], top_hubs[1])
print("\nPath between the two biggest hubs:", hub_path)
describe_path(hub_path, "Hub-to-hub path")

# Two proteins that are far apart (double BFS trick)
start_protein = random.choice(list(ppi_graph.nodes()))
dist_a = nx.single_source_shortest_path_length(ppi_graph, start_protein)
path_start = max(dist_a, key=dist_a.get)
dist_b = nx.single_source_shortest_path_length(ppi_graph, path_start)
path_end = max(dist_b, key=dist_b.get)
estimated_diameter = max(estimated_diameter, dist_b[path_end])
longest_path = nx.shortest_path(ppi_graph, path_start, path_end)
print("Longest shortest path found (", dist_b[path_end], "steps ):", " -> ".join(longest_path))
print("Degrees along that path:", [degree[p] for p in longest_path])
describe_path(longest_path, "Longest path")

# 3. Does the distance change between tissues?
tissue_graphs = {t: largest_component(nx.Graph(edges)) for t, edges in edges_by_tissue.items()}

# Keep the 5 biggest tissues (most proteins)
top_tissues = sorted(tissue_graphs, key=lambda t: tissue_graphs[t].number_of_nodes(),
                     reverse=True)[:5]

print("\nAverage path length per tissue:")
tissue_avg_path = {}
for tissue in top_tissues:
    g = tissue_graphs[tissue]
    tissue_avg_path[tissue] = average_length(sampled_distance_counts(g, 100))
    print(" ", tissue, "| nodes:", g.number_of_nodes(),
          "| edges:", g.number_of_edges(),
          "| density:", round(nx.density(g), 4),
          "| avg path:", round(tissue_avg_path[tissue], 3))

# Proteins present in all 5 tissue networks
shared_proteins = sorted(set.intersection(*[set(tissue_graphs[t].nodes()) for t in top_tissues]))
print("\nProteins in all 5 tissues:", len(shared_proteins))

# Random pairs of shared proteins: compare their distance in each tissue
n_random_pairs = 100
n_changed = 0
biggest_change = 0
biggest_example = None
for _ in range(n_random_pairs):
    p1, p2 = random.sample(shared_proteins, 2)
    dist = {t: nx.shortest_path_length(tissue_graphs[t], p1, p2) for t in top_tissues}
    change = max(dist.values()) - min(dist.values())
    if change > 0:
        n_changed += 1
    if change > biggest_change:
        biggest_change = change
        biggest_example = (p1, p2, dist)

print("Pairs whose distance changes between tissues:", n_changed, "out of", n_random_pairs)
if biggest_example:
    print("Biggest change:", biggest_example)
    p1, p2, _ = biggest_example
    print("\nPath of the pair with the biggest change, in each tissue:")
    for tissue in top_tissues:
        path = nx.shortest_path(tissue_graphs[tissue], p1, p2)
        print(" ", tissue, "|", len(path) - 1, "steps |", " -> ".join(path),
              "| tissues per edge:", [len(s) for s in path_tissues(path)])

# 4. Are shortest paths of the combined graph real in a single tissue?
rng = random.Random(7)
nodes_list = list(ppi_graph.nodes())
n_checked = 300
n_coherent = 0
for _ in range(n_checked):
    p1, p2 = rng.sample(nodes_list, 2)
    path = nx.shortest_path(ppi_graph, p1, p2)
    if set.intersection(*path_tissues(path)):
        n_coherent += 1
print("\nRandom shortest paths of the combined graph that exist entirely in at least one tissue:",
      n_coherent, "out of", n_checked, "(" + str(round(100 * n_coherent / n_checked)) + "%)")

# Figures generation
# Figure 1: path length distribution
plt.figure(figsize=(6, 4))
distances = sorted(distance_counts)
plt.bar(distances, [100 * distance_counts[d] / total_pairs for d in distances], color="steelblue")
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
plt.barh(list(tissue_avg_path.keys()), list(tissue_avg_path.values()), color="seagreen")
plt.xlabel("Average shortest path length")
plt.title("Average path length in the 5 biggest tissues")
plt.tight_layout()
plt.savefig("fig_tissue_avg_path.png", dpi=200)
plt.close()

# Figure 3: the longest shortest path (only the path itself)
path_graph = nx.path_graph(longest_path)
plt.figure(figsize=(8, 4))
nx.draw(path_graph, nx.spring_layout(path_graph, seed=1), with_labels=True,
        node_color="red", font_size=7, node_size=300)
plt.title("Longest shortest path (" + str(estimated_diameter) + " steps)")
plt.savefig("fig_longest_path.png", dpi=200, bbox_inches="tight")
plt.close()

# Figure 4: in how many tissues is each edge of the two paths active?
fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
for ax, path, title, colour in [
        (axes[0], hub_path, "Path between the two biggest hubs", "darkorange"),
        (axes[1], longest_path, "Longest shortest path", "red")]:
    values = [len(s) for s in path_tissues(path)]
    ax.bar(range(len(values)), values, color=colour)
    ax.set_xticks(range(len(values)))
    ax.set_xticklabels([u + "-" + v for u, v in zip(path, path[1:])],
                       rotation=45, ha="right", fontsize=7)
    ax.set_title(title)
    ax.set_ylim(0, len(edges_by_tissue))
axes[0].set_ylabel("Number of tissues where the edge is active (of " +
                   str(len(edges_by_tissue)) + ")")
fig.tight_layout()
fig.savefig("fig_tissues_per_edge_paths.png", dpi=200)
plt.close()
