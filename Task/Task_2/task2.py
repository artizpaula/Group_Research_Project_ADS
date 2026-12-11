import networkx as nx
path = "PPT-Ohmnet_tissues-combined.edgelist"

G = nx.read_edgelist(
    path,
    delimiter="\t",
    nodetype=str,
    data=False
)
G.remove_edges_from(list(nx.selfloop_edges(G)))  # remove self-interactions
G.remove_nodes_from(list(nx.isolates(G)))         # proteins left without partners

components = sorted(nx.connected_components(G), key=len, reverse=True)
LCC = G.subgraph(components[0]).copy()

print("Properties of the graph")
print("----------------")
print(f"Number of edges: {G.number_of_edges()}")
print(f"Number of vertices: {G.number_of_nodes()}")
print(f"Density: {nx.density(G):.6f}")
print(f"Connected components: {len(components)}")
print(f"Diameter: {nx.diameter(LCC)}")
print(f"Average shortest path length: {nx.average_shortest_path_length(LCC):.6f}")
clustering = nx.average_clustering(G)
print("Average clustering:", clustering)
communities = nx.community.louvain_communities(
    G, seed=42
)
print("Number of communities:", len(communities))

for i, community in enumerate(communities):
    print(f"Community {i+1}: {len(community)} genes")
degree_centrality = nx.degree_centrality(G)

top_degree = sorted(
    degree_centrality.items(),
    key=lambda x: x[1],
    reverse=True
)[:10]

print("\nTop 10 genes by degree centrality")
for gene, value in top_degree:
    print(gene, round(value, 6))
