import networkx as nx
import numpy as np

# Read the file line by line: the same interaction appears once per tissue
G = nx.Graph()
edges_by_tissue = {}
with open("PPT-Ohmnet_tissues-combined.edgelist") as f:
    for line in f:
        if line.startswith("#") or line.strip() == "":
            continue
        u, v, tissue = line.strip().split("\t")
        if u == v:  # self-interaction
            continue
        G.add_edge(u, v)
        edges_by_tissue.setdefault(tissue, []).append((u, v))

# Find possible protein pairs forming a missing PPI with nx.non_edges(G) function returning all missing edges in G
candidates = list(nx.non_edges(G))

### In order to see likely missing PPIs, different score methods are evaluated:

# Jaccard Coefficient: number of common neighbors normalized by total number of neighbors
# J(A, B) = |Γ(A) ∩ Γ(B)| / |Γ(A) u Γ(B)|
print('Jaccard Coefficient sorted top-10 ranking:')
print(*sorted(list(nx.jaccard_coefficient(G, candidates)),
             key = lambda x: x[2],
             reverse = True)[:10], sep='\n')
print()

# Adamic-Adar score: weights shared neighbors inversely by their degree, giving extra value to specific shared connections.
# AA(A, B) = sum(1 / log(Γ(shared neighbors nodes)))
print('Adamic-Adar sorted top-10 ranking:')
print(*sorted(list(nx.adamic_adar_index(G, candidates)),
             key = lambda x: x[2],
             reverse = True)[:10], sep='\n')
print()

# Resource Allocation index: very similar to Adamic-Adar
# RA(A, B) = sum(1 / Γ(shared neighbors nodes))
print('Resource Allocation Index sorted top-10 ranking:')
print(*sorted(list(nx.resource_allocation_index(G, candidates)),
             key = lambda x: x[2],
             reverse = True)[:10], sep='\n')
print()

# Community Resource Allocation index: same as RA but using community information created by networkx algorithm
communities = nx.community.louvain_communities(
    G, seed = 42 # seed is set to be able to reproduce the results whenever
)

# All nodes are assigned their corresponding community number
for i, community in enumerate(communities):
    for node in community:
        G.nodes[node]["com"] = i

print('Community Resource Allocation index sorted top-10 ranking:')
print(*sorted(list(nx.ra_index_soundarajan_hopcroft(G, candidates, community = "com")),
             key = lambda x: x[2],
             reverse = True)[:10], sep='\n')
print()

# Tissue-specific approach: one candidate per graph per tissue

# List storing best candidates for each tissue graph
best_candidates = []

# Set needed to avoid float numpy numbers be printed as np.float64()
np.set_printoptions(legacy='1.25')

# For each tissue we create a graph with all edges corresponding to it and apply Adamic-Adar method
for tissue in edges_by_tissue:
    G_tissue = nx.Graph(edges_by_tissue[tissue])
    n = G_tissue.number_of_nodes()
    m = G_tissue.number_of_edges()
    candidates = list(nx.non_edges(G_tissue))
    if candidates != []: # Check if they are candidates to score
        top_candidate = max(list(nx.adamic_adar_index(G_tissue, candidates)),
                            key = lambda x: x[2])
        # Separate the edge from the score
        edge = top_candidate[:2] 
        score = top_candidate[-1]
        #Compute max theoretical AA score and normalize top_candidate
        max_score = min(n-2, m//2) / np.log(2)
        normalized = score / max_score
        # Add each top_candidate to best candidates list saving the tissue, the edge and the score given
        top_candidate = (tissue, edge, score, normalized)
        best_candidates.append(top_candidate)
        print(f'Top-candidate with Adamic-Adar for {tissue}:')
        print(top_candidate)
print()

# Finally, print the top-20 best normalized and non-normalized candidates from the list containing all top-1 predictions of the tissues
print('Tissue specific results: top-20 best non-normalized candidates of all specific-tissue graphs')
print(*sorted(best_candidates, key = lambda x: x[2], reverse=True)[:20], sep='\n')

print()

print('Tissue specific results: top-20 best normalized candidates of all specific-tissue graphs')
print(*sorted(best_candidates, key = lambda x: x[3], reverse=True)[:20], sep='\n')
