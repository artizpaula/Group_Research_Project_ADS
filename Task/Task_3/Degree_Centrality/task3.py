import numpy as np
import networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

data = "PPT-Ohmnet_tissues-combined.edgelist"

# ---- read the file: count records and tissues, and build the graph
G = nx.Graph()
rows = 0
loops = 0
tissues = set()

for line in open(data):
    if line.startswith("#"):
        continue
    p1, p2, tissue = line.strip("\n").split("\t")
    rows = rows + 1
    if p1 == p2:
        loops = loops + 1
    tissues.add(tissue)
    G.add_edge(p1, p2)   # a repeated edge is stored only once

# remove self-interactions, then proteins left without any interaction
G.remove_edges_from(list(nx.selfloop_edges(G)))
G.remove_nodes_from(list(nx.isolates(G)))

N = G.number_of_nodes()
M = G.number_of_edges()
components = nx.number_connected_components(G)

print("Data")
print(f"  Records: {rows}  tissue layers: {len(tissues)}  self-interaction records removed: {loops}")
print(f"  Graph: N = {N} proteins, M = {M} interactions, {components} components")

# ---- degree centrality  C_D(v) = deg(v) / (N - 1)
cd = nx.degree_centrality(G)
deg = dict(G.degree())
k = np.array(list(deg.values()))
c = np.array(list(cd.values()))

low = np.sum(k <= 10)
low_percent = 100 * np.mean(k <= 10)
high = np.sum(k >= 100)
high_percent = 100 * np.mean(k >= 100)

print("\nDegree centrality")
print(f"  Mean degree = {np.mean(k):.2f}   median = {np.median(k):.0f}   std = {np.std(k):.2f}   max = {np.max(k)}")
print(f"  Mean C_D = {np.mean(c):.5f} (density = {nx.density(G):.5f})   max C_D = {np.max(c):.5f}")
print(f"  Max degree / mean degree = {np.max(k) / np.mean(k):.1f}")
print(f"  Degree <= 10: {low} ({low_percent:.1f}%)   degree >= 100: {high} ({high_percent:.1f}%)")

# ---- hubs: the top 5% of proteins by degree
thr = np.percentile(k, 95)
number_of_hubs = 0
hub_degree_sum = 0
for v in G:
    if deg[v] >= thr:
        number_of_hubs = number_of_hubs + 1
        hub_degree_sum = hub_degree_sum + deg[v]
share = hub_degree_sum / np.sum(k)
print(f"  Hubs = top 5% (degree >= {thr:.0f}): {number_of_hubs} proteins, holding {100 * share:.1f}% of all edge endpoints")

# ---- top 10 proteins
print("\nTop 10 proteins (Entrez ID, degree, C_D)")
ranking = sorted(deg, key=deg.get, reverse=True)
for v in ranking[:10]:
    print(f"  {v:<8} {deg[v]:<5} {cd[v]:.3f}")

# ---- figure: complementary cumulative degree distribution
ks = np.sort(k)
ccdf = []
for i in range(N):
    ccdf.append(1 - i / N)

plt.figure(figsize=(6.2, 4.2), dpi=200)
plt.loglog(ks, ccdf, "o", color="#2a78d6", markersize=3, alpha=0.8)
plt.axvline(thr, color="#52514e", linestyle="--", linewidth=1)
plt.text(thr * 1.08, 0.5, f"hub threshold\n(top 5%: k >= {thr:.0f})", color="#52514e", fontsize=9, va="center")
plt.xlabel("Degree k")
plt.ylabel("P(K >= k)")
plt.title("Degree distribution of the PPT-Ohmnet network", loc="left", fontsize=11)
plt.grid(color="#e1e0d9", linewidth=0.6)

ax = plt.gca()   # the current axes
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.set_axisbelow(True)   # draw the grid behind the points

plt.tight_layout()
plt.savefig("degree_centrality_fig1.png")
print("\nSaved: degree_centrality_fig1.png")
