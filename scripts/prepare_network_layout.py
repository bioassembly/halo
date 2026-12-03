# /// script
# requires-python = ">=3.11,<3.13"
# dependencies = ["networkx==3.6.1", "numpy==1.26.4", "scipy==1.17.0"]
# ///
"""Precompute the human BioGRID layout. Values are x, y and a connectivity group."""
import argparse
import csv
import json
from itertools import combinations
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]


def group_centers(graph, groups, radii):
    membership = {gene: i for i, group in enumerate(groups) for gene in group}
    quotient = nx.Graph()
    quotient.add_nodes_from(range(len(groups)))
    for source, target in graph.edges:
        a, b = membership[source], membership[target]
        if a != b:
            weight = quotient.get_edge_data(a, b, {}).get("weight", 0)
            quotient.add_edge(a, b, weight=weight + 1)
    initial = nx.spring_layout(quotient, seed=98, iterations=100)
    centers = np.array([initial[i] for i in range(len(groups))]) * [220, 150]
    for _ in range(100):
        for i, j in combinations(range(len(groups)), 2):
            diff = centers[i] - centers[j]
            distance = np.linalg.norm(diff)
            gap = radii[i] + radii[j] + 28 - distance
            if gap > 0 and distance:
                shift = diff * gap / (distance * 2)
                centers[i] += shift
                centers[j] -= shift
    return centers


def layout():
    with (ROOT / "data/sources/biogrid_4.4.244.tsv").open() as source:
        pairs = {tuple(sorted((int(row["entrez_a"]), int(row["entrez_b"]))))
                 for row in csv.DictReader(source, delimiter="\t")}
    graph = nx.Graph(sorted(pairs))
    components = sorted(nx.connected_components(graph), key=lambda nodes: (-len(nodes), min(nodes)))
    main = graph.subgraph(components[0])
    groups = sorted(nx.community.louvain_communities(main, seed=98), key=lambda group: (-len(group), min(group)))
    radii = [np.sqrt(len(group)) * 7.5 for group in groups]
    centers = group_centers(main, groups, radii)
    # A force layout within each group retains local topology. Spread the central
    # points radially so the most highly connected genes can still be picked.
    result = {}
    for i, group in enumerate(groups):
        keys = sorted(group)
        pos = nx.spring_layout(main.subgraph(group), seed=98, iterations=120, method="force")
        points = np.array([pos[key] for key in keys])
        radius = np.linalg.norm(points, axis=1)
        ranks = np.argsort(np.argsort(radius, kind="stable"), kind="stable") + .5
        points = points / np.maximum(radius[:, None], 1e-10) * np.sqrt(ranks[:, None] / len(keys)) * radii[i]
        for _ in range(20):
            for a, b in sorted(cKDTree(points).query_pairs(7.5)):
                diff = points[a] - points[b]
                distance = np.linalg.norm(diff)
                if 0 < distance < 7.5:
                    shift = diff * (7.5 - distance) / (distance * 2)
                    points[a] += shift
                    points[b] -= shift
        result.update({key: (*point, i) for key, point in zip(keys, points + centers[i])})
    points = np.array([value[:2] for value in result.values()])
    points = (points - points.min(axis=0)) / np.ptp(points, axis=0) * [924, 462] + [38, 22]
    result = {key: [*map(int, point.round()), result[key][2]] for key, point in zip(result, points)}
    # Place the separate two-gene component below the main network.
    for row, nodes in enumerate(components[1:]):
        for col, key in enumerate(sorted(nodes)):
            result[key] = [44 + 40 * col, 508 - 18 * row, len(groups) + row]
    return dict(sorted(result.items()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "frontend/src/data/gene-positions.json")
    args = parser.parse_args()
    args.output.write_text(json.dumps(layout(), separators=(",", ":")) + "\n")
