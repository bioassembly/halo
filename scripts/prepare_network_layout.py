# /// script
# requires-python = ">=3.11,<3.13"
# dependencies = ["networkx==3.6.1", "numpy==1.26.4", "scipy==1.17.0"]
# ///
"""Lay out the pinned human BioGRID pairs once, before publishing the site."""
import argparse
import csv
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]


def layout():
    with (ROOT / "data/sources/biogrid_4.4.244.tsv").open() as source:
        pairs = {tuple(sorted((int(row["entrez_a"]), int(row["entrez_b"]))))
                 for row in csv.DictReader(source, delimiter="\t")}
    graph = nx.Graph(sorted(pairs))
    components = sorted(nx.connected_components(graph), key=lambda nodes: (-len(nodes), min(nodes)))
    main = graph.subgraph(components[0])
    pos = nx.spring_layout(main, seed=98, iterations=120, method="force")
    keys = sorted(main)
    points = np.array([pos[key] for key in keys])
    # Spread the dense center while keeping the relative angles of associated genes.
    radius = np.linalg.norm(points, axis=1)
    ranks = np.argsort(np.argsort(radius, kind="stable"), kind="stable") + 0.5
    points = points / radius[:, None] * np.sqrt(ranks[:, None] / len(points))
    points = points * [438, 234] + [500, 270]
    for _ in range(35):
        for i, j in sorted(cKDTree(points).query_pairs(10.5)):
            diff = points[i] - points[j]
            distance = np.linalg.norm(diff)
            if 0 < distance < 10.5:
                shift = diff * (10.5 - distance) / (2 * distance)
                points[i] += shift
                points[j] -= shift
    result = {key: list(map(int, point.round())) for key, point in zip(keys, points)}
    # The release has one separate two-gene component. Keep disconnected pairs apart.
    for row, nodes in enumerate(components[1:]):
        for col, key in enumerate(sorted(nodes)):
            result[key] = [45 + 40 * col, 465 - 24 * row]
    return dict(sorted(result.items()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "frontend/src/data/gene-positions.json")
    args = parser.parse_args()
    args.output.write_text(json.dumps(layout(), separators=(",", ":")) + "\n")
