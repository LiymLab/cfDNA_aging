"""Select cell-type groups by maximizing the mean silhouette score."""

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import cut_tree, linkage
from scipy.spatial.distance import pdist, squareform
from sklearn.metrics import silhouette_samples


def load_reference_matrix(input_dir):
    """Read 35 headerless reference TSVs with CpG, coverage, and beta columns."""
    suffix = '.35tissues_new.txt'
    files = sorted(input_dir.glob('*' + suffix))
    if len(files) != 35:
        raise ValueError(f'Expected 35 input files, found {len(files)} in {input_dir}')
    labels = [path.name[:-len(suffix)] for path in files]
    required = math.ceil(0.80 * len(files))
    matrix = None
    coverage_count = None

    for path, label in zip(files, labels):
        # Three tab-separated columns without a header: CpG ID, average coverage, beta.
        frame = pd.read_csv(path, sep='\t', header=None, dtype=str)
        if frame.shape[1] != 3:
            raise ValueError(f'{path}: expected exactly three columns')
        frame.columns = ['cpg', 'coverage', 'beta']
        if frame['cpg'].isna().any() or frame['cpg'].duplicated().any():
            raise ValueError(f'{path}: missing or duplicated CpG IDs')
        frame['coverage'] = pd.to_numeric(frame['coverage'], errors='raise')
        frame['beta'] = pd.to_numeric(frame['beta'], errors='raise')
        invalid = ((frame['coverage'] < 0)
                   | (frame['beta'] < 0) | (frame['beta'] > 1))
        if invalid.any():
            raise ValueError(f'{path}: negative coverage or beta outside [0,1]')
        valid = (np.isfinite(frame['coverage']) & (frame['coverage'] > 0)
                 & np.isfinite(frame['beta']))
        frame = frame.loc[valid].set_index('cpg')
        if matrix is None:
            matrix = frame[['beta']].rename(columns={'beta': label})
            coverage_count = (frame['coverage'] >= 30).astype('int16')
        else:
            common = matrix.index.intersection(frame.index, sort=False)
            matrix = matrix.loc[common].copy()
            frame = frame.loc[common]
            matrix[label] = frame['beta']
            coverage_count = coverage_count.loc[common] + (frame['coverage'] >= 30).astype('int16')
        del frame

    # Intersecting first and then applying coverage gives the same final CpG set.
    keep = coverage_count >= required
    matrix = matrix.loc[keep].sort_index()
    if len(matrix) == 0:
        raise ValueError(f'Only {len(matrix)} CpGs passed filters; inspect the input coverage')

    return matrix


def score_variance_panels(matrix, min_k=2, max_k=None):
    """Calculate Euclidean distances and Ward silhouette scores for each panel."""
    matrix = matrix.sort_index().sort_index(axis=1)
    n_types = matrix.shape[1]
    if max_k is None:
        max_k = n_types - 1
    if not 2 <= min_k <= max_k < n_types:
        raise ValueError("Require 2 <= min_k <= max_k < number of cell types.")

    # Sample variance across the original beta values, with CpG ID breaking ties.
    variance = matrix.var(axis=1, ddof=1)
    order = np.argsort(-variance.to_numpy(), kind="stable")
    scores = []
    distance_matrices = {}
    for percent in (5, 10, 15, 20):
        n_cpg = math.ceil(len(matrix) * percent / 100)
        panel = matrix.iloc[order[:n_cpg]]
        distances = pdist(panel.to_numpy(dtype=np.float64).T, metric="euclidean")
        distance_matrix = squareform(distances)
        distance_matrices[percent] = pd.DataFrame(
            distance_matrix, index=matrix.columns, columns=matrix.columns
        )

        tree = linkage(distances, method="ward")
        candidates = list(range(min_k, max_k + 1))
        partitions = cut_tree(tree, n_clusters=candidates)
        for k, labels in zip(candidates, partitions.T):
            silhouette = silhouette_samples(distance_matrix, labels, metric="precomputed")
            scores.append({
                "top_percent": percent,
                "k": k,
                "silhouette": float(silhouette.mean()),
                "n_cpg": n_cpg,
            })

    return pd.DataFrame(scores), distance_matrices


###############################################################################
# Select the best CpG variance panel and number of groups
###############################################################################

def select_cell_type_groups(scores, distance_matrices):
    """Return the selected setting and a table of cell-type assignments.

    scores contains top_percent, k, and silhouette columns. distance_matrices
    maps each top_percent to a labeled Euclidean distance DataFrame.
    """
    valid = scores.loc[(scores["k"] >= 2) & np.isfinite(scores["silhouette"])]
    if valid.empty:
        raise ValueError("No valid silhouette scores.")

    # For exact ties, prefer smaller k, then a smaller CpG percentage.
    best = valid.sort_values(
        ["silhouette", "k", "top_percent"], ascending=[False, True, True]
    ).iloc[0]
    best_k = int(best["k"])
    best_percent = int(best["top_percent"])

    ###########################################################################
    # Rebuild the Ward tree and verify the winning silhouette score
    ###########################################################################

    distances = distance_matrices[best_percent]
    if (not distances.index.is_unique or not distances.columns.is_unique
            or set(distances.index) != set(distances.columns)):
        raise ValueError("Distance matrix rows and columns must have the same unique labels.")

    labels = sorted(distances.index)
    matrix = distances.loc[labels, labels].to_numpy(dtype=float)
    tolerance = max(float(np.max(np.abs(matrix))), 1.0) * 1e-10
    if (not np.isfinite(matrix).all() or np.min(matrix) < -tolerance
            or not np.allclose(matrix, matrix.T, rtol=1e-9, atol=tolerance)
            or np.max(np.abs(np.diag(matrix))) > tolerance):
        raise ValueError("Invalid distance matrix.")

    matrix = np.maximum((matrix + matrix.T) / 2, 0)
    np.fill_diagonal(matrix, 0)
    tree = linkage(squareform(matrix), method="ward")
    clusters = cut_tree(tree, n_clusters=[best_k]).ravel()
    individual_scores = silhouette_samples(matrix, clusters, metric="precomputed")
    verified_score = float(individual_scores.mean())
    if not np.isclose(verified_score, best["silhouette"], rtol=1e-8, atol=1e-10):
        raise ValueError("Recomputed silhouette does not match the stored score.")

    ###########################################################################
    # Assign stable group names
    ###########################################################################

    members = sorted(
        tuple(i for i, group in enumerate(clusters) if group == cluster)
        for cluster in np.unique(clusters)
    )
    groups = pd.DataFrame([
        {
            "cell_type": labels[i],
            "group": f"Group_{number:02d}",
            "group_size": len(indices),
            "silhouette": individual_scores[i],
        }
        for number, indices in enumerate(members, start=1)
        for i in indices
    ])
    selection = {
        "selected_top_percent": best_percent,
        "final_k": best_k,
        "maximum_silhouette": float(best["silhouette"]),
        "verified_silhouette": verified_score,
    }
    return selection, groups


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_dir", type=Path, help="Directory containing 35 *.35tissues_new.txt files")
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--min-k", type=int, default=2)
    parser.add_argument("--max-k", type=int, default=None, help="Default: number of cell types minus one")
    args = parser.parse_args()

    matrix = load_reference_matrix(args.input_dir)
    scores, distances = score_variance_panels(matrix, args.min_k, args.max_k)
    selection, groups = select_cell_type_groups(scores, distances)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    scores.to_csv(args.output_dir / "silhouette_all_scores.tsv", sep="\t", index=False)
    pd.DataFrame([selection]).to_csv(
        args.output_dir / "final_selection.tsv", sep="\t", index=False
    )
    groups.to_csv(args.output_dir / "final_cell_type_groups.tsv", sep="\t", index=False)
    for percent, distance in distances.items():
        distance.to_csv(
            args.output_dir / f"top{percent:02d}pct.distance.tsv",
            sep="\t",
            index_label="cell_type",
        )


if __name__ == "__main__":
    main()
