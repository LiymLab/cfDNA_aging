"""Select cell-type groups by maximizing the mean silhouette score."""

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import cut_tree, linkage
from scipy.spatial.distance import squareform
from sklearn.metrics import silhouette_samples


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
