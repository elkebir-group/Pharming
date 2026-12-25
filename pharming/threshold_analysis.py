"""
threshold_analysis.py

Loads bootstrap replicate pkl files and a bootstrap_analysis_arrays.npz file,
derives consensus cluster membership from bootstrap replicates using DCF rank
order (to avoid label switching), sweeps thresholds, and selects the threshold
where the variance of stability scores is highest. Note that this was only my first attempt to find the right splits, 
which might not be optimal (see stable_snv_scratchwork for more options), but in the interest of time, 
decided to pursue this one as it gave better results for less time
"""

from pathlib import Path
from typing import Optional, List
import pickle

import matplotlib.pyplot as plt
import numpy as np


# ---------------------------------------------------------------------------
# Load rank assignments from a single pkl file
# ---------------------------------------------------------------------------

def _load_rank_assignments(pickle_path: str) -> dict:
    """Load a pkl file and return a flat {snv: rank} dict using cluster_to_rank.

    Uses DCF rank order (1 = highest DCF) rather than raw cluster indices
    to avoid label switching across replicates.
    """
    with open(pickle_path, "rb") as f:
        result = pickle.load(f)

    if isinstance(result, dict):
        cluster_assignments = result['clusters']
        cluster_to_rank     = result['cluster_to_rank']
    else:
        raise ValueError("Expected dict format with 'clusters' and 'cluster_to_rank'.")

    snv_to_rank = {}
    for ell in cluster_assignments:
        for snv, q in cluster_assignments[ell].items():
            snv_to_rank[int(snv)] = int(cluster_to_rank[q])

    return snv_to_rank


# ---------------------------------------------------------------------------
# Build consensus cluster membership from all bootstrap replicates
# ---------------------------------------------------------------------------

def build_consensus_cluster_labels(replicate_pkl_dir: str,
                                   n_snvs: int) -> np.ndarray:
    """For each SNV find the DCF rank it was assigned to most frequently
    across all bootstrap replicates.

    Uses cluster_to_rank from each pkl to map raw cluster indices to DCF
    rank order before voting, avoiding the label switching problem.

    Parameters
    ----------
    replicate_pkl_dir : directory containing bootstrap_1.pkl, bootstrap_2.pkl, ...
    n_snvs            : total number of SNVs (size of co-clustering matrix)

    Returns
    -------
    consensus_labels : (n_snvs,) int array of DCF rank (1-indexed);
                       -1 for SNVs never assigned
    """
    replicate_dir = Path(replicate_pkl_dir)
    pkl_files = sorted(replicate_dir.glob("bootstrap_*.pkl"),
                       key=lambda p: int(p.stem.split("_")[1]))

    if not pkl_files:
        raise ValueError(f"No bootstrap_*.pkl files found in {replicate_dir}")

    print(f"  Found {len(pkl_files)} bootstrap replicate pkl files.")

    # vote_counts[snv][rank] = number of replicates assigning snv to that rank
    vote_counts = [{} for _ in range(n_snvs)]

    for pkl_path in pkl_files:
        snv_to_rank = _load_rank_assignments(str(pkl_path))
        for snv, rank in snv_to_rank.items():
            if snv < n_snvs:
                vote_counts[snv][rank] = vote_counts[snv].get(rank, 0) + 1

    consensus_labels = np.full(n_snvs, -1, dtype=int)
    for snv in range(n_snvs):
        if vote_counts[snv]:
            consensus_labels[snv] = max(vote_counts[snv],
                                        key=vote_counts[snv].get)

    n_unassigned = (consensus_labels == -1).sum()
    if n_unassigned > 0:
        print(f"  Warning: {n_unassigned} SNVs never appeared in any replicate.")

    return consensus_labels


# ---------------------------------------------------------------------------
# Stability scores
# ---------------------------------------------------------------------------

def _stability_scores(boot_rates: np.ndarray,
                      cluster_labels: np.ndarray,
                      threshold: float) -> np.ndarray:
    """For each SNV compute (# cluster-mates above threshold) / (cluster size - 1).

    Returns
    -------
    scores : (n_snvs,) array in [0, 1]; NaN for singletons or unassigned SNVs
    """
    n = boot_rates.shape[0]
    scores = np.full(n, np.nan)

    for snv_idx in range(n):
        cluster = cluster_labels[snv_idx]
        if cluster == -1:
            continue

        mates = np.where(cluster_labels == cluster)[0]
        mates = mates[mates != snv_idx]

        if len(mates) == 0:
            continue

        above = (boot_rates[snv_idx, mates] >= threshold).sum()
        scores[snv_idx] = above / len(mates)

    return scores


# ---------------------------------------------------------------------------
# Threshold selection: find where stability scores are most spread out
# ---------------------------------------------------------------------------

def _find_best_threshold(boot_rates: np.ndarray,
                         cluster_labels: np.ndarray,
                         thresholds: list) -> tuple:
    """Sweep thresholds and return the one where stability scores have the
    highest variance.

    Returns
    -------
    chosen_threshold : float
    all_scores       : dict of threshold -> stability scores array
    variances        : dict of threshold -> variance of finite scores
    """
    all_scores = {}
    variances  = {}

    for t in thresholds:
        scores = _stability_scores(boot_rates, cluster_labels, t)
        finite = scores[np.isfinite(scores)]
        all_scores[t] = scores
        variances[t]  = float(np.var(finite)) if finite.size > 0 else 0.0

    chosen_threshold = max(thresholds, key=lambda t: variances[t])
    return chosen_threshold, all_scores, variances




# ---------------------------------------------------------------------------
# Main function if loading from files
# ---------------------------------------------------------------------------

def analyze_coclustering_thresholds(
    npz_path: str,
    replicate_pkl_dir: str,
    output_dir: str = "threshold_analysis",
    thresholds: Optional[List[float]] = None,
    stability_cutoff: float = 0.5,
) -> dict:
    """
    Load bootstrap co-clustering data and replicate pkl files, derive consensus
    cluster membership using DCF rank order, sweep thresholds, and choose the
    threshold where stability scores have the highest variance.

    Parameters
    ----------
    npz_path          : path to bootstrap_analysis_arrays.npz
    replicate_pkl_dir : directory containing bootstrap_1.pkl, bootstrap_2.pkl, ...
    output_dir        : directory to write all figures and results
    thresholds        : list of thresholds to sweep; defaults to 0.05 ... 0.95
    stability_cutoff  : cutoff on stability score for selecting stable SNVs (default 0.5)
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    if thresholds is None:
        thresholds = list(np.round(np.arange(0.05, 1.00, 0.05), 2))

    # ------------------------------------------------------------------
    # 1. Load co-clustering matrix
    # ------------------------------------------------------------------
    print("Loading co-clustering matrix...")
    arrays     = np.load(npz_path)
    boot_rates = arrays["bootstrap_coclustering_rates"].astype(float)
    snv_order  = arrays["snv_order"].astype(int)
    n_snvs     = boot_rates.shape[0]

    # ------------------------------------------------------------------
    # 2. Build consensus cluster labels using DCF rank order
    # ------------------------------------------------------------------
    print("Building consensus cluster labels from bootstrap replicates...")
    consensus_labels = build_consensus_cluster_labels(replicate_pkl_dir, n_snvs)

    # ------------------------------------------------------------------
    # 3. Sweep thresholds and find the one with highest stability variance
    # ------------------------------------------------------------------
    print("Sweeping thresholds...")
    chosen_threshold, all_scores, variances = _find_best_threshold(
        boot_rates, consensus_labels, thresholds
    )
    print(f"  Chosen threshold : {chosen_threshold:.2f}")

    # ------------------------------------------------------------------
    # 4. Plot variance vs threshold
    # ------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 4), constrained_layout=True)
    ax.plot(thresholds, [variances[t] for t in thresholds],
            marker="o", linewidth=2, color="#4393c3")
    ax.axvline(chosen_threshold, color="#d6604d", linewidth=2,
               linestyle="--", label=f"Chosen threshold = {chosen_threshold:.2f}")
    ax.set_title("Stability score variance vs threshold\n"
                 "(peak = best separation between stable and unstable SNVs)")
    ax.set_xlabel("Threshold")
    ax.set_ylabel("Variance of stability scores")
    ax.legend()
    ax.grid(alpha=0.25)
    fig.savefig(output_dir / "threshold_variance.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ------------------------------------------------------------------
    # 5. Stability score distributions across all thresholds
    # ------------------------------------------------------------------
    n_thresh = len(thresholds)
    ncols    = min(4, n_thresh)
    nrows    = int(np.ceil(n_thresh / ncols))

    fig, axes = plt.subplots(nrows, ncols,
                              figsize=(5 * ncols, 4 * nrows),
                              constrained_layout=True)
    axes_flat = np.array(axes).flatten()

    for ax_idx, t in enumerate(thresholds):
        ax = axes_flat[ax_idx]
        finite = all_scores[t][np.isfinite(all_scores[t])]
        ax.hist(finite, bins=20, range=(0.0, 1.0),
                color="#4dac26", edgecolor="white", linewidth=0.3)

        is_chosen = t == chosen_threshold
        title = f"Threshold = {t:.2f}  (var={variances[t]:.4f})"
        if is_chosen:
            title += "  <- chosen"
            for spine in ax.spines.values():
                spine.set_edgecolor("#d6604d")
                spine.set_linewidth(3)

        ax.set_title(title, fontsize=8)
        ax.set_xlabel("Stability score", fontsize=7)
        ax.set_ylabel("# SNVs", fontsize=7)

    for ax_idx in range(n_thresh, len(axes_flat)):
        axes_flat[ax_idx].set_visible(False)

    fig.suptitle("Stability score distributions across thresholds", fontsize=13)
    fig.savefig(output_dir / "stability_distributions.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ------------------------------------------------------------------
    # 6. Threshold-mask heatmaps
    # ------------------------------------------------------------------
    boot_ordered = boot_rates[np.ix_(snv_order, snv_order)]

    fig, axes = plt.subplots(nrows, ncols,
                              figsize=(5 * ncols, 4.5 * nrows),
                              constrained_layout=True)
    axes_flat = np.array(axes).flatten()

    for ax_idx, t in enumerate(thresholds):
        mask_ordered = (boot_ordered >= t).astype(float)
        np.fill_diagonal(mask_ordered, 1.0)

        ax = axes_flat[ax_idx]
        ax.imshow(mask_ordered, vmin=0.0, vmax=1.0, cmap="viridis",
                  interpolation="nearest", aspect="auto")

        is_chosen = t == chosen_threshold
        title = f"Threshold = {t:.2f}"
        if is_chosen:
            title += "  <- chosen"
            for spine in ax.spines.values():
                spine.set_edgecolor("#d6604d")
                spine.set_linewidth(3)

        ax.set_title(title, fontsize=9)
        ax.set_xlabel("SNVs", fontsize=7)
        ax.set_ylabel("SNVs", fontsize=7)
        ax.set_xticks([])
        ax.set_yticks([])

    for ax_idx in range(n_thresh, len(axes_flat)):
        axes_flat[ax_idx].set_visible(False)

    fig.suptitle("Bootstrap co-clustering — binary threshold masks", fontsize=13)
    fig.savefig(output_dir / "threshold_masks.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ------------------------------------------------------------------
    # 7. Stable-SNV heatmap at chosen threshold
    # ------------------------------------------------------------------
    stability_scores = all_scores[chosen_threshold]
    stable_mask      = np.isfinite(stability_scores) & (stability_scores >= stability_cutoff)
    stable_order     = snv_order[stable_mask[snv_order]]

    if stable_order.size > 1:
        stable_matrix = boot_rates[np.ix_(stable_order, stable_order)]
        fig, ax = plt.subplots(figsize=(7, 6), constrained_layout=True)
        img = ax.imshow(stable_matrix, vmin=0.0, vmax=1.0, cmap="viridis",
                        interpolation="nearest", aspect="auto")
        ax.set_title(
            f"Bootstrap co-clustering — stable SNVs only\n"
            f"(threshold = {chosen_threshold:.2f}, cutoff = {stability_cutoff:.2f}, "
            f"{stable_mask.sum()} / {n_snvs} SNVs retained)"
        )
        ax.set_xlabel("SNVs")
        ax.set_ylabel("SNVs")
        ax.set_xticks([])
        ax.set_yticks([])
        fig.colorbar(img, ax=ax,
                     label="Proportion of runs assigned together", shrink=0.8)
        fig.savefig(output_dir / "stable_snv_heatmap.png",
                    dpi=300, bbox_inches="tight")
        plt.close(fig)

    # ------------------------------------------------------------------
    # 8. Save results
    # ------------------------------------------------------------------
    np.savez_compressed(
        output_dir / "threshold_analysis_results.npz",
        chosen_threshold=np.array(chosen_threshold),
        stable_mask=stable_mask,
        stability_scores=stability_scores,
        consensus_labels=consensus_labels,
        snv_order=snv_order,
    )

    with open(output_dir / "threshold_summary.txt", "w") as f:
        f.write(f"Chosen threshold          : {chosen_threshold:.4f}\n")
        f.write(f"Stability cutoff          : {stability_cutoff:.4f}\n")
        f.write(f"Total SNVs                : {n_snvs}\n")
        f.write(f"Stable SNVs retained      : {int(stable_mask.sum())}\n")
        f.write(f"Fraction retained         : {stable_mask.mean():.3f}\n")

    print(f"Threshold analysis saved in: {output_dir.resolve()}")
    print(f"  Chosen threshold : {chosen_threshold:.4f}")
    print(f"  Stability cutoff : {stability_cutoff:.4f}")
    print(f"  Stable SNVs      : {stable_mask.sum()} / {n_snvs}")

    return {
        "chosen_threshold" : chosen_threshold,
        "stable_mask"      : stable_mask,
        "stability_scores" : stability_scores,
        "consensus_labels" : consensus_labels,
        "boot_rates"       : boot_rates,
        "snv_order"        : snv_order,
    }

# ---------------------------------------------------------------------------
# Build consensus cluster membership from all bootstrap replicates
# ---------------------------------------------------------------------------

def build_consensus_cluster_labels(boot_replicates: list, n_snvs: int) -> np.ndarray:
    vote_counts = [{} for _ in range(n_snvs)]
    
    for rep in boot_replicates:
        cluster_to_rank = rep['cluster_to_rank']
        for ell, snv_dict in rep['clusters'].items():
            for snv, q in snv_dict.items():
                snv = int(snv)
                if snv < n_snvs:
                    rank = cluster_to_rank[int(q)]
                    vote_counts[snv][rank] = vote_counts[snv].get(rank, 0) + 1

    consensus_labels = np.full(n_snvs, -1, dtype=int)
    for snv in range(n_snvs):
        if vote_counts[snv]:
            consensus_labels[snv] = max(vote_counts[snv], key=vote_counts[snv].get)

    return consensus_labels


# ---------------------------------------------------------------------------
# Main function if using data obtained from infer_dcfs
# ---------------------------------------------------------------------------


def analyze_coclustering_thresholds(
    boot_rates: np.ndarray,
    snv_order: np.ndarray,
    boot_replicates: list,
    output_dir: str = "threshold_analysis",
    thresholds: Optional[List[float]] = None,
    stability_cutoff: float = 0.5,
    # alpha: float = 2.0,
    # min_cluster_fraction: float = 0.20,
) -> np.ndarray:
    """
    Load bootstrap co-clustering data and replicate pkl files, derive consensus
    cluster membership using DCF rank order, sweep thresholds, and choose the
    threshold where stability scores have the highest variance.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    if thresholds is None:
        thresholds = list(np.round(np.arange(0.05, 1.00, 0.05), 2))

    # ------------------------------------------------------------------
    # 1. Load co-clustering matrix
    # ------------------------------------------------------------------
    # print("Loading co-clustering matrix...")
    # arrays     = np.load(npz_path)
    # boot_rates = arrays["bootstrap_coclustering_rates"].astype(float)
    # snv_order  = arrays["snv_order"].astype(int)
    n_snvs     = boot_rates.shape[0]

    # ------------------------------------------------------------------
    # 2. Build consensus cluster labels using DCF rank order
    # ------------------------------------------------------------------
    print("Building consensus cluster labels from bootstrap replicates...")
    consensus_labels = build_consensus_cluster_labels(boot_replicates, n_snvs)

    # ------------------------------------------------------------------
    # 3. Sweep thresholds and find the one with highest stability variance
    # ------------------------------------------------------------------
    print("Sweeping thresholds...")
    chosen_threshold, all_scores, variances = _find_best_threshold(
        boot_rates, consensus_labels, thresholds
    )
    print(f"  Chosen threshold : {chosen_threshold:.2f}")

    # ------------------------------------------------------------------
    # 4. Plot variance vs threshold
    # ------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 4), constrained_layout=True)
    ax.plot(thresholds, [variances[t] for t in thresholds],
            marker="o", linewidth=2, color="#4393c3")
    ax.axvline(chosen_threshold, color="#d6604d", linewidth=2,
               linestyle="--", label=f"Chosen threshold = {chosen_threshold:.2f}")
    ax.set_title("Stability score variance vs threshold\n"
                 "(peak = best separation between stable and unstable SNVs)")
    ax.set_xlabel("Threshold")
    ax.set_ylabel("Variance of stability scores")
    ax.legend()
    ax.grid(alpha=0.25)
    fig.savefig(output_dir / "threshold_variance.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ------------------------------------------------------------------
    # 5. Stability score distributions across all thresholds
    # ------------------------------------------------------------------
    n_thresh = len(thresholds)
    ncols    = min(4, n_thresh)
    nrows    = int(np.ceil(n_thresh / ncols))

    fig, axes = plt.subplots(nrows, ncols,
                              figsize=(5 * ncols, 4 * nrows),
                              constrained_layout=True)
    axes_flat = np.array(axes).flatten()

    for ax_idx, t in enumerate(thresholds):
        ax = axes_flat[ax_idx]
        finite = all_scores[t][np.isfinite(all_scores[t])]
        ax.hist(finite, bins=20, range=(0.0, 1.0),
                color="#4dac26", edgecolor="white", linewidth=0.3)

        is_chosen = t == chosen_threshold
        title = f"Threshold = {t:.2f}  (var={variances[t]:.4f})"
        if is_chosen:
            title += "  <- chosen"
            for spine in ax.spines.values():
                spine.set_edgecolor("#d6604d")
                spine.set_linewidth(3)

        ax.set_title(title, fontsize=8)
        ax.set_xlabel("Stability score", fontsize=7)
        ax.set_ylabel("# SNVs", fontsize=7)

    for ax_idx in range(n_thresh, len(axes_flat)):
        axes_flat[ax_idx].set_visible(False)

    fig.suptitle("Stability score distributions across thresholds", fontsize=13)
    fig.savefig(output_dir / "stability_distributions.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ------------------------------------------------------------------
    # 6. Threshold-mask heatmaps
    # ------------------------------------------------------------------
    boot_ordered = boot_rates[np.ix_(snv_order, snv_order)]

    fig, axes = plt.subplots(nrows, ncols,
                              figsize=(5 * ncols, 4.5 * nrows),
                              constrained_layout=True)
    axes_flat = np.array(axes).flatten()

    for ax_idx, t in enumerate(thresholds):
        mask_ordered = (boot_ordered >= t).astype(float)
        np.fill_diagonal(mask_ordered, 1.0)

        ax = axes_flat[ax_idx]
        ax.imshow(mask_ordered, vmin=0.0, vmax=1.0, cmap="viridis",
                  interpolation="nearest", aspect="auto")

        is_chosen = t == chosen_threshold
        title = f"Threshold = {t:.2f}"
        if is_chosen:
            title += "  <- chosen"
            for spine in ax.spines.values():
                spine.set_edgecolor("#d6604d")
                spine.set_linewidth(3)

        ax.set_title(title, fontsize=9)
        ax.set_xlabel("SNVs", fontsize=7)
        ax.set_ylabel("SNVs", fontsize=7)
        ax.set_xticks([])
        ax.set_yticks([])

    for ax_idx in range(n_thresh, len(axes_flat)):
        axes_flat[ax_idx].set_visible(False)

    fig.suptitle("Bootstrap co-clustering — binary threshold masks", fontsize=13)
    fig.savefig(output_dir / "threshold_masks.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ------------------------------------------------------------------
    # 7. Stable-SNV heatmap at chosen threshold
    # ------------------------------------------------------------------
    stability_scores = all_scores[chosen_threshold]
    stable_mask      = np.isfinite(stability_scores) & (stability_scores >= stability_cutoff)
    stable_order     = snv_order[stable_mask[snv_order]]

    if stable_order.size > 1:
        stable_matrix = boot_rates[np.ix_(stable_order, stable_order)]
        fig, ax = plt.subplots(figsize=(7, 6), constrained_layout=True)
        img = ax.imshow(stable_matrix, vmin=0.0, vmax=1.0, cmap="viridis",
                        interpolation="nearest", aspect="auto")
        ax.set_title(
            f"Bootstrap co-clustering — stable SNVs only\n"
            f"(threshold = {chosen_threshold:.2f}, cutoff = {stability_cutoff:.2f}, "
            f"{stable_mask.sum()} / {n_snvs} SNVs retained)"
        )
        ax.set_xlabel("SNVs")
        ax.set_ylabel("SNVs")
        ax.set_xticks([])
        ax.set_yticks([])
        fig.colorbar(img, ax=ax,
                     label="Proportion of runs assigned together", shrink=0.8)
        fig.savefig(output_dir / "stable_snv_heatmap.png",
                    dpi=300, bbox_inches="tight")
        plt.close(fig)

    # ------------------------------------------------------------------
    # 8. Save results
    # ------------------------------------------------------------------
    np.savez_compressed(
        output_dir / "threshold_analysis_results.npz",
        chosen_threshold=np.array(chosen_threshold),
        stable_mask=stable_mask,
        stability_scores=stability_scores,
        consensus_labels=consensus_labels,
        snv_order=snv_order,
    )

    with open(output_dir / "threshold_summary.txt", "w") as f:
        f.write(f"Chosen threshold          : {chosen_threshold:.4f}\n")
        f.write(f"Stability cutoff          : {stability_cutoff:.4f}\n")
        f.write(f"Total SNVs                : {n_snvs}\n")
        f.write(f"Stable SNVs retained      : {int(stable_mask.sum())}\n")
        f.write(f"Fraction retained         : {stable_mask.mean():.3f}\n")

    print(f"Threshold analysis saved in: {output_dir.resolve()}")
    print(f"  Chosen threshold : {chosen_threshold:.4f}")
    print(f"  Stability cutoff : {stability_cutoff:.4f}")
    print(f"  Stable SNVs      : {stable_mask.sum()} / {n_snvs}")

    return {
        "chosen_threshold" : chosen_threshold,
        "stable_mask"      : stable_mask,
        "stability_scores" : stability_scores,
        "consensus_labels" : consensus_labels,
        "boot_rates"       : boot_rates,
        "snv_order"        : snv_order,
    }

def filter_stable_snvs(data, stable_indices):
    import copy
    import numpy as np
    
    stable_set = set(stable_indices.tolist())
    filtered_data = copy.deepcopy(data)

    filtered_data.var          = data.var[:, stable_indices]
    filtered_data.total        = data.total[:, stable_indices]
    filtered_data.var_sparse   = data.var_sparse[:, stable_indices]
    filtered_data.total_sparse = data.total_sparse[:, stable_indices]
    filtered_data.M            = len(stable_indices)
    filtered_data.muts         = [data.muts[i] for i in stable_indices]
    filtered_data.mut_lookup   = {m: i for i, m in enumerate(filtered_data.muts)}
    filtered_data.total_series = data.total_series[
        data.total_series.index.get_level_values('snv').isin(stable_set)
    ]

    new_snv_to_seg  = {}
    new_seg_to_snvs = {seg: [] for seg in data.seg_to_snvs}
    for new_idx, old_idx in enumerate(stable_indices):
        seg = data.snv_to_seg[old_idx]
        new_snv_to_seg[new_idx] = seg
        new_seg_to_snvs[seg].append(new_idx)

    filtered_data.snv_to_seg  = new_snv_to_seg
    filtered_data.seg_to_snvs = new_seg_to_snvs

    return filtered_data