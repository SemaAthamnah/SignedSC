# Uncovering K-Way Balanced Consensus Communities in Signed Multilayer Brain Networks

**Author:** Sema Athamnah  
**Email:** athamnah@msu.edu  
**Affiliation:** Department of Biomedical Engineering, Michigan State University

## Method Overview

This repository implements three spectral clustering methods for consensus community detection in signed multilayer networks. All methods use the balanced normalized signed Laplacian of each layer and fuse information across layers:

- **Signed SC-K** — Computes the top-k eigenvectors of each layer, sums the layer projection matrices, and extracts the consensus embedding.
- **Signed SC-LK** — Combines the aggregated layer Laplacians with the layer projection matrices, weighted by `alpha`.
- **Signed SC-COR** — Co-regularized spectral clustering that alternately updates the layer embeddings and the consensus embedding, with regularization weight `alpha`.

Communities are obtained by k-means on the consensus embedding.

## Publication

Sema Athamnah and Selin Aviyente, "Uncovering K-Way Balanced Consensus Communities in Signed Multilayer Brain Networks," *2025 IEEE 35th International Workshop on Machine Learning for Signal Processing (MLSP)*, Istanbul, Turkey, 2025, pp. 1–6. doi: [10.1109/MLSP62443.2025.11204257](https://doi.org/10.1109/MLSP62443.2025.11204257)

```bibtex
@inproceedings{athamnah2025uncovering,
  title     = {Uncovering K-Way Balanced Consensus Communities in Signed Multilayer Brain Networks},
  author    = {Athamnah, Sema and Aviyente, Selin},
  booktitle = {2025 IEEE 35th International Workshop on Machine Learning for Signal Processing (MLSP)},
  pages     = {1--6},
  year      = {2025},
  address   = {Istanbul, Turkey},
  doi       = {10.1109/MLSP62443.2025.11204257}
}
```

## Repository Structure

- `Signed_SC_K.m` — Run Signed SC-K on the SSBM data.
- `Signed_SC_LK.m` — Run Signed SC-LK on the SSBM data with a grid search over `alpha`.
- `Signed_SC_COR.m` — Run Signed SC-COR on the SSBM data with a grid search over `alpha`; calls `Signed_Co_reg_func.m`.
- `Signed_Co_reg_func.m` — Signed SC-COR solver.
- `getNMI.m`, `rand_index.m` — Evaluation metrics (NMI and adjusted Rand index).
- `SSBM_data.mat` — Signed multilayer SSBM networks (`SSBM_1` to `SSBM_5`, one per noise level; 5 layers, 300 nodes each) and ground-truth labels `GT`.

## Usage

1. Open MATLAB and set the current folder to the repository root.
2. Run one of `Signed_SC_K`, `Signed_SC_LK`, or `Signed_SC_COR`. All scripts use `k = 5` communities.
3. For Signed SC-LK and Signed SC-COR, `alpha` is searched over `[0, 0.01, 0.05, ..., 1]`, and the value with the highest NMI is kept. Signed SC-COR uses convergence tolerance `epsilon = 1e-4`.
4. Results are stored in the workspace as `NMI_value` and `ARI_value` (samples × noise levels), and `Optimal_Alpha` for SC-LK and SC-COR.

Ground-truth labels are used for evaluation and to select `alpha`, not for fitting.

**Dependencies:** MATLAB Statistics and Machine Learning Toolbox (`kmeans`).
