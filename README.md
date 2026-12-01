# Neural representations supporting reuse of abstract structural knowledge in humans

This is the code and data supplement for behavioral data preprocessing/plotting
(MATLAB), statistical models/GLMs on behavioral data (R), and MEG analyses/plotting
(MATLAB).

## Requirements

- MATLAB (version 2023b)
- RStudio, with the `rethinking` package installed (uses RStan)

## Data availability

This repository contains code only. All data — preprocessed/summary data needed
to reproduce every reported statistic and figure, plus a copy of this code for a
fully self-contained archive — are deposited on Zenodo: https://doi.org/10.5281/zenodo.24711324.

To run the analyses locally, download the Zenodo archive and place its `data/`
subfolders alongside this code (`meg/data/`, `behav/data/`), matching the
folder structure referenced below.

Per-subject raw MEG sensor data and per-subject permutation-level decoding
outputs are not included even in the Zenodo archive, due to file size
(~91GB combined) and participant consent/risk of deidentification, but may be
made available from the corresponding author upon reasonable request
(lennart.luettgau@gmail.com).

A note on figure numbers: a few scripts contain outdated figure-number references
in their internal comments/variable names (e.g. "Fig5B"), left over from an earlier
manuscript draft. The mapping below reflects the actual, final figure numbering in
the published article.

## Instructions

Follow these steps to reproduce the results/figures.

### A) Behavioral results (Figure 2, Supplementary Figure 1)

Raw and preprocessed behavioral data (from the Zenodo archive, see Data
availability) belong in `behav/data/`.

1. Go to the `/behav/` subfolder.
2. Preprocessing of raw behavioral data and plots: run `behav_preproc_plots.m` in
   MATLAB.
   - Generates preprocessed data in csv format (long data format), stored in
     `/behav/data/`.
   - Generates plots underlying Figure 2D and Supplementary Figure 1.
3. Statistics/GLMs: run `behav_GLM.Rmd` in RStudio.
   - Loads the preprocessed csvs from `/behav/data/`.
   - Generates plots underlying Figure 2E.

### B) MEG results

Preprocessed MEG data used in these analyses (from the Zenodo archive, see
Data availability) belong in `meg/data/`. Go to the `/meg/` subfolder for all
of the following.

4. RSA — PRE/POST localizer, PCA-weighted (Figure 3C–D)
   1. `RSA_first_lvl.m` (+ `RSA_first_lvl_exp_variance.m`): first-level RSA,
      generates per-subject RDM data. *Requires the restricted raw MEG data — see
      Data availability.*
   2. `RSA_sec_lvl_GLM_clusterbased_Fig3.m`: second-level cluster-based permutation
      GLM; generates the plots underlying Figure 3D. `run_perm_test = 1` computes
      the permutation null distribution online; set to `0` to instead load the
      bundled precomputed cache (`cluster_data_RSA.mat`).
   3. `RSA_sec_lvl_GLM_clusterbased_noPCweighting.m`: control analysis using an
      unweighted average across PCs instead of variance-weighting.

5. RSA — role-based localizer analysis (Figure 3E)
   1. `RSA_localizer_sensor_roles_first_lvl.m`: first-level cross-set structural
      RSA, using graph-theoretic roles (boundary/intermediate/central).
      *Requires the restricted raw MEG data.*
   2. `RSA_localizer_sensor_role_sec_lvl.m`: second-level stats and plot for
      Figure 3E.

6. Sensor-level RSA, alternative distance metrics (Supplementary Figure 3)
   1. `RSA_sensor_first_lvl.m`: first-level sensor-space RSA. *Requires the
      restricted raw MEG data.*
   2. `RSA_sensor_sec_lvl_GLM_clusterbased.m`: toggle between the L1-norm and
      Euclidean-distance RDM files (`sensor_level_RSA_l1norm.mat` /
      `_euclidean.mat`) to generate the two panels of Supplementary Figure 3.

7. Cross-phase central-node RSA (Supplementary Figure 4)
   1. `RSA_central_node_presentation_similarity.m`: first-level cross-phase
      similarity estimation for central nodes. *Requires the restricted raw MEG
      data.*
   2. `RSA_central_node_presentation_similarity_clusterbased.m`: second-level
      stats and plot for Supplementary Figure 4.

8. Successor feature decoding (Supplementary Figure 2)
   1. `successor_decoding_first_lvl.m`: per-subject decoding of successor
      features. *Requires the restricted raw MEG data; takes subject number
      1–57 as an input argument — ideally run on a cluster, ideally parallelized.*
   2. `successor_decoding_sec_lvl_clusterbased_Fig4.m`: group-level statistics and
      plot for Supplementary Figure 2.

9. Dynamical role decoding (Figure 4A–B)
   1. `dynamical_role_decoding_first_lvl.m`: included for documentation purposes
      only. Requires the restricted raw/preprocessed MEG data (available on
      request) and an internal OSL/SPM environment setup that is lab-specific and
      not included in this repository.
   2. `dynamical_role_decoding_sec_lvl_clusterbased_Fig5.m`: group-level statistics
      and plot for Figure 4A–B.

10. Brain–behavior correlations (Figure 4C–D, Supplementary Figure 5)
    `dynamical_role_decoding_correlations.m`: correlates decoding strength
    (Figure 4A–B) with behavioral transfer-learning performance.
