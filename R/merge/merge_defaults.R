# =============================================================================
# merge_defaults.R
# =============================================================================
# Configuration for the merge stage (merge_core.R). Run merge_core.R from
# R/merge/ (see R_README.md, Run Sequence).
#
# V4 (Dec 2026): stimulated hand per trial (laterality_file,
#   laterality_missing, lateral_units, legacy_lateral_names). Replaces V3's
#   bilateral_experiments / lateral_unit_pattern: 95ByBP's hand per trial is
#   now known (rated trials 1-40 left, 41-80 right; corresponding author) and
#   29ByBP is left-hand except sub-013 (Zhao et al. 2025, Table 1), so their
#   contra / ipsi rows are derived instead of dropped.
#
# V2 (Oct 2026) — matches pipeline feature set v3.1 (spectral_core.m 3.1.0,
# source_core.py 4.1.0):
#   - experiment_lookup used `<-` inside list(), which made
#     merge_cfg$experiment_lookup NULL; now `=`.
#   - Per-experiment output folders are listed explicitly (no recursive
#     search of the whole da-analysis tree, no file-name -> experiment guess).
#   - Adds epoch metadata, subject-level summaries, trial-alignment QC and a
#     rebuild switch for derived tables (subject_split is never dropped).
# =============================================================================

merge_cfg <- list(

    # -- Roots ----
    # <data_root>/<experiment_name>/{preproc, spec, source, resource}
    data_root = "/cifs/seminowicz/eegPainDatasets/CNED/da-analysis",

    # Behavioural CSVs (one per experiment: <experiment_name>_behaviour.csv)
    behav_dir = "/home/UWO/darsenea/Documents/GitHub/pain-alpha-dynamics/R/data/behaviour",

    cap_size_file = "/home/UWO/darsenea/Documents/GitHub/pain-alpha-dynamics/R/data/cap_size.csv",

    # -- Stimulated Hand (contra / ipsi assignment) ----
    # One row per experiment, per trial range (95ByBP: rated trials 1-40 left,
    # 41-80 right) or per subject (29ByBP sub-013 right). Trial ranges refer
    # to the behaviour file's rated_trial column when it has one (95ByBP's
    # epoch-level file), else to trial. helpers/laterality_helpers.R
    laterality_file = "/home/UWO/darsenea/Documents/GitHub/pain-alpha-dynamics/R/analysis/stim_laterality.csv",

    # "stop": the merge stops if any rated trial has no known hand. "warn": such
    # trials get no contra/ipsi rows and are listed in the log. Unrated epochs
    # (rated_trial blank) never count as missing.
    laterality_missing = "stop",

    # Hemisphere-named units -> <Region>_contra / <Region>_ipsi, per trial.
    #   spectral: clusters from spectral.clusters.fixed (tools/set_hemisphere_clusters.py)
    #   source: <ROI>_lh / <ROI>_rh from source.roi.hemisphere_split
    # Add regions here (e.g. source M1 = c(left = "M1_lh", right = "M1_rh")).
    lateral_units = list(
        spectral = list(S1 = c(left = "S1_left", right = "S1_right")),
        source = list(S1 = c(left = "S1_lh", right = "S1_rh"))
    ),

    # Spectral outputs made BEFORE the switch (S1_contra / S1_ipsi only).
    # Valid ONLY if every experiment ran with stim_side = "right".
    # NULL = the merge stops and asks for a spectral rerun
    legacy_lateral_names = NULL,
    # legacy_lateral_names = c(S1_contra = "S1_left", S1_ipsi = "S1_right"),

    # -- Output database ----
    data_db_path = "/cifs/seminowicz/eegPainDatasets/CNED/da-analysis/db/data.duckdb",

    # Pipeline feature set these tables are built from. Written to ingest_log
    # and checked by the GAMM stage.
    feature_set = "v3.1",

    # -- Rebuild ----
    # TRUE: drop and recreate every DERIVED table (subjects, trials, epochs,
    # alignment_qc, *_metrics, ingest_log) at the start of each run, so the
    # database always mirrors the files on disk. subject_split is NEVER
    # dropped: it is the only state that must persist across runs.
    rebuild_derived_tables = TRUE,

    # -- File layout (per experiment) ----
    behav_pattern = "_behaviour\\.csv$",
    participants_filename = "participants.tsv",
    files = list(
        epoch_meta       = list(subdir = "preproc", pattern = "^sub-\\d+_epoch_metadata\\.csv$"),
        spectral_trial   = list(subdir = "spec",    pattern = "^sub-\\d+_spectral_chan_by_trial\\.csv$"),
        spectral_subject = list(subdir = "spec",    pattern = "^sub-\\d+_spectral_chan_summary\\.csv$"),
        source_trial     = list(subdir = "source",  pattern = "^sub-\\d+_source_trial\\.csv$"),
        source_subject   = list(subdir = "source",  pattern = "^sub-\\d+_source_ga\\.csv$")
    ),

    # -- Trial alignment ----
    # Behaviour is joined to EEG by trial = epoch index. A subject is
    # EXCLUDED from every EEG table unless:
    #   - EEG epoch count == behavioural trial count (and the spectral/source
    #     files agree with the epoch count), and
    #   - for experiments whose epochs carry low/high labels, every "high"
    #     epoch has the subject's higher laser_power and every "low" epoch
    #     the lower one (exact; laser order is randomized, so a one-trial
    #     shift breaks ~half the trials).
    # Status per subject is written to alignment_qc either way.
    exclude_misaligned = TRUE,

    # -- Rating range ----
    # Subjects with ANY rating outside this range (data-entry errors, e.g. a
    # 34 on a 0-10 scale) get no EEG rows; listed in alignment_qc with
    # status "rating_out_of_range". NA ratings are not affected.
    rating_range = c(0, 10),

    # -- Experiment lookup ----
    experiment_lookup = tibble::tibble(
        experiment_name = c(
            "26ByBiosemi", "29ByANT", "39ByBP",
            "30ByANT", "65ByANT", "95ByBP",
            "142ByBiosemi", "223ByBP", "29ByBP"
        ),
        experiment_id = 1:9
    ),

    # -- Train / holdout split ----
    # Incremental, stratified by cap_size, never reassigned once set (see
    # helpers/split_helpers.R). Do not change the seed once any subject has
    # been assigned.
    split_seed = 42L,
    split_train_frac = 0.75
)