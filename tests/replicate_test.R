source("gamm_defaults.R"); source("helpers/db_helpers.R")
source("helpers/gamm_combo_core.R"); source("helpers/hit_helpers.R")
library(dplyr); library(mgcv)
cfg  <- gamm_cfg
dcon <- connect_data_db(cfg$data_db_path, read_only = TRUE)
rcon <- init_results_db(cfg$results_db_path)

# 1. Were the models fit before data.duckdb was rebuilt?
print(dbGetQuery(rcon, "SELECT level, MIN(fitted_at) AS first_fit, MAX(fitted_at) AS last_fit
                        FROM gamm_fitted WHERE feature_set = ? GROUP BY level",
                 params = list(cfg$feature_set)))
print(file.info(cfg$data_db_path)$mtime)

# 2. One hit: do the held-out experiments match the training experiments?
h   <- load_hits(rcon, cfg$feature_set, p_sig = cfg$hits_p_sig,
                 decomposition = cfg$metric_decomposition)
h   <- h[h$group_value == "S1_contra" & h$metrics == "post_sf_ratio_z", ][1, ]
mod <- readRDS(h$rds_path)
ho  <- prepare_holdout(dcon, h$level, h$group_value, h$metrics, mod, cfg)
cat("Random effects in model:", smooth_labels_re(mod), "\n")
cat("Training experiments:", levels(mod$model$experiment_id), "\n")
cat("Held-out experiments not in training:",
    setdiff(unique(ho$experiment_id), levels(mod$model$experiment_id)), "\n")
cat("Held-out subjects also in training:",
    length(intersect(unique(ho$global_subjid), as.character(mod$model$global_subjid))), "\n")

# 3. Does the baseline follow each experiment's mean rating?
base  <- refit_baseline(mod, h$metrics, cfg)
ho$pb <- predict_population(base, ho)
print(ho %>% group_by(experiment_id) %>%
        summarise(n_subj = n_distinct(global_subjid), obs_mean = mean(pain_rating),
                  pred_mean = mean(pb, na.rm = TRUE), pct_na = mean(is.na(pb))))


lp <- intersect(c("laser_power_z", "laser_power"), names(mod$model))[1]
bind_rows(
  mod$model %>% mutate(set = "train", experiment_id = as.character(experiment_id)),
  ho %>% mutate(set = "holdout")
) %>% filter(experiment_id == "4") %>%
  group_by(set) %>%
  summarise(n_subj = n_distinct(global_subjid), mean_rating = mean(pain_rating),
            sd_subj_mean = sd(tapply(pain_rating, global_subjid, mean)),
            laser = mean(.data[[lp]]), trials_per_subj = n() / n_distinct(global_subjid))