cat("1. start\n")
source("/home/UWO/darsenea/Documents/GitHub/pain-alpha-dynamics/R/gamm/gamm_defaults.R"); source("/home/UWO/darsenea/Documents/GitHub/pain-alpha-dynamics/R/gamm/helpers/db_helpers.R")
source("/home/UWO/darsenea/Documents/GitHub/pain-alpha-dynamics/R/gamm/helpers/gamm_combo_core.R"); source("/home/UWO/darsenea/Documents/GitHub/pain-alpha-dynamics/R/gamm/helpers/hit_helpers.R")
cat("2. helpers loaded; laser code present:", exists("add_laser_terms"), "\n")

rcon <- init_results_db(gamm_cfg$results_db_path)
print(DBI::dbGetQuery(rcon, "SELECT level, MAX(fitted_at) AS last_fit FROM gamm_fitted GROUP BY level"))

h <- load_hits(rcon, gamm_cfg$feature_set, decomposition = gamm_cfg$metric_decomposition)
cat("3. hits:", nrow(h), "\n")
if (nrow(h) > 0) {
  mod <- readRDS(h$rds_path[1])
  cat("4. model:", h$rds_path[1], "\n")
  print(formula(mod))
  cat("laser_spec stored:", !is.null(mod$laser_spec), "\n")
  print(mod$laser_spec)
}
close_results_db(rcon)
cat("5. done\n")