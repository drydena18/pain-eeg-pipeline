# debug_laser_fit.R - which laser term breaks "S[[1]] matrix is not +ve definite"?
# Run TWICE from R/gamm/:
#   Rscript debug_laser_fit.R   # 1st run: runs the channel screen until the first
#                               #   post_sf_logratio model, saves its inputs, stops
#   Rscript debug_laser_fit.R   # 2nd run: refits that model with variants
# Writes nothing to results.duckdb (it stops before the fit).
suppressMessages({library(dplyr); library(mgcv)})
cap <- "debug_bam_args.rds"
target <- "post_sf_logratio_between_z"

if (!file.exists(cap)) {
  trace(mgcv::bam, print = FALSE, tracer = bquote({
    if (grepl(.(target), paste(deparse(formula), collapse = ""), fixed = TRUE)) {
      saveRDS(list(formula = formula, data = data), .(cap))
      message("\n>>> captured inputs for ", .(target), " - run the script again")
      quit(save = "no", status = 0)
    }
  }))
  source("channel_core.R")
  stop("target model never fitted")
}

a <- readRDS(cap); d <- a$data; f <- a$formula
cat("Rows", nrow(d), "| subjects", n_distinct(d$global_subjid), "| mgcv", as.character(packageVersion("mgcv")), "\n")
print(f)
for (v in grep("laser", names(d), value = TRUE)) if (is.numeric(d[[v]]))
  cat(sprintf("  %-24s unique %5d  range [%.3f, %.3f]  sd %.3f  NA %d\n", v,
              length(unique(d[[v]])), min(d[[v]], na.rm = TRUE), max(d[[v]], na.rm = TRUE),
              sd(d[[v]], na.rm = TRUE), sum(is.na(d[[v]]))))
print(table(laser_design = d$laser_design, experiment = d$experiment_id, useNA = "ifany"))

tf <- function(form, select = TRUE) tryCatch({
  m <- bam(form, data = d, method = "fREML", select = select, discrete = FALSE, nthreads = 4)
  sprintf("ok (AIC %.1f)", AIC(m))
}, error = function(e) paste("FAIL:", conditionMessage(e)))
labs <- attr(terms(f), "term.labels")
refit <- function(l) reformulate(l, response = "pain_rating")

cat("\nfull model              :", tf(f), "\n")
cat("select = FALSE          :", tf(f, select = FALSE), "\n")
for (l in grep("laser", labs, value = TRUE))
  cat(sprintf("without %-28s: %s\n", l, tf(refit(setdiff(labs, l)))))
lin <- ifelse(grepl("^s\\(laser_between", labs), sub("^s\\((laser_between_[a-z]+_z).*$", "\\1", labs), labs)
cat("between terms linear    :", tf(refit(lin)), "\n")
cr <- sub("^s\\(laser_power_within_z, k = ([0-9]+)\\)$", "s(laser_power_within_z, k = \\1, bs = 'cr')", labs)
cat("within term bs = 'cr'   :", tf(refit(cr)), "\n")