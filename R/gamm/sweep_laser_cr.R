# sweep_laser_cr.R - do ALL 45 S1_contra models fit with cr laser smooths?
# Run from R/gamm/ after debug_laser_fit.R has saved debug_bam_args.rds.
# Uses the captured training data (it holds every metric's columns); writes nothing.
suppressMessages({library(dplyr); library(mgcv)})
a <- readRDS("debug_bam_args.rds"); d <- a$data
labs <- attr(terms(a$formula), "term.labels")
base <- labs[!grepl("post_sf_logratio", labs)]

kk <- function(x) max(3L, min(10L, length(unique(na.omit(x))) - 1L))
cr_lab <- function(l) {
  v <- sub("^s\\((laser_[a-z_]+_z).*$", "\\1", l)
  sprintf('s(%s, bs = "cr", k = %d)', v, kk(d[[v]]))
}
base <- ifelse(grepl("^s\\(laser_", base), vapply(base, cr_lab, ""), base)
sm <- function(v) if (length(unique(na.omit(d[[v]]))) < 3) v else sprintf("s(%s, k = %d)", v, kk(d[[v]]))

mets <- setdiff(sub("_between_z$", "", grep("_between_z$", names(d), value = TRUE)), "laser_power")
cat("Laser terms:", grep("laser", base, value = TRUE), "\n", length(mets), "metrics\n\n")

ok <- 0; fails <- character(0)
for (m in c("(baseline)", mets)) {
  rhs <- c(base, if (m != "(baseline)") c(sm(paste0(m, "_between_z")), sm(paste0(m, "_within_z"))))
  t0 <- Sys.time()
  r <- tryCatch({bam(reformulate(rhs, "pain_rating"), data = d, method = "fREML",
                     select = TRUE, discrete = FALSE, nthreads = 4); "ok"},
                error = function(e) paste("FAIL:", conditionMessage(e)))
  cat(sprintf("%-26s %-6s (%.0f s)\n", m, r, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  if (r == "ok") ok <- ok + 1 else fails <- c(fails, m)
}
cat(sprintf("\n%d of %d models fit.%s\n", ok, length(mets) + 1,
            if (length(fails)) paste(" Failed:", paste(fails, collapse = ", ")) else ""))