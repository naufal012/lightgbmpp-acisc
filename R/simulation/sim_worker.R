# One simulation job of the pipeline: runs run_simulation_r1.R for its chunk of
# replications in each requested mode, one after the other in this process
# (full-data first, then thinned), so no core idles between the two.
# Expects R1_ARGS (process, start, end, sets, forms, out) and R1_SETTINGS
# (modes, thin_p, pixel_mise), both set by R/pipeline.R.
s <- get("R1_SETTINGS", envir = globalenv())
base_args <- get("R1_ARGS", envir = globalenv())
driver <- file.path(getwd(), "R/simulation/run_simulation_r1.R")
for (mode in s$modes) {
  cat(sprintf("\n########## %s mode ##########\n", mode))
  assign("R1_ARGS", c(base_args, paste0("--thinning=", mode == "thin"), paste0("--thin-p=", s$thin_p),
                      paste0("--pixel-mise=", isTRUE(s$pixel_mise))), envir = globalenv())
  source(driver, echo = FALSE)
}
