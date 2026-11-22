# Serial timing pass: runs run_simulation_r1.R for each process in turn, in ONE R
# session, so no two fits ever run at the same time. Report the "Fit Time (mins)"
# from this output, not from the parallel run. Run it with nothing else busy on the
# machine.
#   Rscript R/simulation/timing_pass.R --processes=Poisson,Thomas,LGCP --start=1 --end=30 \
#           --sets=core,baselines --out=results/r1_timing
args <- if (exists("R1_ARGS", envir = globalenv())) get("R1_ARGS", envir = globalenv()) else commandArgs(trailingOnly = TRUE)
hit <- grep("^--processes=", args, value = TRUE)
processes <- if (length(hit)) strsplit(sub("^--processes=", "", hit), ",")[[1]] else c("Poisson", "Thomas", "LGCP")
rest <- args[!grepl("^--processes=", args)]
if (!any(grepl("^--out=", rest))) rest <- c(rest, "--out=results/r1_timing")
script <- file.path(getwd(), "R/simulation/run_simulation_r1.R")
for (p in processes) {
  R1_ARGS <- c(paste0("--process=", p), rest)
  assign("R1_ARGS", R1_ARGS, envir = globalenv())
  source(script, echo = FALSE)
}
