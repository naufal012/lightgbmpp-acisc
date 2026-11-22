# Regenerate renv.lock from the packages installed on the reference machine,
# without needing renv itself. Run from the repository root:
#   Rscript setup/make_lockfile.R
# The lockfile pins every package the R1 code loads plus all its recursive
# dependencies, at the versions installed here. spforest is pinned to a commit.
needed <- c("reticulate", "dplyr", "tidyr", "ggplot2", "spatstat", "spatstat.linnet",
            "spatstat.data", "openxlsx", "RColorBrewer", "viridis", "sp", "sf",
            "lubridate", "readr", "future", "future.apply", "jsonlite", "rstudioapi")
SPFOREST_SHA <- "45b16c9f548ad152cef2b7a8d906a283573b68ab"   # biscio/spforest, 2026-10-09

ip <- installed.packages(fields = c("Repository", "RemoteType"))
missing <- setdiff(needed, rownames(ip))
if (length(missing)) stop("Not installed here: ", paste(missing, collapse = ", "))
deps <- tools::package_dependencies(needed, db = ip, which = c("Depends", "Imports", "LinkingTo"),
                                    recursive = TRUE)
pkgs <- sort(unique(c(needed, unlist(deps))))
pkgs <- pkgs[pkgs %in% rownames(ip) & (is.na(ip[pkgs, "Priority"]) | ip[pkgs, "Priority"] != "base")]

entry <- function(p) list(Package = p, Version = unname(ip[p, "Version"]),
                          Source = "Repository", Repository = "CRAN")
packages <- setNames(lapply(pkgs, entry), pkgs)
# spforest's own CRAN dependencies are already in the list via spatstat/future.
packages$spforest <- list(Package = "spforest", Version = "0.0.0.942", Source = "GitHub",
                          RemoteType = "github", RemoteHost = "api.github.com",
                          RemoteUsername = "biscio", RemoteRepo = "spforest",
                          RemoteRef = SPFOREST_SHA, RemoteSha = SPFOREST_SHA)

lock <- list(R = list(Version = paste(R.version$major, R.version$minor, sep = "."),
                      Repositories = list(list(Name = "CRAN", URL = "https://packagemanager.posit.co/cran/latest"))),
             Packages = packages[order(names(packages))])
jsonlite::write_json(lock, "renv.lock", auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("renv.lock: R %s, %d packages\n", lock$R$Version, length(lock$Packages)))
