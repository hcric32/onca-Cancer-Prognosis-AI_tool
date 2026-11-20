# Installs MutationTimeR (Gerstung et al., Nature 2020; GPL-3) into the active R library.
# Dependencies (VariantAnnotation, VGAM) come from the pixi environment, never upgraded here.
pinned <- "e4e266a494482face03e831322a9df00b1b0ff93"  # gerstung-lab/MutationTimeR master, version 1.00.2

remotes::install_github(
  "gerstung-lab/MutationTimeR",
  ref = pinned, dependencies = FALSE, upgrade = "never"
)
suppressPackageStartupMessages(library(MutationTimeR))
cat("Installed MutationTimeR", as.character(packageVersion("MutationTimeR")), "at", pinned, "\n")
