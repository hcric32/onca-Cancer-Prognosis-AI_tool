# Installs CINSignatureQuantification (Drews et al., Nature 2022) into the active R library.
# Licence: Available Source Licence (ASL) -- academic, non-commercial use only.
# Commercial use requires a licence from the copyright holders (University of Cambridge / CNIO).
pinned <- "9cd18c73eea407c7e191a1895a896559ca560a41"  # tag v1.2.0

cat(paste(
  "CINSignatureQuantification is licensed for ACADEMIC, NON-COMMERCIAL use only.",
  "Commercial use requires a separate licence from the copyright holders.",
  sep = "\n"), "\n")
if (Sys.getenv("ONCA_ACCEPT_DREWS_LICENCE") != "academic") {
  stop("Set ONCA_ACCEPT_DREWS_LICENCE=academic to confirm academic, non-commercial use.")
}
remotes::install_github(
  "markowetzlab/CINSignatureQuantification",
  ref = pinned, dependencies = FALSE, upgrade = "never"
)
suppressPackageStartupMessages(library(CINSignatureQuantification))
stopifnot(as.character(packageVersion("CINSignatureQuantification")) == "1.2.0")
cat("Installed CINSignatureQuantification", as.character(packageVersion("CINSignatureQuantification")), "\n")
