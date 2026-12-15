#-------------------------------------------------------------------------------
# Run projections for Nimpkish/Woss
#-------------------------------------------------------------------------------

# INPUTS:
# Total hatchery releases:
# file: data/Quinsam/2025-07-23-NimpkishWoss_Chinook_Releases_1970-2024.xlsx

# SOM object, for base case productivity
# (other productivities can be run by changing input SOM, and output location)
# file: SOM/SOM_Nimpkish_base.rds

# OUTPUTS:
# SMSE objects for each model run, across 416 combinations of preterminal ERs
# and hatchery production levels, labeled 1:416
# file: SMSE/Nimpkish/QC1.rds to Nimpkish416.rds

#-------------------------------------------------------------------------------

# Libraries
library(tidyverse)
library(salmonMSE)
library(readxl)

# folder_path <- "SMSE/Nimpkish/NoHatch/NonTV/SimpleFecVul/TF/SingleAge/MedSRPars/NoEnroute/Newphitau"
# folder_path <- "SMSE/Nimpkish/NoHatch/NonTV/SimpleFecVul/TF/MedSRPars/NoEnroute/Newphitau"
# folder_path <- "SMSE/Nimpkish/NoHatch/NonTV"
folder_path <- "SMSE/Nimpkish/NoHatch"
if (!dir.exists(here::here(folder_path))) {
  dir.create(here::here(folder_path), recursive = TRUE)
}

g <- expand.grid(

  # g <- data.frame(u_preterminal = seq(0, 0.5, 0.02)#,# Add in FMSY
  # u_terminal = seq(0, 0.5, 0.02),#,# Add in FMSY
  u_preterminal = seq(0, 0.5, 0.02),#,# Add in FMSY
  n_yearling = 0#hatch_rel * seq(0.5, 2.0, 0.1)
)

nOM <- nrow(g)



  library(snowfall)
  library(parallel)
  sfInit(TRUE, nOM, cpus=(parallel::detectCores()-1))


  tictoc::tic()
  SMSE_list <- sfLapply(1:nrow(g), function(i, g) {
    require(salmonMSE)

    # SOM <- readRDS(file.path("SOM", "SOM_Nimpkish_base_noTV_SimpleFecVul_TF_SingleAge_MedSRPars_NoEnroute_Newphitau.rds")) #a
    # SOM <- readRDS(file.path("SOM", "SOM_Nimpkish_base_noTV_SimpleFecVul_TF_MedSRPars_Noenroute_Newphitau.rds")) #b
    # SOM <- readRDS(file.path("SOM", "SOM_Nimpkish_base_noTV.rds")) #c
    SOM <- readRDS(file.path("SOM", "SOM_Nimpkish_base.rds")) #d
    SOM@Hatchery@n_yearling <- g$n_yearling[i]
    SOM@Harvest@u_preterminal <- g$u_preterminal[i]#0
    # SOM@Harvest@u_terminal <- g$u_terminal[i]
    SMSE <- salmonMSE(SOM)

    # saveRDS(SMSE, file = file.path("SMSE", "Nimpkish", "NoHatch", "NonTV", "SimpleFecVul", "TF", "SingleAge", "MedSRPars", "NoEnroute", "Newphitau", paste0("Nimpkish", i, ".rds")))
    # saveRDS(SMSE, file = file.path("SMSE", "Nimpkish", "NoHatch", "NonTV", "SimpleFecVul", "TF",  "MedSRPars", "NoEnroute",  "Newphitau", paste0("Nimpkish", i, ".rds")))
    # saveRDS(SMSE, file = file.path("SMSE", "Nimpkish", "NoHatch", "NonTV", paste0("Nimpkish", i, ".rds")))
    saveRDS(SMSE, file = file.path("SMSE", "Nimpkish", "NoHatch", paste0("Nimpkish", i, ".rds")))

    invisible()

  }, g = g)
  tictoc::toc()
sfStop()

#------------------------------------------------------------------------------
