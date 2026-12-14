
#-------------------------------------------------------------------------------
# Compile table of USRs- Upper Stock References for SMU, and catch threshold
#-------------------------------------------------------------------------------

# INPUTS:
# Population productivity (logalpha): base, low, high, or ensemble
# 85% SMSY and UMSY from eq. trade-off analysis:
  # "tables/R-OUT_SMU_ref-pt_values_eq-trade-off.base.csv"
  # "tables/R-OUT_SMU_ref-pt_values_eq-trade-off.low.csv"
  # "tables/R-OUT_SMU_ref-pt_values_eq-trade-off.high.csv"
  # "tables/R-OUT_SMU_ref-pt_values_eq-trade-off.ensemble.csv"
# 85% SMSY from aggregate of population-level values:
  # "tables/"BenchmarksSimple_NatPops.base.csv"
  # "tables/"BenchmarksSimple_NatPops.low.csv"
  # "tables/"BenchmarksSimple_NatPops.high.csv"
  # "tables/"BenchmarksSimple_NatPops.ensemble.csv"
# Empirical threshold:
  #"tables/EmpiricalUSR.base.csv"
  #"tables/EmpiricalUSR.low.csv"
  #"tables/EmpiricalUSR.high.csv"
# "tables/EmpiricalUSR.ensemble.csv"
# Habitat-based priors on Smax:
  #"data/UpperSoGChinook_posteriorpredictive_Sept25_iter1.csv"
# Time-series outputs from conditioning model:
  # Folder names:
  # "data/CMoutput/base"
  # "data/CMoutput/low"
  # "data/CMoutput/high"
  # "data/CMoutput/ensemble"
# File names: "Salmon_timeseries.csv"
  # "Adam_timeseries.csv"
  # "Woss_timeseries.csv"
  # QC_timeseries.csv"
# CM inputs for Quinsam Campbell
  # CM/QuinsamCampbell_10.22.26.base.rds")

# OUTPUTS:
# Figure of QC total returns: "figures/CM/
# Table of candidate USRs
  # "tables/USR.base.csv"
  # "tables/USR.low.csv"
  # "tables/USR.high.csv"
  # "tables/USR.ensemble.csv"
# Median historical catches for projection outputs, 2002-2024:
  # "data/CatchAgg.base.csv"
  # "data/CatchAgg.low.csv"
  # "data/CatchAgg.high.csv"
  # "data/CatchAgg.ensemble.csv"
# Median historical catches for projection outputs, 2020-2024:
# "data/CatchAggRecent.base.csv"
# "data/CatchAggRecent.low.csv"
# "data/CatchAggRecent.high.csv"
# "data/CatchAggRecent.ensemble.csv"



#-------------------------------------------------------------------------------
# Libraries
library(patchwork)
library(ggplot2)
library(tidyverse)
library(salmonMSE)
library(here)


#-------------------------------------------------------------------------------
# INPUTS
prod <- "base"#"base","low", "high", "ensemble"

# Equilibrium trade-off ref points (see 02c-EquilibriumTradeOff.R)
EqTradeOff_RP <- read.csv( here(
  "tables",
  paste0("R-OUT_SMU_ref-pt_values_eq-trade-off.", prod, ".csv"))) %>%
  filter(variable == "Smsy") %>%
  select(mid) %>%
  pull

EqTradeOff_RP <- round(EqTradeOff_RP*0.85 , 0)

# Empirical alternative to USR (see 02d-SMUAssessFigs.R)
Emp_RP <- read.csv( here(
  "tables",
  paste0("EmpiricalUSR.", prod, ".csv")
  )
  )

# MSY ref points from conditioning model (see 02-PopBenchFig.R)

CM_RP <- read.csv( here(
  "tables",
  paste0("BenchmarksSimple_NatPops.", prod, ".csv"))) %>%
  filter(Benchmark == "85% SMSY") %>%
  summarize (RP = sum(med)) %>%
  pull()


# Habitat based ref points

Hab_RP <-  read.csv( here(
  "data",
  "UpperSoGChinook_posteriorpredictive_Sept25_iter1.csv"))
  # "UpperSoGChinook_posteriorpredictive_Sept25_iter3.csv"))

Agg_40Smax <- Hab_RP %>%
  summarise(RP = 0.4*sum(exp(logSMAX_median))) %>%
  pull(RP) %>%
  round()
Nat_40Smax <- Hab_RP %>%
  filter(Stock %in% c("Nimpkish", "Adam/Eve", "Salmon")) %>%
  summarise(RP = 0.4*sum(exp(logSMAX_median))) %>%
  pull(RP) %>%
  round()
Agg_20Smax <- Hab_RP %>%
  summarise(RP = 0.2*sum(exp(logSMAX_median))) %>%
  pull(RP) %>%
  round()
Nat_20Smax <- Hab_RP %>%
  filter(Stock %in% c("Nimpkish", "Adam/Eve", "Salmon")) %>%
  summarise(RP = 0.2*sum(exp(logSMAX_median))) %>%
  pull(RP) %>%
  round()


# Get USR for aggregate SMU
USR_SMU <- read.csv( here(
  "tables",
  paste0("USR_SMU.", prod, ".csv"))) %>%
  pull()


# UMSY (see 02c-EquilibriumTradeOff.R)

Umsy <- read.csv( here(
  "tables",
  paste0("R-OUT_SMU_ref-pt_values_eq-trade-off.", prod, ".csv"))) %>%
  filter(variable == "Umsy") %>%
  select(mid) %>%
  pull %>%
  round(2)



#-------------------------------------------------------------------------------
# Combine USRs in to one table

# df <- data.frame(Population = c(rep("Natural-dominated populations",3),
#                  rep("All populations", 3)),
#                  Category = c("Data-rich", "Data-rich",
#                               "Data-limited", "Data-limited",
#                               "Alternative", "Alternative"),
#                  Type = c("Sum of 85% SMSY",
#                           "Aggregate 85%SMSY (eq. trade-off)",
#                           "Sum of 40% SMAX",
#                           "Sum of 40% SMAX",
#                           "50th percentile",
#                           "Average of base period 2002-2011"),
#                  Value = c(CM_RP,
#                            EqTradeOff_RP,
#                            Nat_40Smax,
#                            Agg_40Smax,
#                            round(Emp_RP$medspawners),
#                            round(Emp_RP$avespawners_bp)
#                            )
#                  )

df <- data.frame(Population = c(rep("Natural-dominated populations",2),
                                rep("All populations", 2)),
                 Type = c("Equilibrium trade-off 85%SMSY",
                          "Sum of 85% SMSY",
                          "Aggregate USR",
                          "50th percentile*"),
                 Value = c(round(EqTradeOff_RP),
                           round(CM_RP),
                           round(USR_SMU[1]),
                           # Nat_40Smax,
                           # Agg_40Smax,
                           round(Emp_RP$medspawners)
                           # round(Emp_RP$avespawners_bp)
                 )
)


write.csv(df, here(
  "tables",
  paste0("USR.", prod, ".csv")),
  row.names = FALSE
)




# Get historical catch baseline (50th percentile) (See 02d-SMUAssessFigs.R)

for (pop in c("QC", "Adam", "Salmon", "Woss")){


  catch_med <- read.table(file =
                            here("data",
                                 "CMoutput",
                                 prod,
                                 paste0(pop,"_timeseries.csv"))) %>%
    filter(label=="50%") %>%
    mutate(catch= catchPT + catchT) %>%
    filter (year >=2002) %>% # over available time-series for overlap
    pull(catch) %>%
    median()

  catch_med_recent <- read.table(file =
                            here("data",
                                 "CMoutput",
                                 prod,
                                 paste0(pop,"_timeseries.csv"))) %>%
    filter(label=="50%") %>%
    mutate(catch= catchPT + catchT) %>%
    filter (year >=2014) %>% # over recent 10 years
    pull(catch) %>%
    median()


  catch_med <- data.frame(pop = pop, catch=catch_med)
  catch_med_recent <- data.frame(pop = pop, catch=catch_med_recent)
  assign(paste0("catchMed_", pop), catch_med)
  assign(paste0("catchMedRecent_", pop), catch_med_recent)

}

catchAgg <- rbind(catchMed_QC, catchMed_Adam, catchMed_Salmon, catchMed_Woss)
catchAggRecent <- rbind(catchMedRecent_QC, catchMedRecent_Adam, catchMedRecent_Salmon, catchMedRecent_Woss)
write.csv(catchAgg, here(
  "data",
  paste0("CatchAgg.", prod, ".csv")),
  row.names = FALSE
)

write.csv(catchAggRecent, here(
  "data",
  paste0("CatchAggRecent.", prod, ".csv")),
  row.names = FALSE
)

