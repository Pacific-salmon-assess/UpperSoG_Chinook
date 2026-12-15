#-------------------------------------------------------------------------------
# Plot SMU level assessment figures for FSAR
#-------------------------------------------------------------------------------

# INPUTS:
# Conditioning models outputs from population-specific "01" files.
# See "Input Conditioning Model results" section below.

# Population productivity (logalpha): base, low, high, or ensemble

# Aggregated benchmarks for natural-dominated populations
# UMSY:
# "tables/R-OUT_SMU_ref-pt_values_eq-trade-off.base.csv"
# "tables/R-OUT_SMU_ref-pt_values_eq-trade-off.low.csv"
# "tables/R-OUT_SMU_ref-pt_values_eq-trade-off.high.csv"
# "tables/R-OUT_SMU_ref-pt_values_eq-trade-off.ensemble.csv"

# Aggregated lower benchmarks:   'medlBench_Nat' (from 02-PopBenchFig.R)
#  "tables/"BenchmarksSimple_NatPops.base.csv"
#  "tables/"BenchmarksSimple_NatPops.low.csv"
#  "tables/"BenchmarksSimple_NatPops.high.csv"
#  "tables/"BenchmarksSimple_NatPops.ensemble.csv"
# Aggregated upper benchmarks from Equilibrium Trade-off Analysis in file:
#   "tables/R-OUT_SMU_ref-pt_values_eq-trade-off.base.csv"
#   "tables/R-OUT_SMU_ref-pt_values_eq-trade-off.low.csv"
#   "tables/R-OUT_SMU_ref-pt_values_eq-trade-off.high.csv"
#   "tables/R-OUT_SMU_ref-pt_values_eq-trade-off.ensemble.csv"

# OUTPUTS:
# Empirical threshold for aggregate abundances
# File names:
# "tables/EmpiricalUSR.low.csv"
# "tables/EmpiricalUSR.base.csv"
# "tables/EmpiricalUSR.high.csv"
# "tables/EmpiricalUSR.ensemble.csv"

# USR for Quinsam/Campble and entire SMU
  # "tables/USR_SMU.base.csv"
  # "tables/USR_SMU.low.csv"
  # "tables/USR_SMU.high.csv"
  # "tables/USR_SMU.ensemble.csv"
  # "tables/USR_QC.base.csv"

# Four-panel figure for FSAR
# File names:
# "figures/Fourpanel.base.png",
# "figures/Fourpanel.low.png",
# "figures/Fourpanel.high.png"
# "figures/Fourpanel.ensemble.png"
# time-series of empirical values for projection model
# Files names: "Woss_timeseries.csv", "Salmon_timeseries.csv", "Adam_timeseries.csv"
  # in folders: data/CMoutput/base, data/CMoutput/low, data/CMoutput/high, or
  # data/CMoutput/ensemble

#-------------------------------------------------------------------------------

# Libraries
library(patchwork)
library(ggplot2)
library(tidyverse)
library(salmonMSE)
library(here)

#-------------------------------------------------------------------------------
# INPUTS:

prod <- "base"#"base","low", "high", "ensemble"

# Get aggregated lower benchmark:   'medlBench_Nat'
# source(here("02-PopBenchFig.R"))


# Get aggregated lower benchmark:
medlBench_Nat <- read.csv( here(
  "tables",
  paste0("BenchmarksSimple_NatPops.", prod, ".csv"))) %>%
  filter(Benchmark == "Sgen") %>% select("med") %>% sum()

lwrlBench_Nat <-  read.csv( here(
  "tables",
  paste0("BenchmarksSimple_NatPops.", prod, ".csv"))) %>%
  filter(Benchmark == "Sgen") %>% select("lwr_quart") %>% sum()

uprlBench_Nat <-  read.csv( here(
  "tables",
  paste0("BenchmarksSimple_NatPops.", prod, ".csv"))) %>%
  filter(Benchmark == "Sgen") %>% select("upr_quart") %>% sum()

# Get aggregated upper benchmark:
meduBench_Nat <- read.csv(
  here(
  "tables",
  paste0("R-OUT_SMU_ref-pt_values_eq-trade-off.", prod, ".csv")
  )
) %>% filter(variable == "Smsy") %>% pull(mid)

lwruBench_Nat <- read.csv(
  here(
    "tables",
    paste0("R-OUT_SMU_ref-pt_values_eq-trade-off.", prod, ".csv")
  )
) %>% filter(variable == "Smsy") %>% pull(lwr)

upruBench_Nat <- read.csv(
  here(
    "tables",
    paste0("R-OUT_SMU_ref-pt_values_eq-trade-off.", prod, ".csv")
  )
) %>% filter(variable == "Smsy") %>% pull(upr)

# Input Conditioning Model results
if (prod != "ensemble"){
  ERM_QC <- readRDS(paste0("CM/QuinsamCampbell_10.22.26.", prod, ".rds"))
  report_QC <- salmonMSE:::get_report(ERM_QC)

  ERM_Adam <- readRDS(paste0("CM/Adam_10.22.26.", prod, ".rds"))
  report_Adam <- salmonMSE:::get_report(ERM_Adam)

  ERM_Salmon <- readRDS(paste0("CM/Salmon_10.22.26.", prod, ".rds"))
  report_Salmon <- salmonMSE:::get_report(ERM_Salmon)

  ERM_Woss <- readRDS(paste0("CM/Woss_10.22.26.", prod, ".rds"))
  report_Woss <- salmonMSE:::get_report(ERM_Woss)
}

if(prod == "ensemble"){
  # Get number of MC trials (len)
  ERM_len <- readRDS(paste0("CM/QuinsamCampbell_09.29.26.base.rds"))
  report_len <- salmonMSE:::get_report(ERM_len)
  len <- length(report_len)

  # Pull reports for individual runs, for low, base, and high prod scenarios
  ERM_QC_low <- readRDS(paste0("CM/QuinsamCampbell_09.29.26.low.rds"))
  ERM_QC_base <- readRDS(paste0("CM/QuinsamCampbell_09.29.26.base.rds"))
  ERM_QC_high <- readRDS(paste0("CM/QuinsamCampbell_09.29.26.high.rds"))
  # Combine reports, 25% low, 50% base, and 25% high productivity
  report_QC <- c(sample( get_report( ERM_QC_low), len * 0.25),
                 sample( get_report( ERM_QC_base), len * 0.5),
                 sample( get_report( ERM_QC_high), len * 0.25)
  )
  ERM_QC <- ERM_QC_base

  # Pull reports for individual runs, for low, base, and high prod scenarios
  ERM_Woss_low <- readRDS(paste0("CM/Woss_09.29.26.low.rds"))
  ERM_Woss_base <- readRDS(paste0("CM/Woss_09.29.26.base.rds"))
  ERM_Woss_high <- readRDS(paste0("CM/Woss_09.29.26.high.rds"))
  # Combine reports, 25% low, 50% base, and 25% high productivity
  report_Woss <- c(sample( get_report( ERM_Woss_low), len * 0.25),
                   sample( get_report( ERM_Woss_base), len * 0.5),
                   sample( get_report( ERM_Woss_high), len * 0.25)
  )
  ERM_Woss <- ERM_Woss_base

  # Pull reports for individual runs, for low, base, and high prod scenarios
  ERM_Salmon_low <- readRDS(paste0("CM/Salmon_09.29.26.low.rds"))
  ERM_Salmon_base <- readRDS(paste0("CM/Salmon_09.29.26.base.rds"))
  ERM_Salmon_high <- readRDS(paste0("CM/Salmon_09.29.26.high.rds"))
  # Combine reports, 25% low, 50% base, and 25% high productivity
  report_Salmon <- c(sample( get_report( ERM_Salmon_low), len * 0.25),
                     sample( get_report( ERM_Salmon_base), len * 0.5),
                     sample( get_report( ERM_Salmon_high), len * 0.25)
  )
  ERM_Salmon <- ERM_Salmon_base

  # Pull reports for individual runs, for low, base, and high prod scenarios
  ERM_Adam_low <- readRDS(paste0("CM/Adam_09.29.26.low.rds"))
  ERM_Adam_base <- readRDS(paste0("CM/Adam_09.29.26.base.rds"))
  ERM_Adam_high <- readRDS(paste0("CM/Adam_09.29.26.high.rds"))
  # Combine reports, 25% low, 50% base, and 25% high productivity
  report_Adam <- c(sample( get_report( ERM_Adam_low), len * 0.25),
                   sample( get_report( ERM_Adam_base), len * 0.5),
                   sample( get_report( ERM_Adam_high), len * 0.25)
  )
  ERM_Adam <- ERM_Adam_base

}


folder_path <- paste0("data/CMoutput/", prod)
# Make folder for CM results, and put csv file there

if (!dir.exists(here::here(folder_path))) {
  dir.create(here::here(folder_path), recursive = TRUE)
}

#-------------------------------------------------------------------------------
# Get USR for SMU that includes Q/C and natural-dominated systems
#-------------------------------------------------------------------------------

# First get returns to QC
pop <- "QC"
# ERM_QC <- readRDS(paste0("CM/QuinsamCampbell_10.22.26.", prod, ".rds"))
report_QC <- salmonMSE:::get_report(ERM_QC)
samp <- get(paste0("ERM_", pop))
d <- salmonMSE:::get_CMdata(samp@.MISC$CMfit)
year1 <- 1984

report <- get(paste0("report_", pop))

year <- year1 + seq(1, d$Ldyr) - 1
year_borrow <- seq(max(year) - 9, max(year) - 5)

r <- 1
brood <- "FALSE" # Use Calendar Year
index_AEQ <-   match(year_borrow, year)

# Get QC returns from CM = AEQ PT and T catches + escapement, provided in Calendar Year
return_list <- lapply(report, function(i) {
  type <- "All"
  esc <- apply(i$escyear, 1:2, sum)
  morts_PT <- apply(i$cyearPT, 1:2, sum)
  morts_T <- apply(i$cyearT, 1:2, sum)

  AEQ_PT <- salmonMSE:::calc_AEQ(i, index_AEQ = index_AEQ)[, , r] # Always by brood year
  AEQ_T <- array(1, dim(esc))

  if (brood) {
    esc <- salmonMSE:::CY2BY(esc)
    morts_PT <- salmonMSE:::CY2BY(morts_PT)
    morts_T <- salmonMSE:::CY2BY(morts_T)
    AEQ_PT2 <- AEQ_PT
  } else {
    AEQ_PT2 <- array(NA_real_, dim(esc)) # Re-index to align with calendar year
    nt <- nrow(AEQ_PT2)
    na <- ncol(AEQ_PT2)
    for (t in 1:nt) {
      for (a in 1:na) if (t-a+1>0) AEQ_PT2[t, a] <- AEQ_PT[t-a+1, a]
    }
  }
  denom <- rowSums(morts_PT * AEQ_PT2 + morts_T * AEQ_T + esc)

  if (type == "PT") {
    num <- rowSums(morts_PT * AEQ_PT2)
  } else if (type == "T") {
    num <- rowSums(morts_T * AEQ_T)
  } else {
    num <- rowSums(morts_PT * AEQ_PT2 + morts_T * AEQ_T)
  }

  # list(ER = num/denom)
  denom
})


ret_df <- as.data.frame(do.call(rbind, return_list)) %>%
  apply(FUN= quantile, MARGIN = 2, probs = c(0.25, 0.5, 0.75), na.rm=T) %>%
  t() %>% as.data.frame()
ret_df$year <- year1:(year1 + d$Ldyr - 1)
ret_df <- ret_df %>% rename(med = '50%', lwr='25%', upr='75%')


med_ret_df <- as.data.frame(do.call(rbind, return_list))
med_ret_df <- med_ret_df[,(d$Ldyr-9):d$Ldyr]
med_ret_df <- med_ret_df %>%
  apply(quantile, MARGIN = 1, probs = c(0.5), na.rm=T)
med_ret <- quantile(med_ret_df, c(0.25, 0.5, 0.75),  na.rm= T) %>% as.numeric()

# Plot time-series of returns, with average over the last 10 years, median over posterior samples
theme_set(theme_bw())

g_ret_QC <- ggplot(ret_df, aes(x=year, y=med)) +
  geom_line()+
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.1, color= NA,
              show.legend = FALSE) +
  ylab("Returns") +
  xlab("Calendar year") +
  geom_segment(
    aes(x = (year1+d$Ldyr-1-9), y = med_ret[2],#mean(ret_df$med[(d$Ldyr-9):d$Ldyr]),
        xend = (year1+d$Ldyr-1), yend =  med_ret[2]), #mean(ret_df$med[(d$Ldyr-9):d$Ldyr])),
    linetype = "dashed",
    linewidth = 1
  )+ annotate(
    "rect",
    xmin = year1+d$Ldyr-1-9,
    xmax = year1+d$Ldyr-1,
    ymin = med_ret[1],
    ymax = med_ret[3],
    fill = "lightblue",
    alpha = 0.4
  )

ggsave(file.path("figures", "CM", "QC_returns.png"), g_ret_QC,
       height = 5, width = 7)


Natpop_USR <- read.csv( here(
  "tables",
  paste0("R-OUT_SMU_ref-pt_values_eq-trade-off.", prod, ".csv"))) %>%
  filter(variable == "Smsy") %>%
  select(!variable)


Umsy_full <- read.csv( here(
  "tables",
  paste0("R-OUT_SMU_ref-pt_values_eq-trade-off.", prod, ".csv"))) %>%
  filter(variable == "Umsy")

# USR = total ave returns to Q/C over the last 10 years multiplied by (1-UMSY),
# i.e, the fish that would escape if that U was applied x 0.85 and add this to
# the USR for natural dominated systems from equilibrium trade-off plots
# (85% SMSY)
# For lower 25% quantile of USR, pull the lower 25% quantile of returns and nat
# pop USR with the upper 75% quantile of UMSY.
USR_SMU <- NA
USR_SMU[1] <- (median(med_ret_df)) * (1 - Umsy_full$mid) * 0.85 +
  Natpop_USR$mid * 0.85
USR_SMU[2] <- (quantile(med_ret_df, prob=0.25) ) * (1-Umsy_full$upr) * 0.85 +
  Natpop_USR$lwr * 0.85
USR_SMU[3] <- (quantile(med_ret_df, prob=0.75) ) * (1-Umsy_full$lwr) * 0.85 +
  Natpop_USR$upr * 0.85


QC_UB <- NA
QC_UB[1] <- (median(med_ret_df)) * (1 - Umsy_full$mid) * 0.85
QC_UB[2] <- (quantile(med_ret_df, prob=0.25) ) * (1-Umsy_full$upr) * 0.85
QC_UB[3] <- (quantile(med_ret_df, prob=0.75) ) * (1-Umsy_full$lwr) * 0.85

write.csv(USR_SMU, here(
  "tables",
  paste0("USR_SMU.", prod, ".csv")),
  row.names = FALSE
)

write.csv(QC_UB, here(
  "tables",
  paste0("USR_QC.", prod, ".csv")),
  row.names = FALSE
)

#-------------------------------------------------------------------------------
# Now  plots aggregate time-series
#-------------------------------------------------------------------------------

# First get time-series for each populations
for (pop in c("QC", "Woss", "Adam", "Salmon")){

  samp <- get(paste0("ERM_", pop))
  d <- salmonMSE:::get_CMdata(samp@.MISC$CMfit)
  # brood <- FALSE
  # type <- "T"# "PT" #
  if(pop == "QC") year1 <- 1984
  if(pop == "Woss") year1 <- 2001
  if(pop == "Salmon") year1 <- 2002
  if(pop == "Adam") year1 <- 2002

  report <- get(paste0("report_", pop))

  year <- year1 + seq(1, d$Ldyr) - 1
  year_borrow <- seq(max(year) - 9, max(year) - 5)


  catchPT <- sapply(report, getElement, "catchPT") %>%
    apply(1, quantile, probs = c(0.025, 0.5, 0.975)) %>%
    t()
  catchT <- sapply(report, getElement, "catchT") %>%
    apply(1, quantile, probs = c(0.025, 0.5, 0.975)) %>%
    t()


  #spawners
  esc <- sapply(report, getElement, "spawners") %>%
    apply(1, quantile, probs = c(0.025, 0.5, 0.975)) %>%
    t()


  ER <- salmonMSE:::.CM_ER(report, type = "all", r = 1, brood = FALSE,
                           index_AEQ = match(year_borrow, year)) %>%
    apply(1,quantile, probs = c(0.025, 0.5, 0.975), na.rm=T) %>%
    t()


  recr.out <- sapply(report, getElement, "recr")
  # Extracted as vector across years, ages and NO vs HO
  # First create array for every Posterior draw
  splitrow <- function(x){array(x, dim=c(length(year), d$Nages, 2))}

  recr <- seq_len(ncol(recr.out)) %>%
    map(~ splitrow(recr.out[,.x])) %>%
    map (~ .x[,,1] + .x[,,2]) %>% # Sum HO and NO
    map(~ .x[,1] + .x[,2] + .x[,3] + .x[,4] + .x[,5] ) %>% # Sum over ages
    simplify2array() %>%
    apply(FUN = quantile, MARGIN = 1, probs = c(0.025, 0.5, 0.975)) %>% # Extract quantiles
    t()

  df <- data.frame(year = rep(year, 3),
                   catchPT = c(catchPT[,'2.5%'], catchPT[,'50%'], catchPT[,'97.5%']),
                   catchT = c(catchT[,'2.5%'], catchT[,'50%'], catchT[,'97.5%']),
                   esc = c(esc[,'2.5%'], esc[,'50%'], esc[,'97.5%']),
                   ER = c(ER[,'2.5%'], ER[,'50%'], ER[,'97.5%']),
                   recr = c(recr[,'2.5%'], recr[,'50%'], recr[,'97.5%']),
                   label = c( rep("2.5%", length(year)),
                              rep("50%", length(year)),
                              rep("97.5%", length(year))
                   )
  )
  write.table(df, file =
                here::here(paste0("data/CMoutput/", prod, "/", pop, "_timeseries.csv")))

  df_withpop <- df %>% mutate(Pop = pop)
  if(pop == "Woss") df_withpop <- df %>% mutate (Pop = "Nimpkish")
  assign(paste0("Timeseries_", pop), df_withpop)

}

ts <- rbind(Timeseries_QC, Timeseries_Adam, Timeseries_Salmon, Timeseries_Woss)

# ------------------------------------------------------------------------------
# Now pull population-level time series together

# Dataframe for catches

# #To get population-specific plots:
# ts <- ts %>% filter(Pop == "Woss")

ts_catchPT <- ts %>%
  select(c(year, catchPT, label, Pop)) %>%
  pivot_wider(names_from=c(Pop,label), values_from=c(catchPT)) %>%
  filter(year >= 2002) %>%
  mutate(lwr =  rowSums(select(., contains("2.5%")), na.rm = TRUE)) %>%
  mutate(med =  rowSums(select(., contains("50%")), na.rm = TRUE)) %>%
  mutate(upr =  rowSums(select(., contains("97.5%")), na.rm = TRUE)) %>%
  select(c(year, lwr, med, upr)) %>%
  mutate(label="PreterminalCatch")

ts_catchT <- ts %>%
  select(c(year, catchT, label, Pop)) %>%
  pivot_wider(names_from=c(Pop,label), values_from=c(catchT)) %>%
  filter(year >= 2002) %>%
  mutate(lwr =  rowSums(select(., contains("2.5%")), na.rm = TRUE)) %>%
  mutate(med =  rowSums(select(., contains("50%")), na.rm = TRUE)) %>%
  mutate(upr =  rowSums(select(., contains("97.5%")), na.rm = TRUE)) %>%
  select(c(year, lwr, med, upr)) %>%
  mutate(label="TerminalCatch")

ts_catchAll <- ts %>% mutate(catchAll = catchPT + catchT) %>%
  select(c(year, catchAll, label, Pop)) %>%
  pivot_wider(names_from=c(Pop,label), values_from=c(catchAll)) %>%
  filter(year >= 2002) %>%
  mutate(lwr =  rowSums(select(., contains("2.5%")), na.rm = TRUE)) %>%
  mutate(med =  rowSums(select(., contains("50%")), na.rm = TRUE)) %>%
  mutate(upr =  rowSums(select(., contains("97.5%")), na.rm = TRUE)) %>%
  select(c(year, lwr, med, upr)) %>%
  mutate(label="TotalCatch")

catchPT_bp <- ts_catchPT %>%
  filter(year>=2002 & year <=2011) %>%
  pull(med) %>%
  mean()

catchT_bp <- ts_catchT %>%
  filter(year>=2002 & year <=2011) %>%
  pull(med) %>%
  mean()

catchAll_bp <- ts_catchAll %>%
  filter(year>=2002 & year <=2011) %>%
  pull(med) %>%
  mean()

catch <- rbind(ts_catchPT, ts_catchT, ts_catchAll) %>%
  mutate(med=med/1000, upr=upr/1000, lwr=lwr/1000)

# Dataframe for spawners

# For population specific spawner plots
# ts <- ts %>% filter(Pop == "Woss")
# ts_Nsp <- NULL

ts_Tsp <- ts %>% select (c(year, esc, label, Pop)) %>%
  pivot_wider(names_from=c(Pop,label), values_from=c(esc)) %>%
  filter(year >= 2002) %>%
  mutate(lwr =  rowSums(select(., contains("2.5%")), na.rm = TRUE)) %>%
  mutate(med =  rowSums(select(., contains("50%")), na.rm = TRUE)) %>%
  mutate(upr =  rowSums(select(., contains("97.5%")), na.rm = TRUE)) %>%
  select(c(year, lwr, med, upr)) %>%
  mutate(label="Total")

# Spawners from natural-dominated systems
ts_Nsp <- ts %>% select (c(year, esc, label, Pop)) %>%
  filter(Pop != "QC") %>%
  pivot_wider(names_from=c(Pop,label), values_from=c(esc)) %>%
  filter(year >= 2002) %>%
  mutate(lwr =  rowSums(select(., contains("2.5%")), na.rm = TRUE)) %>%
  mutate(med =  rowSums(select(., contains("50%")), na.rm = TRUE)) %>%
  mutate(upr =  rowSums(select(., contains("97.5%")), na.rm = TRUE)) %>%
  select(c(year, lwr, med, upr)) %>%
  mutate(label="Natural")


spawners <- rbind(ts_Tsp, ts_Nsp) %>%
  mutate(med=med/1000, upr=upr/1000, lwr=lwr/1000)

# Calculated empirical alternatives to USR

medspawners <- spawners %>%
  filter(label == "Total") %>%
  pull(med) %>%
  median()*1000

spawners_bp <- spawners %>%
  filter(label == "Total") %>%
  filter(year < 2012 & year > 2001) %>%
  select(med)
avespawners_bp <- mean(spawners_bp$med)*1000

empUSR <- data.frame(medspawners = medspawners, avespawners_bp = avespawners_bp)

write.csv(
  empUSR,
  here(
    "tables",
    paste0("EmpiricalUSR.", prod, ".csv")
  ),
  row.names = FALSE
)



# Dataframe for ER

ts_ER <- ts %>% select (c(year, ER, label, Pop)) %>%
  pivot_wider(names_from=c(label), values_from=c(ER))
ts_ER <- ts_ER %>%
  mutate(lwr =  ts_ER$'2.5%') %>%
  mutate(med =  ts_ER$'50%') %>%
  mutate(upr =  ts_ER$'97.5%') %>%
  select(c(year, Pop, lwr, med, upr)) %>%
  mutate(
    Pop = if_else(Pop == "QC", "Quinsam/Campbell", Pop)
  )

# Dataframe for recruitment
# For population specific recruitment plots
# ts <- ts %>% filter(Pop == "Woss")
# ts_Nrec <- NULL

ts_Trec <- ts %>% select (c(year, recr, label, Pop)) %>%
  pivot_wider(names_from=c(Pop,label), values_from=c(recr)) %>%
  filter(year >= 2002) %>%
  mutate(lwr =  rowSums(select(., contains("2.5%")), na.rm = TRUE)) %>%
  mutate(med =  rowSums(select(., contains("50%")), na.rm = TRUE)) %>%
  mutate(upr =  rowSums(select(., contains("97.5%")), na.rm = TRUE)) %>%
  select(c(year, lwr, med, upr)) %>%
  mutate(label="Total")

# Recruitment from natural-dominated systems
ts_Nrec <- ts %>% select (c(year, recr, label, Pop)) %>%
  filter(Pop != "QC") %>%
  pivot_wider(names_from=c(Pop,label), values_from=c(recr)) %>%
  filter(year >= 2002) %>%
  mutate(lwr =  rowSums(select(., contains("2.5%")), na.rm = TRUE)) %>%
  mutate(med =  rowSums(select(., contains("50%")), na.rm = TRUE)) %>%
  mutate(upr =  rowSums(select(., contains("97.5%")), na.rm = TRUE)) %>%
  select(c(year, lwr, med, upr)) %>%
  mutate(label="Natural")


recruits <- rbind(ts_Trec, ts_Nrec) %>%
  mutate(med=med/1000, upr=upr/1000, lwr=lwr/1000)

#------------------------------------------------------------------------------
# Plots

# Catch
gcatch <- ggplot(catch, aes(x = year, y = med, group = label)) +
         geom_line(aes(colour = label), linewidth = 0.8) +
         geom_ribbon(aes(ymin = lwr, ymax = upr, fill = label), alpha = 0.2, colour=NA) +
        # geom_ribbon(aes(ymin = lwr, ymax = upr, colour = label), alpha = 0.2, colour=NA) +
  ylab("Catch ('000s)") +
  xlab("Year") +
  xlab("Year") +
  annotate("text", x=-Inf, y=Inf , label = "a", hjust= 3, vjust= 1.2, size =5) +
  coord_cartesian(clip = "off") +
  # guides(linewidth = "none") +
  theme_bw() +
  theme(legend.title = element_blank()) +
  theme(panel.grid = element_blank()) +
  theme(
    axis.text = element_text(colour = "grey40"),
    axis.title = element_text(colour = "grey40"),
    axis.line = element_line(colour = "grey40"),
    axis.ticks = element_line(colour = "grey40"),
    panel.border = element_rect(colour = "grey40")
  ) +
  theme(panel.border = element_rect(
    colour = "grey40")) +
  theme(
    legend.position = c(0.05, 0.65),
    legend.justification = c(0, 0),
    legend.background = element_blank(),
    legend.key = element_blank()
  ) +
  guides(colour = guide_legend(reverse = TRUE),
         fill = guide_legend(reverse = TRUE)) #+
  # geom_hline(yintercept= catchAll_bp/1000,
  #            colour= "#619CFF",
  #            linetype= "dashed",
  #            linewidth=0.3) +
  # geom_hline(yintercept= catchPT_bp/1000,
  #            colour= "#F8766D",
  #            linetype= "dashed",
  #            linewidth=0.3) +
  # geom_hline(yintercept= catchT_bp/1000,
  #            colour= "#00BA38",
  #            linetype= "dashed",
  #            linewidth=0.3)

gcatch

# Black and White is too hard to interpret with 3 lines and 3 bands
if (FALSE){
  ggplot(catch, aes(x = year, y = med, group = label)) +
    geom_line(aes(linetype = label, linewidth = label)) +
    scale_linetype_manual(
      values = c(
        TotalCatch = "solid",
        PreterminalCatch = "dashed",
        TerminalCatch = "dotted"
      )
    ) +
    scale_linewidth_manual(
      values = c(
        TotalCatch = 1,
        PreterminalCatch = 0.5,
        TerminalCatch = 0.5
      )
    ) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.2, colour = "black") +
    # geom_ribbon(aes(ymin = lwr, ymax = upr, colour = label), alpha = 0.2, colour=NA) +
    ylab("Catch ('000s)") +
    xlab("Year") +
    theme_classic() +
    theme(legend.title = element_blank())
}

# Spawners
gspawners <- ggplot(spawners, aes(x = year, y = med, group = label)) +
  geom_line(aes(linewidth = label, linetype = label)) +
  scale_linetype_manual(
    values = c(
      Total = "solid",
      Natural = 22
    )
  ) +
  scale_linewidth_manual(
    values = c(
      Total = 1,
      Natural = 0.75
    )
  ) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.2, #colour = "black",
              linetype = "solid", linewidth = 0.1) +
  ylab("Spawners ('000s)") +
  xlab("Year") +
   annotate("text", x=-Inf, y=Inf , label = "b", hjust= 3, vjust= 1.2, size =5) +
  coord_cartesian(clip = "off") +
  guides(linewidth = "none") +
  theme_bw() +
  theme(legend.title = element_blank()) +
  theme(panel.grid = element_blank()) +
  theme(
    axis.text = element_text(colour = "grey40"),
    axis.title = element_text(colour = "grey40"),
    axis.line = element_line(colour = "grey40"),
    axis.ticks = element_line(colour = "grey40"),
    panel.border = element_rect(colour = "grey40")
  ) +
  theme(panel.border = element_rect(
    colour = "grey40")) +
  theme(
    legend.position = c(0.05, 0.75),
    legend.justification = c(0, 0),
    legend.background = element_blank(),
    legend.key = element_blank()
  ) +
  guides(
    linetype = guide_legend(
      override.aes = list(linewidth = 0.75),
      reverse = TRUE
      )
  ) +
  geom_hline(yintercept= medlBench_Nat/1000, colour= "darkred", linetype= "dotted", linewidth=0.7) +
  geom_hline(yintercept= 0.85*meduBench_Nat/1000, colour= "darkgreen", linetype= "dashed", linewidth=0.7) +
  # geom_hline(yintercept= medspawners/1000, colour= "navyblue", linetype= "dashed", linewidth=0.5, alpha=0.4) +
  geom_hline(yintercept= USR_SMU[1]/1000, colour= "navyblue", linetype= "solid", linewidth=0.5, alpha=0.4) +
  annotate(
    "rect",
    xmin = 2002, xmax = 2024,
    ymin = lwrlBench_Nat/1000, ymax = uprlBench_Nat/1000,
    fill = "darkred",
    color = NA,
    alpha = 0.1
    ) +
  annotate(
    "rect",
    xmin = 2002, xmax = 2024,
    ymin = 0.85*lwruBench_Nat/1000, ymax = 0.85*upruBench_Nat/1000,
    fill = "darkgreen",
    color = NA,
    alpha = 0.15
  ) +
  annotate(
    "rect",
    xmin = 2002, xmax = 2024,
    ymin = USR_SMU[2]/1000, ymax = USR_SMU[3]/1000,
    fill = "darkblue",
    color = NA,
    alpha = 0.15
  )




  # + theme(legend.position = "none")

gspawners

# Add 85%SMY and Sgen for natural dominated systems

# ER

UMSY_out <- read.csv( here(
  "tables",
  paste0("R-OUT_SMU_ref-pt_values_eq-trade-off.", prod, ".csv")))
UMSY_med <- UMSY_out %>% filter(variable == "Umsy") %>% pull(mid)
UMSY_lwr <- UMSY_out %>% filter(variable == "Umsy") %>% pull(lwr)
UMSY_upr <- UMSY_out %>% filter(variable == "Umsy") %>% pull(upr)

# Salmon River
year1 <- 2002
d <- salmonMSE:::get_CMdata(ERM_Salmon@.MISC$CMfit)
year <- year1 + seq(1, d$Ldyr) - 1
year_borrow <- seq(max(year) - 9, max(year) - 5)

df <- salmonMSE:::.CM_ER(report_Salmon, type = "T", r =1 , brood = FALSE,
                         index_AEQ = match(year_borrow, year))
ER_Salmon <- apply(df, 2, median, na.rm=T)

# Woss River
year1 <- 2001
d <- salmonMSE:::get_CMdata(ERM_Woss@.MISC$CMfit)
year <- year1 + seq(1, d$Ldyr) - 1
year_borrow <- seq(max(year) - 9, max(year) - 5)

df <- salmonMSE:::.CM_ER(report_Woss, type = "T", r =1 , brood = FALSE,
                         index_AEQ = match(year_borrow, year))
ER_Woss <- apply(df, 2, median, na.rm=T)

ER_Salmon_diff <- round(median(ER_Woss - ER_Salmon)*100)/100

gER <- ggplot(ts_ER, aes(x = year, y = med, group = Pop, colour = Pop,
                            fill = Pop)) +
  geom_line(size = 1) +
  # geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.2, colour=NA) +
  # geom_ribbon(aes(ymin = lwr, ymax = upr, colour = label), alpha = 0.2, colour=NA) +
  ylab("Exploitation Rate") +
  xlab("Year") +
  annotate("text", x=-Inf, y=Inf , label = "c", hjust= 4, vjust= 1.2, size =5) +
  coord_cartesian(clip = "off", xlim = c(1987, 2025)) +
  guides(linewidth = "none") +
  theme_bw() +
  theme(legend.title = element_blank()) +
  theme(panel.grid = element_blank()) +
  theme(
    axis.text = element_text(colour = "grey40"),
    axis.title = element_text(colour = "grey40"),
    axis.line = element_line(colour = "grey40"),
    axis.ticks = element_line(colour = "grey40"),
    panel.border = element_rect(colour = "grey40")
  ) +
  theme(panel.border = element_rect(
    colour = "grey40")) +
  theme(
    legend.position = c(0.05, 0.05),
    legend.justification = c(0, 0),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 8)
  ) +
  geom_hline(yintercept = UMSY_med, colour = "grey10", linetype = "dashed", #"#3EBA62"
             linewidth = 0.6)+
  annotate(
    "rect",
    xmin = 1988, xmax = 2024,
    ymin = UMSY_lwr, ymax = UMSY_upr,
    fill = "grey10", ##3EBA62",
    color = NA,
    alpha = 0.1
  ) +
  geom_hline(yintercept = UMSY_med - ER_Salmon_diff, colour = "grey10", linetype = "dotted", #"#E379B6"
             linewidth = 0.6)+
  annotate(
    "rect",
    xmin = 1988, xmax = 2024,
    ymin = UMSY_lwr - ER_Salmon_diff, ymax = UMSY_upr - ER_Salmon_diff,
    fill = "grey10", ##E379B6",
    color = NA,
    alpha = 0.1
  ) #+
  # geom_hline(
  #   aes(yintercept = UMSY_med,
  #       linetype = "Umsy Nimpkish/QC"),
  #   colour = "grey10",
  #   linewidth = 0.6
  # ) +
  # geom_hline(
  #   aes(yintercept = UMSY_med - ER_Salmon_diff,
  #       linetype = "Umsy Salmon/Adam"),
  #   colour = "grey10",
  #   linewidth = 0.6
  # ) #+
  # scale_linetype_manual(
  #   name = NULL,
  #   values = c(
  #     "Umsy Nimpkish/QC" = "dashed",
  #     "Umsy Salmon/Adam" = "dotted"
  #   )
  # )
  #

# + theme(legend.position = "none")
gER
 # Add UMSY for natural dominated systems

# Recruitment (Total, natural domianated systems)

# Spawners
grec <- ggplot(recruits, aes(x = year, y = med, group = label)) +
  geom_line(aes(linewidth = label, linetype = label)) +
  scale_linetype_manual(
    values = c(
      Total = "solid",
      Natural = 22
    )
  ) +
  scale_linewidth_manual(
    values = c(
      Total = 1,
      Natural = 0.75
    )
  ) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.2, #colour = "black",
              linetype = "solid", linewidth = 0.1) +
  ylab("Recruits ('000s)") +
  xlab("Year") +
  annotate("text", x=-Inf, y=Inf , label = "d", hjust= 3, vjust= 1.2, size =5) +
  coord_cartesian(clip = "off") +
  guides(linewidth = "none") +
  theme_bw() +
  theme(legend.title = element_blank()) +
  theme(panel.grid = element_blank()) +
  theme(
    axis.text = element_text(colour = "grey40"),
    axis.title = element_text(colour = "grey40"),
    axis.line = element_line(colour = "grey40"),
    axis.ticks = element_line(colour = "grey40"),
    panel.border = element_rect(colour = "grey40")
  ) +
  theme(panel.border = element_rect(
    colour = "grey40")) +
  theme(
    legend.position = c(0.05, 0.75),
    legend.justification = c(0, 0),
    legend.background = element_blank(),
    legend.key = element_blank()
  ) +
  guides(
    linetype = guide_legend(
      override.aes = list(linewidth = 0.75),
      reverse = TRUE
    )
  )

# + theme(legend.position = "none")

grec


g4panel <- (gcatch + gspawners)/
  (gER + grec)

ggsave(paste0("figures/Fourpanel.", prod, ".png"), g4panel, height = 6, width = 9)




