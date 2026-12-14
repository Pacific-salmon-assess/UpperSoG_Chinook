
#------------------------------------------------------------------------------
# Set up Operating Model (OM) inputs for Quinsam/Campbell Rivers
#------------------------------------------------------------------------------

# INPUTS:

# Conditioning models outputs from population-specific "01" files.
# See "Input Conditioning Model results" section below.

# Total hatchery releases from Quinsam and Campbell release sites, all release types
# "data/Quinsam/2025-07-23-Quinsam_Chinook_Releases_1970-2024.xlsx"

# Non-brood removals from the spawning grounds (p_remove), e.g., CWT sampling
# "data/Quinsam/2026-02-11-QuinsamRiverChinook-RiverReturns-1981-2023.xlsx"

# As provided below, OM specifications and all biological, harvest, hatchery and habitat parameter inputs
# Including a choice of base, low or high first-year marine survival scenarios

# OUTPUTS:
# SOM object, for each of 3 marine survival scenarios
# SOM/SOM_QC_base.rds
# SOM/SOM_QC_low.rds
# SOM/SOM_QC_high.rds

#-------------------------------------------------------------------------------
# Libraries
library(tidyverse)
library(salmonMSE)

#-------------------------------------------------------------------------------
# OM specifications
maxage <- 5
nsim <- 500
proyears <- 30
n_g <- 1
year1 <- 1984 # from conditioning model
msurv <- "base"#"base" #"low" #"high"
# for estimated mean at 25th and 75th percentiles
# also used for file name of SOM
wtdev <- "base" #"low", "high"
# for magnitude of deviations from egg-smolt relationship (0.75x and 1.25x)
som_name <- "QC base" #"QC base" #"QC low msurv" # "QC high msurv" # for internal naming

# Input Conditioning Model results
ERM_QuinsamCampbell <- readRDS("CM/QuinsamCampbell_10.22.26.base.rds")

report <- salmonMSE:::get_report(ERM_QuinsamCampbell)
set.seed(24)
sim_samp <- sample(seq(1, length(report)), nsim)
# sim_years <- sample(seq(1, d$Ldyr), proyears)
d <- salmonMSE:::get_CMdata(ERM_QuinsamCampbell@.MISC$CMfit)
pars <- rstan::extract(ERM_QuinsamCampbell)

#-------------------------------------------------------------------------------
#### Biological inputs

### Natural mortality - NOS ----
Mjuv_NOS <- array(0, c(nsim, maxage-1, proyears, n_g))

# Marine survival from CTC 23-06 p. 9
M_CTC <- -log(1 - c(0.9, 0.3, 0.2, 0.1, 0.1))

# Age 1 value of Marine survival
# Draw random values

# # Last year mortality
# df <- sapply(report, getElement, "mo", simplify = "array")[,1,d$Ldyr] # year x age x sim, only age 1
# exp(-quantile(df, prob = c(0.25, 0.5, 0.75)))

# Sample from of all years mortality
df <- sapply(report, getElement, "mo", simplify = "array")[,1,] # year x age x sim, only age 1
df.mean <- apply(df, 2, mean)[sim_samp]
#exp(-quantile(df[sim_samp_long], prob = c(0.25, 0.5, 0.75)))

set.seed(23)
sim_samp_long <- sample(seq(1, length(report) * d$Ldyr), nsim*proyears)
m1_sample_long <- df[sim_samp_long]

# #Alternative way to sample M across all years and MC samples
# m1_sample_long <- t(df[sim_years,sim_samp])


# exp(-quantile(df[sim_samp_long], prob = c(0.25, 0.5, 0.75)))
# exp(-quantile(df, prob = c(0.25, 0.5, 0.75)))
upr25_ms <- exp(-quantile(df, prob = 0.25)) # This actually upper (25th)
lwr25_ms <- exp(-quantile(df, prob = 0.75)) # This actually lower (75th)
med_ms <- exp(-quantile(df, prob = 0.5))

# Plot distribution of survival first year at sea, with sens analysis values
if(FALSE){
  df_base <- data.frame(x = exp(-m1_sample_long))

  df_sd <- sapply(report, getElement, "mo", simplify = "array") %>%
    apply(1:2, quantile, probs = c(0.025, 0.5, 0.975)) %>%
    reshape2::melt() %>%
    mutate(Year = Var2) %>%
    mutate(Age = paste("Age", Var3)) %>%
    reshape2::dcast(Year + Age ~ Var1, value.var = "value") %>%
    filter(Age=='Age 1')

  # Transform percentage ER to logistic distribution before sampling
  s1_mu_low <- mean(qlogis(lwr25_ms)) #mean(qlogis(0.002))
  s1_mu_high <- mean(qlogis(upr25_ms)) #mean(qlogis(0.01))
  s1_mu_med <- mean(qlogis(med_ms)) #mean(qlogis(0.002))


  # Sample from a distrubtion with lower and higher mean values
  s1_sd <- sd(qlogis(exp(-df_sd$'50%')))
  set.seed(234)
  s1_sim_low  <- matrix(rnorm(nsim * proyears, s1_mu_low, s1_sd), nsim, proyears)
  # Back transform ERs to % and then to instantaneous mortality
  s1_sim_trans_low <- plogis(s1_sim_low)
  m1_sample_long_low <- -log(s1_sim_trans_low)
  set.seed(234)
  s1_sim_high <- matrix(rnorm(nsim * proyears, s1_mu_high, s1_sd), nsim, proyears)
  # Back transform ERs to % and then to instantaneous mortality
  s1_sim_trans_high <- plogis(s1_sim_high)
  m1_sample_long_high <- -log(s1_sim_trans_high)
  set.seed(234)
  s1_sim_med <- matrix(rnorm(nsim * proyears, s1_mu_med, s1_sd), nsim, proyears)
  # Back transform ERs to % and then to instantaneous mortality
  s1_sim_trans_med <- plogis(s1_sim_med)
  m1_sample_long_med <- -log(s1_sim_trans_med)

  df_base$high <-  as.numeric(exp(-m1_sample_long_high))
  df_base$low <-  as.numeric(exp(-m1_sample_long_low ))
  df_base$med <-  as.numeric(exp(-m1_sample_long_med ))

  # scale_factor <- 14

  (g <- ggplot(df_base, aes(x=med)) + # (aes(x=x))
      # geom_histogram(alpha=0.1, col = grey(0.4)) +#, linewidth=1.2, fill = "grey") +
      geom_vline(xintercept = upr25_ms, linetype = "dashed", col = "#F8766D") +#0.002
      geom_vline(xintercept = lwr25_ms, linetype = "dashed", col = "#00BFC4") +#0.01
      geom_vline(xintercept = median(exp(-m1_sample_long)), linetype = "solid", #m1_sample
                 col = grey(0.4)) +
      xlab("Marine survial to age-2") +
      ylab("Density") +
      xlim(0, 0.025) +
      geom_density(
        aes(x = high),#, y = after_stat(density * scale_factor)),
        colour = "#F8766D",
        linewidth = 0.8,
        fill = "#F8766D",
        alpha = 0.1
      ) +
      geom_density(
        aes(x = low),#, y = after_stat(density * scale_factor)),
        colour = "#00BFC4",
        linewidth = 0.8,
        fill = "#00BFC4",
        alpha = 0.1
      ) +
      geom_density(
        aes(x = med),#, y = after_stat(density * scale_factor)),
        colour = "grey40",
        linewidth = 0.8,
        fill = "grey40",
        alpha = 0.1
      ) +
      annotate(
        "text",
        x = upr25_ms*1.1,
        y = 250,
        label = round(upr25_ms,4),
        size = 3,
        colour = "#F8766D",
        angle = 90
      ) +
      annotate(
        "text",
        x = lwr25_ms*1.15,
        y = 250,
        label = round(lwr25_ms,4),
        size = 3,
        colour = "#00BFC4",
        angle = 90
      ) +
        # scale_y_continuous(
      #   name = "Count",
      #   sec.axis = sec_axis(
      #     ~ . / scale_factor,
      #     name = "Density"
      #   )
      # ) +
      theme_bw() +
      theme(
        panel.grid = element_blank()
      )
  )

  ggsave(file.path("figures", "msurv_dist.png"), g, height = 4, width = 5)
}


# Under alternative mo assumptions (low and high): making a parametric
# distribution from all years
if(msurv %in% c("low", "high")){
  df <- sapply(report, getElement, "mo", simplify = "array") %>%
    apply(1:2, quantile, probs = c(0.025, 0.5, 0.975)) %>%
    reshape2::melt() %>%
    mutate(Year = Var2) %>%
    mutate(Age = paste("Age", Var3)) %>%
    reshape2::dcast(Year + Age ~ Var1, value.var = "value") %>%
    filter(Age=='Age 1')

  # Transform percentage ER to logistic distribution before sampling
  if(msurv == "low") s1_mu <- mean(qlogis(lwr25_ms)) #mean(qlogis(0.002))
  if(msurv == "high") s1_mu <- mean(qlogis(upr25_ms)) #mean(qlogis(0.01))


  # Sample from a distrubtion with lower and higher mean values
  s1_sd <- sd(qlogis(exp(-df$'50%')))
  set.seed(234)
  s1_sim  <- matrix(rnorm(nsim * proyears, s1_mu, s1_sd), nsim, proyears)
  # Back transform ERs to % and then to instantaneous mortality
  s1_sim_trans <- plogis(s1_sim)
  m1_sample_long <- -log(s1_sim_trans)


  # ## OR r: preserve the intra and inter annual variablity in year1 marine M
  # ##  from the sample used for the base case: m1_sample_long
  # ## First logistic transform the % ER to calculate SD, inter and intra-annually
  # m1_sample_long_logisER <- qlogis(exp(-m1_sample_long))
  # sd_years <- median(apply(m1_sample_long_logisER, 1, sd, na.rm=T))
  # sd_samp <- median(apply(m1_sample_long_logisER, 2, sd, na.rm=T))
  # s1_sim <- rnorm(proyears,s1_mu, sd_years)
  # s1_sim_mat <- s1_sim %>%
  #   map(~rnorm(nsim, mean = .x, sd = sd_samp)) %>%
  #   reduce(cbind)
  # s1_sim_mat_trans <- plogis(s1_sim_mat)
  # m1_sample_long <- -log(s1_sim_mat_trans)
  #
  # # However, this does not preserve the covariance between parameters, but uncertainty in annual M is small compared with internannual varaiblity, so perhaps this is neglible

}

# Mortality during the first year in the ocean
Mjuv_NOS[, 1, , 1] <- m1_sample_long


# Age 2-5
Mjuv_NOS[, 2, , ] <- M_CTC[2]
Mjuv_NOS[, 3, , ] <- M_CTC[3]
Mjuv_NOS[, 4, , ] <- M_CTC[4]

### Maturity ----
# Take maturity average from the 5 most recent brood years (2020-2024)
# Consider changing to earlier/longer period if recent ppns are less reliable
matt <- sapply(report, getElement, "matt", simplify = "array") %>%
  aperm(c(1, 2, 4, 3))
matt_avg <- apply(matt[seq((d$Ldyr-4), d$Ldyr), , ,1], c(2,3), mean)
# matt_avg <- apply(matt[seq(1, 5), , ,1], c(2,3), mean)
# apply (matt_avg,1,median)

# Assume average maturity
p_mature <- array(0, c(nsim, maxage, proyears))
p_mature[] <- matt_avg[, sim_samp] %>% t() %>%
  array(c(nsim, maxage,  proyears))

# matt.x <- apply(p_mature,2,mean)

# matt_ppn <- NA
# matt_ppn[1] <- matt.x[1]
# matt_ppn[2] <- matt.x[2]-matt.x[1]
# matt_ppn[3] <- matt.x[3]-matt.x[2]
# matt_ppn[4] <- matt.x[4]-matt.x[3]
# matt_ppn[5] <- matt.x[5]-matt.x[4]
#
# Eggs/total spawner: Walters and Korman (2024) removing age6=3000; Filipovic et al. (in revision) RPA.
fec_QC <- c(0, 0, 800, 2000, 2500)
# This is assumed to already account for ppn female as age-3 fecundity is so low
# Account for pre-spawn mortality (5%)
fec <- fec_QC * 0.95



phi <- sapply(report[sim_samp], getElement, "epro")
tau <- sapply(report[sim_samp], getElement, "spro")

SRbeta <- sapply(report[sim_samp], getElement, "beta")
Emax <- 1/SRbeta
Smax <- Emax * tau/phi
kappa <- as.numeric(exp(pars$log_cr[sim_samp]))

wt <- pars$wt
wt <- wt[sim_samp_long]
if("wtdev" == "low"){ wt <- pars$wt[sim_samp_long] * 0.75 }
if("wtdev" == "high"){ wt <- pars$wt[sim_samp_long] * 1.25 }
wt_mat <- matrix(exp(-wt), nsim, proyears)

# # Alternative method preserves correlatoin among parameter samples
# wt_mat <- exp(-wt[sim_samp, sim_years])

if(FALSE){ #Plot fo sensitivty analyses
  df <- data.frame(wt = as.numeric(pars$wt) )
  df$low <- as.numeric(pars$wt) * 0.75
  df$high <- as.numeric(pars$wt) * 1.25
  (gwtQC <- ggplot(df, aes(x=wt)) +
      geom_density(
        aes(x = high),#, y = after_stat(density * scale_factor)),
        colour = "#F8766D",
        linewidth = 0.8,
        fill = "#F8766D",
        alpha = 0.1
      ) +
      geom_density(
        aes(x = low),#, y = after_stat(density * scale_factor)),
        colour = "#00BFC4",
        linewidth = 0.8,
        fill = "#00BFC4",
        alpha = 0.1
      ) +
      geom_density(
        aes(x = wt),#, y = after_stat(density * scale_factor)),
        colour = "grey40",
        linewidth = 0.8,
        fill = "grey40",
        alpha = 0.1
      ) +
      theme_bw() +
      theme(
        panel.grid = element_blank()
      ) +
      xlab("Annual deviations in egg-smolt relationship") +
      labs(subtitle = "Quinsam/Campbell") +
      coord_cartesian(xlim = c(-8, 8))
  )

}
# Create the BIO object for salmonMSE
Bio <- new(
  "Bio",
  maxage = maxage,
  n_g = n_g,
  p_LHG = 1,
  p_mature = p_mature,# Includes random variability
  SRrel = "Ricker",
  kappa = kappa,# Includes random variability
  Smax = Smax,# Includes random variability
  SRdev = wt_mat, # Matrix of egg-smolt annual deviations from Ricker curve
  phi = phi,
  tau = tau,
  Mjuv_NOS = Mjuv_NOS, # Includes random variability in 1st year M
  p_female = 1, # p_female specified in fecundity
  fec = fec,
  s_enroute = (1 - 0.1)# M.  Clarke pers. comm. (2025), same as CM
)

#-------------------------------------------------------------------------------
### Harvest, fishery vulnerability

# To estimate AEQ ERs, borrow information on population parameters
# for the last generation
year <- year1 + seq(1, d$Ldyr) - 1
year_borrow <- seq(max(year) - 9, max(year) - 5)

# AEQ ERs (matrix of dimensions Mcdraws x years)
UPT <- salmonMSE:::.CM_ER(report, brood = FALSE, type = "PT",  r = 1,
                          index_AEQ = match(year_borrow, year)) %>% t()
UT <- salmonMSE:::.CM_ER(report, brood = FALSE, type = "T",  r = 1,
                         index_AEQ = match(year_borrow, year)) %>% t()

# Take median AEQ UPT and UT in the last 5 years, and take the average of those
# values to project forward
UPTrange <-  UPT %>%
  apply(2, quantile, probs = c(0.025, 0.5, 0.975), na.rm=T) %>%
  t()
UPTmed <- UPTrange[seq((d$Ldyr - 4),d$Ldyr), "50%"] %>%
  mean()
UTrange <-  UT %>%
  apply(2, quantile, probs = c(0.025, 0.5, 0.975), na.rm=T) %>%
  t()
UTmed <- UTrange[seq((d$Ldyr - 4),d$Ldyr), "50%"] %>%
  mean()

# No random variability included
u_preterminal <- matrix(UPTmed, nrow=nsim, ncol=proyears)
u_terminal <- matrix(UTmed, nrow=nsim, ncol=proyears)

vulPT <- sapply(report[sim_samp], getElement, "vulPT")
vulT <- sapply(report[sim_samp], getElement, "vulT")

## Median over MC samples
# sapply(report, getElement, "vulPT") %>% apply(1, median)
# sapply(report, getElement, "vulT") %>% apply(1, median)


Harvest <- new(
  "Harvest",
  type_PT = "u",
  type_T = "u",
  u_preterminal = u_preterminal,
  u_terminal = u_terminal,
  MSF_PT = FALSE,
  MSF_T = FALSE,
  release_mort = c(0.1,0.1), #mark-selective fishery not included for this stock
  vulPT = t(vulPT),
  vulT = t(vulT)
)


#-------------------------------------------------------------------------------
### Hatchery
# Number of release groups
n_r <- 1

# Natural mortality HOS
Mjuv_HOS <- array(0, c(nsim, maxage-1, proyears, n_r))

# Age 1 survival
# Assume same as NOS- including internannual variability
Mjuv_HOS[, 1, , 1] <- Mjuv_NOS[, 1, , 1]

# Age 2 survival
Mjuv_HOS[, 2, , ] <- M_CTC[2]
Mjuv_HOS[, 3, , ] <- M_CTC[3]
Mjuv_HOS[, 4, , ] <- M_CTC[4]

# Total hatchery releases from Quinsam and Campbell release sites, all release types
rel_Quinsam.x <- readxl::read_excel(
  file.path("data", "Quinsam", "2025-07-23-Quinsam_Chinook_Releases_1970-2024.xlsx"),
  sheet = "Actual Release"
)

# Suggestion from Brendan Zoehner, SEP, to include all Quinsam sites and Cold
# Creek (for Quinsam River) and Campbell sites, Elk R Chanel sites and Second Is
# (for Campbell River). Discovery Pass and Orange Pt are seapen releases, likely
# impacting both Quinsam and Campbell (8 Oct 2025)
rel_Quinsam <- rel_Quinsam.x %>%
  filter(str_starts(RELEASE_SITE_NAME, "Quinsam") |
           str_starts(RELEASE_SITE_NAME, "Cold") |
           str_starts(RELEASE_SITE_NAME, "Campbell") |
           str_starts(RELEASE_SITE_NAME, "Elk") |
           str_starts(RELEASE_SITE_NAME, "Second") |
           str_starts(RELEASE_SITE_NAME, "Discovery") |
           str_starts(RELEASE_SITE_NAME, "Orange") |
           str_starts(RELEASE_SITE_NAME, "Deepwater") |
           str_starts(RELEASE_SITE_NAME, "Drew") |
           str_starts(RELEASE_SITE_NAME, "Taku") ) %>%
  filter(RELEASE_STAGE_NAME %in% c("Smolt 0+", "Seapen 0+")) %>%
  summarise(n_rel = sum(TotalRelease), .by = c(RELEASE_YEAR)) %>%
  arrange(RELEASE_YEAR)

# Average hatchery releases from Q/C over last 5 years
hatch_rel <- rel_Quinsam %>%
  filter(RELEASE_YEAR %in% c(max(RELEASE_YEAR) - seq(4, 0))) %>%
  pull(n_rel) %>%
  mean()

## Strays removed
# stray <- c(0, 0, 7, 28,  17) #Annual strays,"45 (Age-2:0, Age 3: 7, Age 4: 28, Age 5: 17)",Hatchery,Weil et al. 2025; Proportions mean age-at-maturity Quinsam/Campbell 2018-2023,,,,,,,,,
# OM documentation says:
# @slot stray Matrix `[np, np]` where `np = length(Bio)` and row `p` indicates
# the re-assignment of hatchery fish to each population when they mature (at the
# recruitment life stage). For example,
# `SOM@stray <- matrix(c(0.75, 0.25, 0.25, 0.75), 2, 2)` indicates that 75 %
# of mature fish return to their natal river and 25 % stray in both populations.
# By default, an identity matrix is used (no straying).


# Removals for other purposes (p_remove), e.g., CWT sampling
# Non-brood removals are primarily HO fish. Assume 100% HOS
# Non-brood removals are also selective for older male fish, but this is not accounted for
rem_Quinsam.x <- readxl::read_excel(
  file.path("data", "Quinsam", "2026-02-11-QuinsamRiverChinook-RiverReturns-1981-2023.xlsx"),
  sheet = "River Returns"
)
names(rem_Quinsam.x)[names(rem_Quinsam.x)=="Sex/Maturity"] <- "SexMaturity"

# Sum removals for non-brood purposes (Brendan Zoehner pers. comm. 12 Feb 26)
rem_Quinsam <- rem_Quinsam.x %>%
  filter(SexMaturity == "Male"| SexMaturity == "Female") %>%
  mutate(OtherRemovals = rowSums(across(c("04Excess To Spawning Req (ESSR)",
                                          "05Sold",
                                          "06Holding Mortalities",
                                          "07Used For Other Purposes/Other Mortalities")),
                                 na.rm=TRUE)) %>%
  rename("year" = "Recovery Year") %>%
  group_by(year) %>% summarise(OtherRemovals_Sum= sum(OtherRemovals, na.rm=T))

# # What ppn are non-brood removals to natural spawners?
# # (assuming taken after brood removals and enroute M, so ppn is the ppn of removals to natural spawners not total escapement)
# # First get total escapement (used in CM), and 'natural spawners' which account for all removals
# pop <- c("Quinsam", "Campbell")
# pop.cap <- str_to_upper(pop)
# esc_all <- readxl::read_excel(
#   file.path("data", "Quinsam", "fsar-sog-cn-cq-nuseds_2025.xlsx"),
#   sheet = "Data") %>%
#   filter(StAD_Use == 1) %>%
#   rename(WaterbodyName = "Waterbody Name") %>%
#   filter(str_starts(WaterbodyName, pop.cap[1]) |
#            str_starts(WaterbodyName, pop.cap[2])) %>%
#   rename(year = "Analysis Year") %>%
#   rename(esc.x = "Max Estimate") %>%
#   mutate(nat_spawners =
#            ifelse(is.na(`Natural Spawners Adult`), `Natural Spawners Total`, `Natural Spawners Adult`)) %>%
#   summarise(
#     escapement = sum(esc.x),
#     nat_spawners = sum(nat_spawners),
#     .by = c(year)
#   ) %>%
#   select (year, escapement, nat_spawners)

## Calculate the ppn removed from the total natural spawners
# esc_rem <- left_join(rem_Quinsam, esc_all) %>%
#   mutate(nat_spawners_wOR = OtherRemovals_Sum + nat_spawners) %>%
#   mutate(ppnOR = OtherRemovals_Sum/nat_spawners_wOR)
# ppnRemove <- mean(esc_rem$ppnOR[(length(esc_rem$ppnOR-6)):length(esc_rem$ppnOR)])
# 0.102
# However, removals should be applied to HOS, not total spawners


# What ppn are non-brood removals to hatchery-origin spawners?
# (these removals are selectively taken from marked fish for CWT purposes)
# Get HOS from syear[,,2]: Array slice 1 = natural origin fish, 2 = hatchery fish
syear <- sapply(report, getElement, "syear")
splitrow <- function(x){array(x, dim=c(d$Ldyr, d$Nages, 2))}

hos <- seq_len(ncol(syear)) %>%
  map(~ splitrow(syear[,.x])) %>%
  # map (~ .x[,,1] + .x[,,2]) %>% # Sum HO and NO
  map(~ .x[,1,] + .x[,2,] + .x[,3,] + .x[,4,] + .x[,5,] )  %>% # Sum over ages
  map(~ .x[,2]) %>% # Take only hatchery-origin fish
  simplify2array() %>%
  apply(FUN = quantile, MARGIN = 1, probs = c(0.025, 0.5, 0.975)) %>% # Extract quantiles
  t() %>% as.data.frame() %>% select("50%") %>%
  mutate(year=seq(year1, year1+d$Ldyr-1)) %>%
  rename(HOS = '50%')


## Calculate the ppn removed from the hatchery-origin natural spawners from the
## last 6 years, assuming mark selectivity for removals
esc_rem <- left_join(rem_Quinsam, hos) %>%
  mutate(HOS_wOR = OtherRemovals_Sum + HOS) %>%
  mutate(ppnOR = OtherRemovals_Sum/HOS_wOR)
ppnRemove_HOS <-
  mean(esc_rem$ppnOR[(length(esc_rem$ppnOR-6)):length(esc_rem$ppnOR)])
# 0.137
# Apply ppnRemove_HOS value to  hatchery object below, or in a
# premove_HOS function in script 4

h2 <- EnvStats::rnormTrunc(nsim, 0.25, 0.15, min = 0, max = 0.5)

# f_brood <- function(NO, HO, stray, m = 0, pmax_esc = 0.7) {
#
#   NOB <- array(0, dim(NO))
#   HOB_marked <- HOB_unmarked <- array(0, dim(HO))
#   HOB_stray <- array(0, dim(stray))
#
#   # This function will take the maximum amount of brood (pmax_esc = 0.7, 0.8, etc of escapement)
#   # of age 4 and 5, not selective for brood origin
#   # However, salmonMSE will return brood that exceeds release target
#   # Assume there are no strays in the system
#   ptake <- c(0, 0, 0, rep(pmax_esc, 2))
#
#   NOB[] <- ptake * NO
#   HOB_unmarked[] <- ptake * (1 - m) * HO
#   HOB_marked[] <- ptake * m * HO
#
#   list(NOB = NOB, HOB_marked = HOB_marked, HOB_unmarked = HOB_unmarked, HOB_stray = HOB_stray)
# }


Hatchery <- new(
  "Hatchery",
  n_r = n_r,
  n_yearling = hatch_rel, # Quinsam traditionals
  n_subyearling = 0,
  s_prespawn = 1, # Fecundity already adjusted for pre-spawn survival from M. Clarke life-cycle table, both hatchery and natural origin (M. Clarke DFO Science pers. comm.)
  s_egg_smolt = 0.9, # Brown et al. (2026) &  B. Zoehner 10% mortality egg-release = 1-0.1   #(1 - 0.98 x 0.9)=11.8% or 88.2%surv when combined with below
  s_year_smolt = 0.98,# B.Zoehner & M. Clarke pers. comm. 2% mortality release-smolt for QC
  s_egg_subyearling = 1,
  Mjuv_HOS = Mjuv_HOS,
  p_mature_HOS = p_mature, # Assume same maturity at NOS
  # stray_external = matrix(c(rep(0, 5), stray), maxage, 2),
  gamma = 0.8,  # HSRG standard, Sarita AHA inputs
  m = 1, # for purposes of premove_HOS for CWT sampling with is selective for marks. A different assumption (m=0) is made for f_brood - brood take rule is not selective for marks
  pmax_esc = 0.7, # Ignored if using Brood rule in projection.R file #SEP guideline = 0.33. but removals are up to to 63% of total returns to Quinsam (1-esc$p_spawn),
  pmax_NOB = 1.0, # Ignored if using Brood rule in projection.R file #SEP guideline 0.5, suggested by Lian
  # f_brood = f_brood,  # Function defined in script 4
  ptarget_NOB = NA_real_,  # TBD
  phatchery = NA_real_, #proportion of escapement that actually spawn from input data to CM #CHECK # Stand-in for ESSR fishery with HOS exploitation rates of 0.5, 0.75, or 1
  hatchery_MSF = FALSE,
  premove_HOS = ppnRemove_HOS, #0, Fish removed for non-brood purposes, e.g. CWT. Alternative option in a function described in script 4.
  premove_NOS = 0,
  fec_brood = fec, #Assume the same age-specific fecundity in brood as in escapement
  fitness_type = c("Ford", "none"),
  theta = c(100, 80),
  rel_loss = rep(0, 3),
  zbar_start = c(90, 80),
  fitness_variance = 100,
  phenotype_variance = 10,
  heritability = h2,
  fitness_floor = 0.01
)
#-------------------------------------------------------------------------------
### Historical object

# Calculate Initial Njuv
# Sample abundance from final year with complete brood life cycle
nyears_cm <- d$Ldyr - 5

Njuv <- sapply(report[sim_samp], getElement, "N", simplify = "array") # year x age x origin x sim

# Matrix sims x ages x 1 (last dimension for number of life-history or hatchery release groups)
Njuv_NOS <- array(Njuv[nyears_cm, , 1, ], c(maxage, nsim, 1)) %>% aperm(c(2,1,3))
Njuv_HOS <- array(Njuv[nyears_cm, , 2, ], c(maxage, nsim, 1)) %>% aperm(c(2,1,3))



Historical <- new(
  "Historical",
  InitNjuv_NOS = Njuv_NOS,
  InitNjuv_HOS = Njuv_HOS
)



#-------------------------------------------------------------------------------
### Habitat

# megg is realized egg-smolt mortality rate, and exp(-megg) is egg-smolt survival
megg <- sapply(report[sim_samp], getElement, 'megg')
alpha <- sapply(report[sim_samp], getElement, 'alpha')
beta <- sapply(report[sim_samp], getElement, 'beta')
fry_sdev <- exp(-megg)

# # set.seed(234)
# # If I have fry_surv_mu and fry_surv_sd from another source (as in below)
# fry_surv_sim  <- matrix(rnorm(nsim * proyears, fry_surv_mu, fry_surv_sd), nsim, proyears)
# fry_surv_sim_trans <- plogis(fry_surv_sim)
#
# df <- exp(-megg) %>%
#   apply(1, quantile, probs = c(0.025, 0.5, 0.975)) %>%
#   reshape2::melt() %>%
#   mutate(Year = Var2 ) %>%
#   reshape2::dcast(list("Year", "Var1"), value.var = "value")
# df$'50%'[df$'50%' > 1] <- 0.99
# fpe <- df$'50%'
#
# fry_surv_mu <- df %>%
#   summarise(m = mean(qlogis(fpe)), sd = sd(qlogis(fpe))) %>%
#   pull(m) %>%
#   round(2)
#
# fry_surv_sd <- df %>%
#   summarise(m = mean(qlogis(fpe)), sd = sd(qlogis(fpe))) %>%
#   pull(sd) %>%
#   round(2)


Habitat <- new(
  "Habitat",
  use_habitat = FALSE, # Habitat option not used
  prespawn_rel = "BH",
  prespawn_prod = 1,# 5% pre-spawn mortality already accounted for in fecundity
  prespawn_capacity = Inf,
  fry_rel = "Ricker",
  fry_prod = 1,# To confirm with Quang that fry_surv_sim_trans will include average fw surv
  fry_capacity = Inf,
  fry_sdev = fry_sdev
)

# ------------------------------------------------------------------------------
# Combine slots into SOM object
SOM <- new("SOM",
           Name = som_name,
           nsim = nsim,
           proyears = proyears,
           seed = 1,
           Bio = Bio,
           Habitat = Habitat,
           Hatchery = Hatchery,
           Harvest = Harvest,
           Historical = Historical)
if(wtdev == "base") {saveRDS(SOM, paste0("SOM/SOM_QC_", msurv,".rds"))}
if(wtdev == "low") {saveRDS(SOM, paste0("SOM/SOM_QC_wtlow.rds"))}
if(wtdev == "high") {saveRDS(SOM, paste0("SOM/SOM_QC_wthigh.rds"))}
