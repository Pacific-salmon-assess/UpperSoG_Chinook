#-------------------------------------------------------------------------------
# Plot projections for base case- Quinsam/Campbell
#-------------------------------------------------------------------------------

# INPUTS:
# Total hatchery releases:
# file: data/Quinsam/2025-07-23-Quinsam_Chinook_Releases_1970-2024.xlsx

# SOM object, for base case productivity
# (other productivities can be run by changing input SOM, and output location)
# file: SOM/SOM_QC_base.rds

# OUTPUTS:


#-------------------------------------------------------------------------------
#libraries
library(tidyverse)
library(readxl)
library(salmonMSE)
library(patchwork)

#-------------------------------------------------------------------------------
# Required function
get_statevar <- function(SMSE, var, s, agg.fun = sum) {

  x <- matrix(NA, SMSE@nsim, SMSE@proyears)

  if (var %in% slotNames(SMSE)) {

    .x <- slot(SMSE, var)
    if (length(dim(.x)) == 4) {
      x[] <- apply(.x[, s, , ], c(1, 3), agg.fun)
    } else if (length(dim(.x)) == 3) {
      x[] <- .x[, s, ]
    } else {
      stop("Dimension of slot ", var, " is not 3 or 4")
    }
    return(x)
  }
}

plot_base_timeseries <- function(SMSE = SMSE, variable = variable, x = x, ylab = ylab){
  # SMSE is SMSE object
  # variable is a matrix with column headrs: lwr1, lwr2, val, upr2, upr1, Year, and nrows=number of years in CM
  # x is the dataframe with the state variable to be plotted, with columns of of years, and rows MC trials
  # ylab is the y-axis label
  xplot <- apply(x, 2, quantile, c(0.025, 0.25, 0.5, 0.75, 0.975), na.rm = TRUE)
  ind <- colSums(xplot, na.rm = TRUE) > 0
  yearpro <- (last(variable$Year) + 1):(last(variable$Year) + SMSE@proyears)
  ylim <- c(0, 1.1) * range(xplot, na.rm = TRUE)
  proj <- data.frame (Year = yearpro[ind],
                      lwr1 = xplot[1,ind],
                      lwr2 = xplot[2,ind],
                      val = xplot[3,ind],
                      upr2 = xplot[4,ind],
                      upr1 = xplot[5,ind])

  df <- rbind(variable, proj)

  ggplot(df, aes(x = Year, y = val)) +
    # geom_ribbon(aes(ymin = lwr1, ymax = upr1),
    #             fill = "steelblue",
    #             alpha = 0.2) +
    geom_ribbon(aes(ymin = lwr2, ymax = upr2),
                fill = "steelblue",
                alpha = 0.3) +
    geom_line(colour = "steelblue", linewidth = 1) +
    theme_bw() +
    ylab(ylab) +
    geom_vline(xintercept = 2025, linetype= "dashed", colour = "steelblue")

}


#-------------------------------------------------------------------------------


for (pop in c("QC", "Salmon", "Adam")){ #"Woss",

  # Get CM results
  ERM_QC <- readRDS(paste0("CM/QuinsamCampbell_10.22.26.", prod, ".rds"))
  report_QC <- salmonMSE:::get_report(ERM_QC)

  ERM_Adam <- readRDS(paste0("CM/Adam_10.22.26.", prod, ".rds"))
  report_Adam <- salmonMSE:::get_report(ERM_Adam)

  ERM_Salmon <- readRDS(paste0("CM/Salmon_10.22.26.", prod, ".rds"))
  report_Salmon <- salmonMSE:::get_report(ERM_Salmon)

  ERM_Woss <- readRDS(paste0("CM/Woss_10.22.26.", prod, ".rds"))
  report_Woss <- salmonMSE:::get_report(ERM_Woss)

  samp <- get(paste0("ERM_", pop))
  d <- salmonMSE:::get_CMdata(samp@.MISC$CMfit)
  if(pop == "QC") year1 <- 1984
  if(pop == "Woss") year1 <- 2001
  if(pop == "Salmon") year1 <- 2002
  if(pop == "Adam") year1 <- 2002

  report <- get(paste0("report_", pop))

  year <- year1 + seq(1, d$Ldyr) - 1


  spawners <- sapply(report, getElement, "spawners") %>%
    apply(1, quantile, probs = c(0.025, 0.25, 0.5, 0.75, 0.975)) %>%
    t() %>%
    as.data.frame()
  spawners$Year <- year
  spawners <- spawners %>% rename(lwr1 = '2.5%',
                                  lwr2 = '25%',
                                  val = '50%',
                                  upr2 = '75%',
                                  upr1 = '97.5%')

  catch <- sapply(report, getElement, "catchPT") +
    sapply(report, getElement, "catchT")

  catch <- catch %>%
    apply(1, quantile, probs = c(0.025, 0.25, 0.5, 0.75, 0.975)) %>%
    t() %>%
    as.data.frame()

  catch$Year <- year
  catch <- catch %>% rename(lwr1 = '2.5%',
                            lwr2 = '25%',
                            val = '50%',
                            upr2 = '75%',
                            upr1 = '97.5%')

  # First, define brood function
  f_brood <- function(NO, HO, stray, m = 0, pmax_esc = 0.7) {

    NOB <- array(0, dim(NO))
    HOB_marked <- HOB_unmarked <- array(0, dim(HO))
    HOB_stray <- array(0, dim(stray))

    # This function will take the maximum amount of brood (pmax_esc = 0.7, 0.8, etc of escapement)
    # of age 4 and 5, not selective for brood origin
    # However, salmonMSE will return brood that exceeds release target
    # Assume there are no strays in the system
    ptake <- c(0, 0, 0, rep(pmax_esc, 2))

    NOB[] <- ptake * NO
    HOB_unmarked[] <- ptake * (1 - m) * HO
    HOB_marked[] <- ptake * m * HO

    list(NOB = NOB, HOB_marked = HOB_marked, HOB_unmarked = HOB_unmarked, HOB_stray = HOB_stray)
  }

  SOM_pop <- pop
  if(pop == "Woss") SOM_pop <- "Nimpkish"
  SOM <- readRDS(file.path("SOM", paste0("SOM_", SOM_pop, "_base.rds")))
  if(pop != "Adam") SOM@Hatchery@f_brood <- f_brood
  # i <- 147
  # SOM@Hatchery@n_yearling <- g$n_yearling[i]
  # SOM@Harvest@u_preterminal <- g$u_preterminal[i]
  SMSE <- salmonMSE(SOM)

  par(mfrow = c(2, 1))

  x <- get_statevar(SMSE, var = "NOS", s = 1, agg.fun = sum) +
    get_statevar(SMSE, var = "HOS", s = 1, agg.fun = sum)
  gSp_ts <- plot_base_timeseries(SMSE = SMSE,
                                 variable = spawners,
                                 x = x,
                                ylab = "Spanwers")
  gSp_ts <- gSp_ts +
    annotate( "text",  x = -Inf, y = Inf,
              label = "a",
              hjust = -1, vjust = 1.8, size = 6, fontface = "bold")




  x <- get_statevar(SMSE, var = "KT_HOS", s = 1, agg.fun = sum) +
    get_statevar(SMSE, var = "KT_NOS", s = 1, agg.fun = sum) +
    get_statevar(SMSE, var = "KPT_HOS", s = 1, agg.fun = sum) +
    get_statevar(SMSE, var = "KPT_NOS", s = 1, agg.fun = sum)

  gC_ts <- plot_base_timeseries(SMSE = SMSE,
                                variable = catch,
                                x = x,
                                ylab = "Catch")

  gC_ts <- gC_ts +
    annotate( "text",  x = -Inf, y = Inf,
              label = "b",
              hjust = -1, vjust = 1.8, size = 6, fontface = "bold")




  g_ts <- gSp_ts/
    gC_ts

  ggsave(paste0("figures/CM/base_timeseries_", pop, "_", prod, ".png"), g_ts, height = 8, width = 7)


}
