#-------------------------------------------------------------------------------
# Code to produce equilibrium trade-off plots
#-------------------------------------------------------------------------------

# Code adapted from https://github.com/SCA-stock-assess/WCVI-CN-ResDoc/blob/main/2.%20R%20code/Equilibrium%20trade-off%20analysis/equilibrium_trade-off.R
# Brown et al. (2026)
# https://publications.gc.ca/collections/collection_2026/mpo-dfo/fs70-5/Fs70-5-2026-020-eng.pdf

# INPUTS:

# Conditioning models outputs from population-specific "01" files.
# See "Input Conditioning Model results" section below.
#
# Population productivity (logalpha): base, low, high, or ensemble


# OUTPUTS:
# figures/R-PLOT_equilibrium_harvest_curves.base.png,
# figures/R-PLOT_equilibrium_harvest_curves.low.png,
# figures/R-PLOT_equilibrium_harvest_curves.high.png,
# figures/R-PLOT_equilibrium_harvest_curves.ensemble.png,
# tables/R-OUT_SMU_ref-pt_values_eq-trade-off.base.csv,
# tables/R-OUT_SMU_ref-pt_values_eq-trade-off.low.csv,
# tables/R-OUT_SMU_ref-pt_values_eq-trade-off.high.csv,
# tables/R-OUT_SMU_ref-pt_values_eq-trade-off.ensemble.csv,
# tables/R-OUT_SMU_par_values_eq-trade-off.base.csv,

# Packages & libraries----------------------------------------------------------
pkgs <- c("tidyverse", "here", "readxl", "janitor", "gsl")
#install.packages(pkgs)

library(here)
library(tidyverse)
library(readxl)
library(janitor)
library(gsl) # For Lambert's W function used to calculate Umsy
library(salmonMSE)

# Disable scientific notation in outputs
options(scipen = 999)


prod <- "base"#"base","low", "high # "ensemble


#-------------------------------------------------------------------------------
# Get data

# Input Conditioning Model results
if (prod != "ensemble"){
  ERM_Adam <- readRDS(paste0("CM/Adam_10.22.26.", prod, ".rds"))
  report_Adam <- salmonMSE:::get_report(ERM_Adam)

  ERM_Salmon <- readRDS(paste0("CM/Salmon_10.22.26.", prod, ".rds"))
  report_Salmon <- salmonMSE:::get_report(ERM_Salmon)

  ERM_Woss <- readRDS(paste0("CM/Woss_10.22.26.", prod, ".rds"))
  report_Woss <- salmonMSE:::get_report(ERM_Woss)
  }

  if(prod == "ensemble"){
    set.seed(10)
    # Get number of MC trials (len)
    ERM_len <- readRDS(paste0("CM/Woss_10.22.26.base.rds"))
    report_len <- salmonMSE:::get_report(ERM_len)
    len <- length(report_len)


    # Pull reports for individual runs, for low, base, and high prod scenarios
    ERM_Woss_low <- readRDS(paste0("CM/Woss_10.22.26.low.rds"))
    ERM_Woss_base <- readRDS(paste0("CM/Woss_10.22.26.base.rds"))
    ERM_Woss_high <- readRDS(paste0("CM/Woss_10.22.26.high.rds"))
    # Combine reports, 25% low, 50% base, and 25% high productivity
    report_Woss <- c(sample( get_report( ERM_Woss_low), len * 0.25),
                     sample( get_report( ERM_Woss_base), len * 0.5),
                     sample( get_report( ERM_Woss_high), len * 0.25)
    )
    ERM_Woss <- ERM_Woss_base

    # Pull reports for individual runs, for low, base, and high prod scenarios
    ERM_Salmon_low <- readRDS(paste0("CM/Salmon_10.22.26.low.rds"))
    ERM_Salmon_base <- readRDS(paste0("CM/Salmon_10.22.26.base.rds"))
    ERM_Salmon_high <- readRDS(paste0("CM/Salmon_10.22.26.high.rds"))
    # Combine reports, 25% low, 50% base, and 25% high productivity
    report_Salmon <- c(sample( get_report( ERM_Salmon_low), len * 0.25),
                       sample( get_report( ERM_Salmon_base), len * 0.5),
                       sample( get_report( ERM_Salmon_high), len * 0.25)
    )
    ERM_Salmon <- ERM_Salmon_base

    # Pull reports for individual runs, for low, base, and high prod scenarios
    ERM_Adam_low <- readRDS(paste0("CM/Adam_10.22.26.low.rds"))
    ERM_Adam_base <- readRDS(paste0("CM/Adam_10.22.26.base.rds"))
    ERM_Adam_high <- readRDS(paste0("CM/Adam_10.22.26.high.rds"))
    # Combine reports, 25% low, 50% base, and 25% high productivity
    report_Adam <- c(sample( get_report( ERM_Adam_low), len * 0.25),
                     sample( get_report( ERM_Adam_base), len * 0.5),
                     sample( get_report( ERM_Adam_high), len * 0.25)
    )
    ERM_Adam <- ERM_Adam_base

}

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

# When I used QC as the basis, results were negigiliby differnt than using Woss as the basis
# # Q/C
# ERM_QC <- readRDS(paste0("CM/QuinsamCampbell_10.22.26.", prod, ".rds"))
# report_QC <- salmonMSE:::get_report(ERM_QC)
# year1 <- 1984
# d <- salmonMSE:::get_CMdata(ERM_QC@.MISC$CMfit)
# year <- year1 + seq(1, d$Ldyr) - 1
# year_borrow <- seq(max(year) - 9, max(year) - 5)
#
# df <- salmonMSE:::.CM_ER(report_QC, type = "T", r =1 , brood = FALSE,
#                          index_AEQ = match(year_borrow, year))
# ER_QC <- apply(df, 1, median, na.rm=T)[19:41] %>% median(na.rm = T)
#
# ER_Salmon_diff <- ER_QC - ER_Salmon
# ER_Woss_diff <- ER_QC - ER_Woss

  # Define functions for calculating Umsy, Srep, and Heq, and extracting alpha
  # and beta values from conditioning model output ----------------------------


  # Umsy using Scheuerell (2016) explicit solution, where alpha=loga
  Umsy <- function(alpha) {

    Umsy = 1 - gsl::lambert_W0(exp(1-alpha))
    return(Umsy)

  }


  # Seq - equilibrium population escapement at fixed harvest rate
  Seq <- function(alpha, beta, U) {

    Seq = (alpha - (-log(1-U)))/beta

    Seq[Seq < 0]  <- 0

    return(Seq)
  }


  # Heq - equilibrium harvest
  Heq <- function(alpha, beta, U) {

    Seq = (alpha - (-log(1-U)))/beta

    Heq = (Seq * exp(alpha-(beta*Seq))) - Seq

    Heq[Heq < 0]  <- 0

    return(Heq)
  }

  # Sgen using Scheuerell (2016) explicit solution for SMSY, where alpha = loga
  # Taken from salmonMSE R package
  Sgen <- function(alpha, beta){

    sMSY <- ( 1 - gsl::lambert_W0 (exp ( 1 - alpha) ) ) / beta

    a <- exp(alpha)

    return( -1 / beta * gsl::lambert_W0( -beta * sMSY / a ) )
  }

  # Ugen,  where alpha = loga
  Ugen <- function(alpha, beta){
    sgen <- Sgen(alpha, beta)
    fgen <-  alpha - beta * sgen # slope of diagnoal line intersecting curve at sgen
    ugen <- 1 - exp(-fgen)
  }


  # Extract full life cycle alpha and beta values from conditioning model output
  get_alpha_s <- function(report, samp){
    d <- salmonMSE:::get_CMdata(samp@.MISC$CMfit)
    alpha_s <- salmonMSE:::.CM_prod(report, d, mean_bio = TRUE) # Ricker alpha, per spawner
    return(as.vector(alpha_s))
  }

  get_beta_s <- function(report, samp){
    d <- salmonMSE:::get_CMdata(samp@.MISC$CMfit)
    alpha <- sapply(report, getElement, "alpha")# for egg-smolt rel
    beta <- sapply(report, getElement, "beta")# for egg-smolt rel
    alpha_s <- salmonMSE:::.CM_prod(report, d, mean_bio = TRUE) # Ricker alpha, per spawner
    epro <- t(alpha_s)/alpha # s, y

    spro <- sapply(1:length(report), function(x) { # vector
      mo <- apply(report[[x]]$mo[, , drop = FALSE], 2, mean)
      matt <- apply(report[[x]]$matt[, , d$r_matt, drop = FALSE], 2, mean)

      lo <- salmonMSE:::calc_survival(mo, matt) # smolt survival at replacement
      spro <- sum(lo * d$ssum * matt)
      return(spro)
    })

    beta_s <- beta * epro/spro # Ricker beta, per spawner
    Srep <- log(t(alpha_s))/beta_s
    return(as.vector(beta_s))
  }

  # report <- report_Woss
  # samp <- ERM_Woss
  # salmonMSE:::get_CMdata(samp@.MISC$CMfit)
  #
  # summary(as.vector(salmonMSE:::.CM_SMSY(report,d, mean_bio=TRUE, type="spawner")))
  # summary(as.vector(calc_Smsy_Ricker(log(salmonMSE:::.CM_prod(report, d, mean_bio = TRUE)), get_beta_s(report,samp))))

  # Calculate equilibrium harvest curves -------------------------------------


  # Define range of harvest rates
  U <- tibble(U = seq(0, 0.99, by = 0.01))

  # Parameter distributions for each population ----------------------------------

  # To return to original case, set ER_Salmon_diff to zero below
  pop_params <- tribble(
    ~pop, ~a_dat, ~beta_dat, ~uadj_dat,
    "Adam", get_alpha_s(report_Adam, ERM_Adam),  get_beta_s(report_Adam, ERM_Adam), ER_Salmon_diff,
    "Salmon", get_alpha_s(report_Salmon, ERM_Salmon),  get_beta_s(report_Salmon, ERM_Salmon), ER_Salmon_diff,
    "Nimpkish", get_alpha_s(report_Woss, ERM_Woss),  get_beta_s(report_Woss, ERM_Woss),0)



  pop_params <-
    pop_params |>
    rowwise() |>
    mutate(
      data = list(
        tibble(
          log_a = log(a_dat),
          beta = beta_dat,
          uadj = uadj_dat
        ) |>
          crossing(U) |>
          mutate(
            Seq = Seq(alpha = log_a, beta = beta, U = U - uadj),
            Heq = Heq(alpha = log_a, beta = beta, U = U - uadj),
            Sgen = Sgen(alpha = log_a, beta =beta)
          )
      )
    )


  # Calculate CU-level Umsy
  umsy_vals <- pop_params |>
    unnest(data) |>
    distinct(pop, log_a, beta, uadj) |>
    mutate(umsy = Umsy(log_a) + uadj) |>
    mutate(ugen = Ugen(log_a, beta) + uadj) |>
    summarise(
      .by = pop,
      umsy_mid = median(umsy),
      umsy_lwr = quantile(umsy, 0.25),
      umsy_upr = quantile(umsy, 0.75),
      ugen_mid = median(ugen),
      ugen_lwr = quantile(ugen, 0.25),
      ugen_upr = quantile(ugen, 0.75)
    )

  # Calculate CU-level pars percentiles
  par_vals <- pop_params |>
    unnest(data) |>
    distinct(pop, log_a, beta) |>
    summarise(
      .by = pop,
      log_a_mid = median(log_a),
      log_a_lwr = quantile(log_a, 0.025),
      log_a_upr = quantile(log_a, 0.975),
      beta_mid = median(beta),
      beta_lwr = quantile(beta, 0.025),
      beta_upr = quantile(beta, 0.975)
    )


  # Unpack and summarize data
  eq_sum_data <- pop_params |>
    unnest(data) |>
    filter(!if_any(Seq:Heq, ~(is.na(.x) | is.infinite(.x)))) |>
    mutate(
      .by = pop,
      id = row_number(),
      #across(Seq:Heq, ~if_else(.x < 0, 0, .x))
    ) |>
    summarize(
      .by = c(id, U),
      across(Seq:Heq, sum)
    ) |>
    summarize(
      .by = U,
      Seq = median(Seq),
      Heq_mid = median(Heq),
      Heq_lwr = quantile(Heq, 0.25),
      Heq_upr = quantile(Heq, 0.75),
      Heq_lwr2sd = quantile(Heq, 0.025),
      Heq_upr2sd = quantile(Heq, 0.975)
    ) |>
    mutate(
      umsy_mid = list(umsy_vals$umsy_mid),
      umsy_lwr = list(umsy_vals$umsy_lwr),
      umsy_upr = list(umsy_vals$umsy_upr),
      across(
        contains("umsy"),
        ~map2(
          .x = U,
          .y = .,
          ~ifelse(.x > .y, 1, 0)
        ) |>
          map(sum) |>
          unlist(),
        .names = "num_pop_exceed_{.col}"
      )
    ) |>
    mutate(
      ugen_mid = list(umsy_vals$ugen_mid),
      ugen_lwr = list(umsy_vals$ugen_lwr),
      ugen_upr = list(umsy_vals$ugen_upr),
      across(
        contains("ugen"),
        ~map2(
          .x = U,
          .y = .,
          ~ifelse(.x > .y, 1, 0)
        ) |>
          map(sum) |>
          unlist(),
        .names = "num_pop_exceed_{.col}"
      )
    )




  # Calculate secondary y-axis transformation
  ratio <- max(eq_sum_data$Heq_upr)*1.05/max(eq_sum_data$num_pop_exceed_umsy_upr)
  ratio2 <- max(eq_sum_data$Heq_upr)*1.05/max(eq_sum_data$num_pop_exceed_ugen_upr)


  # Calculate Smsy median, upper, and lower values
  mid_Heq_Smsy = max(eq_sum_data$Heq_mid)
  lwr_Heq_Smsy = max(eq_sum_data$Heq_lwr)
  upr_Heq_Smsy = max(eq_sum_data$Heq_upr)


  # label Smsy
  smsy_lab <- tibble(
    Smsy_mid = eq_sum_data$Seq[eq_sum_data$Heq_mid == mid_Heq_Smsy],
    # Heq and Smsy lower and upper bounds are reversed
    Smsy_upr = eq_sum_data$Seq[eq_sum_data$Heq_lwr == lwr_Heq_Smsy],
    Smsy_lwr = eq_sum_data$Seq[eq_sum_data$Heq_upr == upr_Heq_Smsy],
    # Smsy_upr2sd = eq_sum_data$Seq[eq_sum_data$Heq_lwr2sd == lwr_Heq_Smsy],
    # Smsy_lwr2sd = eq_sum_data$Seq[eq_sum_data$Heq_upr2sd == upr_Heq_Smsy],
    Heq_mid = mid_Heq_Smsy
  ) |>
    mutate(label = Smsy_mid)


  # U labels at 5% increments
  U_lab <- eq_sum_data |>
    mutate(U= as.character(U)) |>
    select(U, Seq) |>
    right_join(tibble(U = as.character(seq(0, 0.95, by = 0.05)))) |>
    distinct(Seq, .keep_all = TRUE) |>
    mutate(U = as.numeric(U))

  # Secondary U labels at 5% increments, where 0% is at ER_Salmon_diff
  U_lab2 <- eq_sum_data |>
    mutate(U= as.character(U)) |>
    select(U, Seq) |>
    right_join(tibble(U = as.character(seq(ER_Salmon_diff, 0.95, by = 0.05)))) |>
    distinct(Seq, .keep_all = TRUE) |>
    mutate(U = as.numeric(U) - ER_Salmon_diff) |>
    filter(U <= 0.45) # Cut-off the 0.5 marker

  # Alternative U labels with offset in parentheses created manually
  U_lab3 <- U_lab
  U_lab3$U[1] <- "0% (0%)"
  U_lab3$U[2] <- "5% (0%)"
  U_lab3$U[3] <- "10% (2%)"
  U_lab3$U[4] <- "15% (7%)"
  U_lab3$U[5] <- "20% (12%)"
  U_lab3$U[6] <- "25% (17%)"
  U_lab3$U[7] <- "30% (22%)"
  U_lab3$U[8] <- "35% (27%)"
  U_lab3$U[9] <- "40% (32%)"
  U_lab3$U[10] <- "45% (37%)"
  U_lab3$U[11] <- "50% (42%)"
  if(length(U_lab3$U) > 11) U_lab3$U[12] <- "55% (47%)"
  if(length(U_lab3$U) > 12)U_lab3$U[13] <- ""


  # Plot summarized data
  (eq_plot <- ggplot(eq_sum_data, aes(x = Seq, y = Heq_mid)) +
      # Add vertical lines showing harvest rate steps
      geom_vline(
        xintercept = U_lab$Seq,
        colour = "grey90"
      ) +
      # Label harvest rate steps
      annotate(
        "text",
        x = U_lab$Seq,
        y = upr_Heq_Smsy,

        label = U_lab3$U,#scales::percent(U_lab$U),

        # Make text vertical and offset to the right of the lines
        angle = 270,
        vjust = -0.5,
        hjust = 0,
        colour = "grey75"
      ) +
      # Add stepped line showing # CUs where agg ER exceeds Umsy
      geom_step(
        aes(y = num_pop_exceed_umsy_mid*ratio),
        colour = "red",
        linewidth = 1.25
      ) +
      # # Add stepped line showing # CUs where agg ER exceeds Ugen
      # geom_step(
      #   aes(y = num_pop_exceed_ugen_mid*ratio),
      #   colour = "darkgreen",
      #   linewidth = 1.25
      # )+
      # Add stepped CI corresponding to the stepped line for UMSY
      geom_rect(
        aes(
          xmin = Seq,
          xmax = lead(Seq),
          ymin = num_pop_exceed_umsy_lwr*ratio,
          ymax = num_pop_exceed_umsy_upr*ratio
        ),
        fill = "red",
        alpha = 0.2
      ) +
      # # Add stepped CI corresponding to the stepped line, for Ugen
      # geom_rect(
      #   aes(
      #     xmin = Seq,
      #     xmax = lead(Seq),
      #     ymin = num_pop_exceed_ugen_lwr*ratio,
      #     ymax = num_pop_exceed_ugen_upr*ratio
      #   ),
      #   fill = "darkgreen",
      #   alpha = 0.2
      # ) +
      geom_line(
        colour = "blue",
        linewidth = 1
      ) +
      geom_ribbon(
        aes(ymin = Heq_lwr, ymax = Heq_upr),
        fill = "blue",
        alpha = 0.2
      ) +
      # Pointrange showing the estimated Smsy
      geom_pointrange(
        data = smsy_lab,
        aes(x = Smsy_mid, xmin = Smsy_lwr, xmax = Smsy_upr),
        size = 1,
        linewidth = 1
      ) +
      # Add text annotation that states midpoint and IQR of Smsy
      annotate(
        "text",
        x = smsy_lab$label,
        y = smsy_lab$Heq_mid,
        label = paste0(
          "S[MSY] ==~",
          round(smsy_lab$label, 0),
          "~(IQR:~",
          round(smsy_lab$Smsy_lwr),
          "-",
          round(smsy_lab$Smsy_upr),
          ")"
        ),
        hjust = 0.1,
        vjust = -0.4,#-1
        parse = TRUE
      ) +
      # scale_x_continuous(
      #   labels = scales::comma,
      #   expand = expansion(mult = c(0, 0)),
      #   sec.axis = sec_axis(
      #     transform = ~.,
      #     name = "",
      #     breaks = U_lab2$Seq,
      #     labels = scales::percent(U_lab2$U)
      #   )
      # ) +
      scale_y_continuous(
        labels = scales::comma,
        expand = expansion(mult = c(0, 0)),
        sec.axis = sec_axis(
          transform = ~./ratio,
          name = "Number of pops where agg. ER > Umsy"#\n(red) or > Ugen (green)"
        )
      ) +
      coord_cartesian(
        # xlim = c(0, max(eq_sum_data$Seq)),
        ylim = c(0, max(eq_sum_data$Heq_upr*1.05))
      ) +
      labs(
        y = "Aggregate equilibrium harvest",
        x = "Aggregate equilibrium spawners"
      ) +
      theme_classic() +
      # Match axis title colour to corresponding line colour
      theme(
        axis.title.y.left = element_text(colour = "blue"),
        axis.title.y.right = element_text(colour = "red"),#"black")
      ) +
      theme(
        axis.text.x.top = element_text(
          angle = 270,
          hjust = 0,
          vjust = 0,
          size = 10
        )
      ) +
      theme(
        axis.text.x.top  = element_text(colour = "grey"),
        axis.title.x.top = element_text(colour = "grey"),
        axis.line.x.top  = element_line(colour = "white"),
        axis.ticks.x.top = element_line(colour = "grey")
      ) +

      #Hard coded order of populations
      annotate(geom="text", x=5000, y=0.92*ratio,
               label="Nimpkish",
               colour="red", size=3) +
      annotate(geom="text", x=5000, y=1.95*ratio,
               label="Adam", colour="red",
               size=3) +
      annotate(geom="text", x=3000, y=2.92*ratio,
               label="Salmon", colour="red",
               size=3) +
      # # Add label for secondary x axis
      # labs(
      #   subtitle = "Adjusted ER for\nSalmon and\nAdam Rivers"
      # ) +
      theme(
        plot.subtitle = element_text(
          hjust = 1.02,
          vjust = -18,
          size = 8,
          colour = "grey50")
      ) +
      # # Add text annotation that states midpoint and IQR of Smsy
      # annotate(
      #   "text",
      #   x = smsy_lab$label*2.1,
      #   y = 3350,#smsy_lab$Heq_mid*1.55,
      #   label = "Base ER (Nimpkish)",
      #   colour = "grey50",
      #   size = 3
      # )
    # coord_cartesian(
    #   xlim = c(0, max(eq_sum_data$Seq)),
    #   ylim = c(0, max(eq_sum_data$Heq_upr*1.05))
    # )
    scale_x_continuous(
      limits = c(0, max(eq_sum_data$Seq)),
      expand = expansion(mult = c(0, 0))
    )
  )


  # Save plot
  ggsave(
    eq_plot,
    filename = here(
      "figures",
      paste0("R-PLOT_equilibrium_harvest_curves.", prod, ".png")
      # paste0("R-PLOT_equilibrium_harvest_curves_Ugen.png")
    ),
    height = 4,
    width = 6, units = "in"
  )




  # Compile and save table of key output values -----------------------------


  # Smsy values are already saved in a dataframe for the trade-off plot
  eq_outputs <- smsy_lab |>
    select(-label) |>
    pivot_longer(everything()) |>
    # Manually add Umsy values and Heq lwr/upr
    add_row(
      name = c(
        "Heq_lwr",
        "Heq_upr",
        "Umsy_mid",
        "Umsy_lwr",
        "Umsy_upr"
      ),
      value = c(
        lwr_Heq_Smsy,
        upr_Heq_Smsy,
        eq_sum_data$U[eq_sum_data$Heq_mid == mid_Heq_Smsy],
        eq_sum_data$U[eq_sum_data$Heq_lwr == lwr_Heq_Smsy],
        eq_sum_data$U[eq_sum_data$Heq_upr == upr_Heq_Smsy]
      )
    ) |>
    separate(
      name,
      c("variable", "increment"),
      sep = "_"
    ) |>
    pivot_wider(
      names_from = increment,
      values_from = value
    )


  # Save the output table of key values
  write.csv(
    eq_outputs,
    here(
      "tables",
      paste0("R-OUT_SMU_ref-pt_values_eq-trade-off.", prod, ".csv")
    ),
    row.names = FALSE
  )



  # Save the output table of key values
  write.csv(
    par_vals,
    here(
      "tables",
      paste0("R-OUT_SMU_par_values_eq-trade-off.", prod, ".csv")
    ),
    row.names = FALSE
  )


  # Not used:
  # inv_lambert_W0 <- function(y) {
  #   y * exp(y)
  # }

  # loga_salmon_init <- get_alpha_s(report_Salmon, ERM_Salmon)
  # loga_adam_init <- get_alpha_s(report_Adam, ERM_Adam)
  # umsy_salmon_init <- Umsy(loga_salmon_init)
  # umsy_adam_init <- Umsy(loga_adam_init)
  # dum_salmon <- (1- umsy_salmon_init  - ER_Salmon_diff) > 0
  # dum_adam <- (1- umsy_adam_init  - ER_Salmon_diff) > 0

  # length(which(dum==FALSE))/length(dum) - 3.7%
  # Calculate adjusted loga if UMSY is inflated by the difference in terminal ERs.
  # This equation is UMSY Schueuerell equation, solving for alpha that is associated with U = UMSY + difference in terminal ERs with Woss River
  # This is the producivity that would be reuqired if Salmon and Adam were exploited in the same terminal ERs.
  # THe alternative is plot them without accounting for difference in terminal ERs, but then the top y-axis cannot be achieved for all 3 populations simulatneously
  # THis way the y-axis is the exploitatoin experienced by Woss (and QC) that is measured by CWTs, given Salmon and Adam experience 7% less
  # Then red lines for Adam and Salmon are on a different axis (need 3 axis labels)
  # But the aggregate catch and aggregate MSY are relative to er on Woss/QC

  # loga_salmon_adj <- 1 - log(inv_lambert_W0((1 - (umsy_salmon_init  + ER_Salmon_diff)[dum_salmon])))
  # loga_adam_adj <- 1 - log(inv_lambert_W0((1 - (umsy_adam_init  + ER_Salmon_diff)[dum_adam])))

  # No, I think alpha should be the same, but just with catches that are maximiszed that assume u-0.07, so zero until 7%, and higher after that assuming 7% = 0%
  # Then red line should be at umsy for trheir respeciive yaxis.,  Where A+S can be plotted on Nipmkish frame with Umsy + 7%
  # Start the plots at 7% for Nimkpkish, so shows lowest ER where S+A have zero ER, and non zero harvest for N.
  # Plot assumes that A+S always have lower ER than Nimpkish, and that differential vulnerabilty is constant in nearshore waters
