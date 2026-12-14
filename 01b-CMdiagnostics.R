
#-------------------------------------------------------------------------------
# Code to get Conditioning Model diagnostics and outputs
#-------------------------------------------------------------------------------
# INPUTS:

# Conditioning model results for each population in CM folder (*.rds)

# OUTPUT:
# csv table of Conditioning model parameter estimates
# file:
# tables/cm-OUT-adam.cvs
# tables/cm-OUT-salmon.cvs
# tables/cm-OUT-nimpkish.cvs
# tables/cm-OUT-qc.cvs
# plots of diagnotics in folder: figures/CM/


#-------------------------------------------------------------------------------
# Libraries

library(ggplot2)
library(salmonMSE)
library(tidyverse)
library(here)
library(flextable)
theme_set(theme_bw())

prod <- "base"

ERM_QC <- readRDS(paste0("CM/QuinsamCampbell_10.22.26.", prod, ".rds"))
report_QC <- salmonMSE:::get_report(ERM_QC)

ERM_Adam <- readRDS(paste0("CM/Adam_10.22.26.", prod, ".rds"))
report_Adam <- salmonMSE:::get_report(ERM_Adam)

ERM_Salmon <- readRDS(paste0("CM/Salmon_10.22.26.", prod, ".rds"))
report_Salmon <- salmonMSE:::get_report(ERM_Salmon)

ERM_Nimpkish <- readRDS(paste0("CM/Woss_10.22.26.", prod, ".rds"))
report_Nimpkish <- salmonMSE:::get_report(ERM_Nimpkish)


#-------------------------------------------------------------------------------
# Function for table of pars
getParsTable <- function(df, caption){
  ft <- flextable(df) |>
    fontsize(size = 10, part = "all") |>
    font(fontname = "Arial", part = "all") |>
    set_caption(
      align_with_table = FALSE,
      word_stylename = "Normal") |>
    padding(padding.left = 0, padding.right = 0, part = "all") |>
    autofit()

  ft <- set_table_properties(
    ft,
    opts_word = list(keep_with_next = TRUE,
                     split = FALSE)
  )

   ft <- set_caption(
    ft,
    caption = flextable::as_paragraph(
      as_chunk(caption,
               props = fp_text_default(italic = FALSE)
      )
    )
  )

}


for (pop in c("QC", "Adam", "Salmon", "Nimpkish")){
  samp <- get(paste0("ERM_", pop))
  d <- salmonMSE:::get_CMdata(samp@.MISC$CMfit)
  if(pop == "QC") year1 <- 1984
  if(pop == "Nimpkish") year1 <- 2001
  if(pop == "Salmon") year1 <- 2002
  if(pop == "Adam") year1 <- 2002

  report <- get(paste0("report_", pop))

  year <- year1 + seq(1, d$Ldyr) - 1
  year_borrow <- seq(max(year) - 9, max(year) - 5)


  df_pars <- rstan::summary(samp)$summary %>%
    round(3) %>%
    as.data.frame()

  df_summary <- df_pars[c("log_cr", "log_smax", "moadd", "logit_vulPT[1]", "logit_vulPT[2]", "logit_vulPT[3]", "log_FbasePT", "sd_matt[1]", "sd_matt[2]", "sd_matt[3]", "wt_sd", "wto_sd", "fanomalyPT_sd"),
                        c("mean", "sd", "2.5%", "50%", "97.5%", "n_eff", "Rhat")]
  # row.names(df_summary) <- c("*log(α)*", "*log(S^max^)*", "*M^add^*", "*logit(μ^vPT^~a=1~)*", "*logit(μ^vPT^~a=2~)*", "*logit(μ^vPT^~a=3~)*", "*log(a^PT^)*", "*σ^m^~a=1~*", "*σ^m^~a=2~*", "*σ^m^~a=3~*", "*σ~δ~*", "*σ~M~*", "*σ~FPT~*")
  col <- colnames(df_summary)
  df_summary$Parameter <- rownames(df_summary)
  df_summary$Symbol <- rep("",length(df_summary[,1]))
  df_summary <- df_summary %>% select(Parameter, Symbol, col)
  ft <- getParsTable(df_summary, caption = "Parameter estimates from the conditioning model: mean, standard deviation, 2.5th percentile, 50th percentile, 97.5th percentile, effective sample size and Rhat values")
  saveRDS(ft, here::here("tables", paste0("cm_OUT_", pop, ".rds") ))

  png(here("figures",
           "CM",
           paste0("diagnosticCor",pop, "1.png")
           ),
      width = 6,
      height = 6,
      units = "in",
      res = 600)
  par(mfrow = c(1, 1))
  par(mar = c(3, 3, 2, 1))


  pars_cor <- c("cr", "log_smax", "moadd", "log_FbasePT", "log_FbaseT")#, "lp")
  #save as base R plot in figures CM "parsvar_qc1.png"
  salmonMSE:::CM_pairs(samp, pars_cor)
  # mtext("(a)", side = 3, adj = 0, line = 0.5,
  #       font = 1, cex = 1.2)

  dev.off()



  png(here("figures",
           "CM",
           paste0("diagnosticCor",pop, "2.png")
  ),
  width = 6,
  height = 6,
  units = "in",
  res = 600)
  par(mfrow = c(1, 1))
  par(mar = c(3, 3, 2, 1))

  pars_vul <- c("^logit_vul")
  CM_pairs(samp, pars_vul)
  # mtext("(b)", side = 3, adj = 0, line = 0.5,
  #       font = 1, cex = 1.2)
  dev.off()


  png(here("figures",
           "CM",
           paste0("diagnosticCor",pop, "3.png")
  ),
  width = 6,
  height = 6,
  units = "in",
  res = 600)
  par(mfrow = c(1, 1))
  par(mar = c(3, 3, 2, 1))

  pars_var <- c("lnE_sd", "wt_sd", "wto_sd", "fanomalyPT_sd", "fanomalyT_sd", "sd_matt")
  CM_pairs(samp, pars_var)
  # mtext("(c)", side = 3, adj = 0, line = 0.5,
  #       font = 1, cex = 1.2)
  dev.off()



  g <- CM_wt(samp, year1) +
    theme(panel.grid = element_blank())
  ggsave(here("figures", "CM", paste0("wt", pop, ".png")),
              g,
              height = 5, width = 6)

  g <- CM_wto(samp, year1) +
    theme(panel.grid = element_blank())
  ggsave(here("figures", "CM", paste0("wto", pop, ".png")),
              g,
              height = 5, width = 6)


}



