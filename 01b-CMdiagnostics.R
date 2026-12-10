


library(readr)
library(knitr)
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
report_Nimpkish <- salmonMSE:::get_report(ERM_Woss)


#-------------------------------------------------------------------------------
# Function for table of pars
getParsTable <- function(df, caption){
  ft <- flextable(df) |>
    fontsize(size = 10, part = "all") |>
    font(fontname = "Arial", part = "all") |>
    set_caption(
      align_with_table = FALSE,
      word_stylename = "Normal") |>
    # autofit() #|>
    width(j = 1:ncol(df), width = c(2,rep(1, 8)))

  ft <- set_table_properties(
    ft,
    opts_word = list(keep_with_next = TRUE,
                     split = FALSE)
  )

   ft <- set_caption(
    ft,
    caption = flextable::as_paragraph(
      as_chunk(caption,
               props = fp_text(italic = FALSE)
      )
    ),
    align_with_table = FALSE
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


  df_pars <- rstan::summary(ERM)$summary %>%
    round(3) %>%
    as.data.frame()

  df_summary <- df_pars[c("log_cr", "log_smax", "moadd", "logit_vulPT[1]", "logit_vulPT[2]", "logit_vulPT[3]", "log_FbasePT", "sd_matt[1]", "sd_matt[2]", "sd_matt[3]", "wt_sd", "wto_sd", "fanomalyPT_sd"),
                        c("mean", "sd", "2.5%", "50%", "97.5%", "n_eff", "Rhat")]
  # row.names(df_summary) <- c("*log(α)*", "*log(S^max^)*", "*M^add^*", "*logit(μ^vPT^~a=1~)*", "*logit(μ^vPT^~a=2~)*", "*logit(μ^vPT^~a=3~)*", "*log(a^PT^)*", "*σ^m^~a=1~*", "*σ^m^~a=2~*", "*σ^m^~a=3~*", "*σ~δ~*", "*σ~M~*", "*σ~FPT~*")
  df_summary$symbol <- rep("",length(df_summary[,1]))
  ft <- flextable(df_summary)#, caption = "Table B2. Parameter estimates from the conditioning model: mean, standard deviation, 2.5th percentile, 50th percentile, 97.5th percentile, effective sample size and Rhat values")
  getParsTable(df_summary, "Table B2. Parameter estimates from the conditioning model: mean, standard deviation, 2.5th percentile, 50th percentile, 97.5th percentile, effective sample size and Rhat values")
  assign(paste0("pars", pop), ft)

}



# kable(df_pars[, c("mean", "sd", "2.5%", "50%", "97.5%", "n_eff", "Rhat")])





df_legend <- data.frame(Names= c("log_cr", "log_smax", "moadd", "logit_vulPT[1]", "logit_vulPT[2]", "logit_vulPT[3]", "log_FbasePT", "sd_matt[1]", "sd_matt[2]", "sd_matt[3]", "wt_sd", "wto_sd", "fanomalyPT_sd"))

row.names(df_legend) <- c("*log(κ)*", "*log(S^max^)*", "*M^add^*", "*logit(μ^vPT^~a=1~)*", "*logit(μ^vPT^~a=2~)*", "*logit(μ^vPT^~a=3~)*", "*log(a^PT^)*", "*σ^m^~a=1~*", "*σ^m^~a=2~*", "*σ^m^~a=3~*","*σ~δ~*", "*σ~M~*", "*σ~FPT~*")

kable(df_legend, caption = "Table B3. Legend for names of parameter values used in code, for reference for output figures")
