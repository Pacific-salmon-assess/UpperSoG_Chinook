#-------------------------------------------------------------------------------
# Code to plot projection outputs: contour (ice-cream) plots and trade-off plots
# For Salmon River
#-------------------------------------------------------------------------------
# Libraries
library(salmonMSE)
library(tidyverse)
library(reshape2)
library(here)
library(patchwork)
library(ggplot2)

pop <- "Salmon"

# Get CM output for current PT and T ERs
samp <-  readRDS("CM/Salmon_10.22.26.base.rds")
# year1 <- 2002 # For Salmon
scenario <- "base"
if (scenario !="base") {file_suffix <- paste0("_", scenario)} else {file_suffix <- ""}

# folder_path <- "figures/SMSE/Salmon/NoHatch/NonTV/SimpleFecVul/TF/SingleAge/MedSRPars/NoEnroute/Newphitau" #a
# folder_path <- "figures/SMSE/Salmon/NoHatch/NonTV/SimpleFecVul/TF/MedSRPars/NoEnroute/Newphitau" #b
# folder_path <- "figures/SMSE/Salmon/NoHatch/NonTV" #c
folder_path <- "figures/SMSE/Salmon/NoHatch" #d

# folder_path <- "figures/SMSE/Salmon/NoHatch/NonTV/SingleFec"
# folder_path <- "figures/SMSE/Salmon/NoHatch/SimpleFecVul/TF/SingleAge/NoEnroute"


# SOM <- readRDS(file.path("SOM", "SOM_Salmon_base_noTV_SimpleFecVul_TF_SingleAge_MedSRPars_NoEnroute_Newphitau.rds"))
# SOM <- readRDS(file.path("SOM", "SOM_Salmon_base_noTV_SimpleFecVul_TF_MedSRPars_NoEnroute_Newphitau.rds"))
# SOM <- readRDS(file.path("SOM", "SOM_Salmon_base_noTV.rds"))
SOM <- readRDS(file.path("SOM", "SOM_Salmon_base.rds"))


if (!dir.exists(here::here(folder_path))) {
  dir.create(here::here(folder_path), recursive = TRUE)
}


# Identify scenarios and management options ----
gr <- expand.grid(
  # u_preterminal = seq(0, 0.5, 0.02),# For (a) and (b)
  u_preterminal = seq(0, 0.7, 0.02),# for (c) and (d)
  n_yearling = 0
)
gr$n <- 1:length(gr[,1])


# Grab all model output ----
# scenario_unique <- unique(gr$Option_name) # Represented by individual table
SMSE_list <- lapply(gr$n, function(i) {
  # SMSE <- readRDS(file.path("SMSE",pop, "NoHatch", "NonTV", "SimpleFecVul", "TF", "SingleAge", "MedSRPars", "NoEnroute", "Newphitau", paste0("Salmon", i, ".rds")))
  # SMSE <- readRDS(file.path("SMSE",pop, "NoHatch", "NonTV", "SimpleFecVul", "TF", "MedSRPars", "NoEnroute", "Newphitau", paste0("Salmon", i, ".rds")))
  # SMSE <- readRDS(file.path("SMSE",pop, "NoHatch", "NonTV",   paste0("Salmon", i, ".rds")))
  SMSE <- readRDS(file.path("SMSE",pop, "NoHatch", paste0("Salmon", i, ".rds")))

  return(SMSE)
})

# Performance metrics (all simulations at end of projection) ----
# Get last year of projection with data (if only single age at mat, be careful here)
ngen <- floor(SOM@proyears / SOM@Bio@maxage)
y <- ngen * SOM@Bio@maxage - SOM@Bio@maxage + 1#length(SMSE_list[[1]]@NOS[1,1,1,])y <-  29



NS <- sapply(SMSE_list, function(x) {
  NS_a <- x@NOS[, 1, , y] + x@HOS[, 1, , y]
  rowSums(NS_a)
}) %>%
  reshape2::melt() %>%
  rename(Simulation = Var1, `Natural Spawners` = value, n = Var2)


Aggcatch <- sapply(SMSE_list, function(x) {#Aggregate catch
  tc_HOS <- apply(x@KT_HOS, c(1, 2, 4), sum)
  tc_NOS <- apply(x@KT_NOS, c(1, 2, 4), sum)
  ptc_HOS <- apply(x@KPT_HOS, c(1, 2, 4), sum)
  ptc_NOS <- apply(x@KPT_NOS, c(1, 2, 4), sum)
  tc_NOS[, ,y]  + ptc_NOS[, ,y] + tc_HOS[, ,y]+ ptc_HOS[, ,y]
  }) %>%
  reshape2::melt() %>%
  rename(Simulation = Var1, Aggcatch = value, n = Var2)

# State variables for all simulations in year y in one data frame
val_sim_all <- list(NS, Aggcatch) %>%
Reduce(left_join, .) %>%
  left_join(gr %>% select( n), by = "n") %>%
  reshape2::melt(id.vars = c("n", "Simulation"))


# Median and range for state variables across simulations
val_sim <- val_sim_all %>%
  summarise(m = mean(value),
            median = median(value, na.rm = TRUE),
            lwr = quantile(value, 0.25, na.rm = TRUE),
            upr = quantile(value, 0.75, na.rm = TRUE),
            .by = c( "n", "variable"))

#### Trade-off figures


# Spawners vs total catch
Sp_Catch <- val_sim %>%
  filter(variable %in% c("Natural Spawners", "Aggcatch")) %>%
  left_join(select(gr, u_preterminal, n_yearling, n)) %>%
  reshape2::dcast(u_preterminal + n_yearling ~ variable, value.var = "median")


# Get abundances and catch of Ricker UMSY
df <- val_sim %>%
  filter(variable %in% c("Natural Spawners", "Aggcatch")) %>%
  left_join(select(gr, u_preterminal, n_yearling, n)) %>%
  reshape2::dcast(u_preterminal + n_yearling ~ variable, value.var = "median")
# current <- df %>% filter(u_preterminal == round(UPTmed,2) ) %>%
#   rename(y = 'Natural Spawners', x = 'Aggcatch') %>% select(x, y)

log_cr <- log(SOM@Bio@kappa)#rstan::extract(samp)[["log_cr"]]

if(folder_path == "figures/SMSE/Salmon/NoHatch/NonTV/SimpleFecVul/TF/SingleAge/MedSRPars/NoEnroute/Newphitau"|
   folder_path == "figures/SMSE/Salmon/NoHatch/NonTV/SimpleFecVul/TF/MedSRPars/NoEnroute/Newphitau" ){
  umsy <- calc_Umsy_Ricker(log_cr) %>% median() #- 0.0275

}
# If SOM includes PT exploitatoin, remove this from UMSY (i.e., an adjusted UMSY that accounts for constant Terminal ER)
if(folder_path == "figures/SMSE/Salmon/NoHatch/NonTV" |
   folder_path == "figures/SMSE/Salmon/NoHatch"){
  SOM_UT <- readRDS(file.path("SOM", "SOM_Salmon_base.rds"))
  UT <- SOM_UT@Harvest@u_terminal %>% median()
  umsy <- calc_Umsy_Ricker(log_cr) %>% median() - UT
}


# In order to claculate SMSY, need to change inputs for phi to match new constant fecundity and mat, and update phi for new mat
# the current SOM@BIO@phi and tau are consisttent with revisions to fec and mat, so will give incorrect SMSY values
# beta <- 1/SOM@Bio@Smax[1]
# median(calc_Smsy_Ricker(log_cr, beta))

# Round umsy to an even number
umsy <- round(umsy * 100 /2) * 2 /100
rickerMSY <- df %>% filter(u_preterminal == umsy) %>%
  rename(x = 'Natural Spawners', y = 'Aggcatch') %>% select(x, y)

# Get abundances and catch of salmonMSE UMSY
# source('99-RefPts-UpperSoG.R')
# df <- val_sim %>%
#   filter(variable %in% c("Natural Spawners", "Aggcatch")) %>%
#   left_join(select(gr, u_preterminal, n_yearling, n)) %>%
#   reshape2::dcast(u_preterminal + n_yearling ~ variable, value.var = "median")
# umsy_sMSE <- round(SalmonRP$salmonMSE[['UMSY (preterminal)']] * 100 /2) * 2 /100
# sMSEMSY <- df %>% filter(u_preterminal == umsy_sMSE) %>%
#   rename(y = 'Natural Spawners', x = 'Aggcatch') %>% select(x, y)

gto3 <- plot_tradeoff(
  pm1 = Sp_Catch$'Natural Spawners',
  pm2 = Sp_Catch$`Aggcatch`,
  x1 = factor(Sp_Catch$u_preterminal),
  x2 = Sp_Catch$n_yearling,
  xlab = "Natural spawners (median)",
  ylab = "Aggregate catch (median)",
  x1lab = "Pre-terminal\nexploitation rate", # Change to pre-terminal for (a) and (b)
  x2lab = "Relative\nhatchery\nproduction"
) +
  geom_point(size = 3) +
  scale_shape_manual(values = 16) +
  # annotate("point", x = current$x, y = current$y, shape = 18, size = 5)
  annotate("point", x = rickerMSY$x, y = rickerMSY$y, shape = 8, size = 3) +
  theme( legend.text = element_text(size = 8),
         legend.title = element_text(size = 9),
         legend.spacing.y = unit(0.001, "cm"),
         legend.key.height = unit(0.4, "cm"))

  # annotate("point", x = sMSEMSY$x, y = sMSEMSY$y, shape = 6, size = 3)+

if(folder_path == "figures/SMSE/Salmon/NoHatch/NonTV/SimpleFecVul/TF/SingleAge/MedSRPars/NoEnroute/Newphitau"){
  gto3 <- gto3 +
    annotate( "text",  x = -Inf, y = Inf, label = "a",  hjust = -1,
                            vjust = 1.8, size = 4)
}

if(folder_path == "figures/SMSE/Salmon/NoHatch/NonTV/SimpleFecVul/TF/MedSRPars/NoEnroute/Newphitau"){
  gto3 <- gto3 +
    annotate( "text",  x = -Inf, y = Inf, label = "b",  hjust = -1,
              vjust = 1.8, size = 4)
}

if(folder_path == "figures/SMSE/Salmon/NoHatch/NonTV"){
  gto3 <- gto3 +
    annotate( "text",  x = -Inf, y = Inf, label = "c",  hjust = -1,
              vjust = 1.8, size = 4)
}

if(folder_path == "figures/SMSE/Salmon/NoHatch"){
  gto3 <- gto3 +
    annotate( "text",  x = -Inf, y = Inf, label = "d",  hjust = -1,
              vjust = 1.8, size = 4)
}

if(folder_path == "figures/SMSE/Salmon/NoHatch/NonTV/SimpleFecVul/TF/SingleAge/MedSRPars/NoEnroute/Newphitau" |
  folder_path == "figures/SMSE/Salmon/NoHatch/NonTV"
) {
  gto3 <- gto3 +
    theme(legend.position = "none")
}

if(folder_path == "figures/SMSE/Salmon/NoHatch/NonTV/SimpleFecVul/TF/SingleAge/MedSRPars/NoEnroute/Newphitau" |
   folder_path == "figures/SMSE/Salmon/NoHatch/NonTV/SimpleFecVul/TF/MedSRPars/NoEnroute/Newphitau"
) {
  gto3 <- gto3 +
    xlab(NULL)
}

if(folder_path == "figures/SMSE/Salmon/NoHatch/NonTV/SimpleFecVul/TF/MedSRPars/NoEnroute/Newphitau" |
   folder_path == "figures/SMSE/Salmon/NoHatch"
) {
  gto3 <- gto3 +
    ylab(NULL)
}

gto3

# gto3_NoHatch_NonTV_SimpleFecVul_TF_SingleAge_MedSRPars_NoEnroute_Newphitau <- gto3 #a
# gto3_NoHatch_NonTV_SimpleFecVul_TF_MedSRPars_NoEnroute_Newphitau <- gto3  #b
# gto3_NoHatch_NonTV <- gto3 # c
# gto3_NoHatch <- gto3 # d
#
# ggsave(file.path("figures", "SMSE", pop, "NoHatch",  "NonTV", "SimpleFecVul", "TF", "SingleAge", "MedSRPars", "NoEnroute", "Newphitau", paste0("gto3_NoHatch_", pop, file_suffix, "_NoHatch_NonTV_SimpleFecVul_TF_SingleAge_MedSRPars_NoEnroute_Newphitau.png")), gto3,
#        height = 7, width = 7)
# ggsave(file.path("figures", "SMSE", pop, "NoHatch",  "NonTV", "SimpleFecVul", "TF", "MedSRPars", "NoEnroute", "Newphitau", paste0("gto3_NoHatch_", pop, file_suffix, "_NoHatch_NonTV_SimpleFecVul_TF_MedSRPars_NoEnroute_Newphitau.png")), gto3,
#        height = 7, width = 7)
# ggsave(file.path("figures", "SMSE", pop, "NoHatch",  "NonTV", paste0("gto3_NoHatch_", pop, file_suffix, "_NoHatch_NonTV.png")), gto3,
#        height = 7, width = 7)
 # ggsave(file.path("figures", "SMSE", pop, "NoHatch",  paste0("gto3_NoHatch_", pop, file_suffix, "_NoHatch.png")), gto3,
 #        height = 7, width = 7)

gUmsy <- ggplot(Sp_Catch, aes(x=u_preterminal, y=Aggcatch)) +
  geom_point() +
  geom_line() +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  geom_point(size = 3) +
  scale_shape_manual(values = 16) +
  geom_vline(xintercept = umsy, linetype = "dashed") +
  xlab("Terminal exploitaion rate") + #"Terminal exploitation rate"
  ylab("Aggregate catch (median)")



if(folder_path == "figures/SMSE/Salmon/NoHatch/NonTV/SimpleFecVul/TF/SingleAge/MedSRPars/NoEnroute/Newphitau"){
  gUmsy <- gUmsy +
    annotate( "text",  x = -Inf, y = Inf, label = "a",  hjust = -1,
              vjust = 1.8, size = 4)
}

if(folder_path == "figures/SMSE/Salmon/NoHatch/NonTV/SimpleFecVul/TF/MedSRPars/NoEnroute/Newphitau"){
  gUmsy <- gUmsy +
    annotate( "text",  x = -Inf, y = Inf, label = "b",  hjust = -1,
              vjust = 1.8, size = 4)
}

if(folder_path == "figures/SMSE/Salmon/NoHatch/NonTV"){
  gUmsy <- gUmsy +
    annotate( "text",  x = -Inf, y = Inf, label = "c",  hjust = -1,
              vjust = 1.8, size = 4)
}

if(folder_path == "figures/SMSE/Salmon/NoHatch"){
  gUmsy <- gUmsy +
    annotate( "text",  x = -Inf, y = Inf, label = "d",  hjust = -1,
              vjust = 1.8, size = 4)
}



# if(folder_path == "figures/SMSE/Salmon/NoHatch/NonTV/SimpleFecVul/TF/SingleAge/MedSRPars/NoEnroute/Newphitau" |
#    folder_path == "figures/SMSE/Salmon/NoHatch/NonTV/SimpleFecVul/TF/MedSRPars/NoEnroute/Newphitau"
# ) {
#   gUmsy <- gUmsy +
#     xlab(NULL)
# }

if(folder_path == "figures/SMSE/Salmon/NoHatch/NonTV/SimpleFecVul/TF/MedSRPars/NoEnroute/Newphitau" |
   folder_path == "figures/SMSE/Salmon/NoHatch"
) {
  gUmsy <- gUmsy +
    ylab(NULL)
}

gUmsy
# gUmsy_NoHatch_NonTV_SimpleFecVul_TF_SingleAge_MedSRPars_NoEnroute_Newphitau <- gUmsy #a
# gUmsy_NoHatch_NonTV_SimpleFecVul_TF_MedSRPars_NoEnroute_Newphitau <- gUmsy  #b
# gUmsy_NoHatch_NonTV <- gUmsy # c
# gUmsy_NoHatch <- gUmsy # d


# assign(paste0("Sp_Catch_c_", pop), Sp_Catch)
# assign(paste0("Sp_Catch_d_", pop), Sp_Catch)
Sp_Catch_d_Salmon <- Sp_Catch_d_Salmon %>%
  mutate(label = "Time-varying")

Sp_Catch_c_Salmon <- Sp_Catch_c_Salmon %>%
  mutate(label = "Non time-varying")

Sp_Catch_comb <- rbind(Sp_Catch_c_Salmon, Sp_Catch_d_Salmon)

gUmsy_c_d <- ggplot(Sp_Catch_comb, aes(x=u_preterminal, y=Aggcatch, group = as.factor(label), shape = as.factor(label))) +
  geom_line() +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  geom_point(size = 3) +
  scale_shape_manual(values = c(16, 1)) +
  geom_vline(xintercept = umsy, linetype = "dashed") +
  xlab("Pre-terminal exploitaion rate") +
  ylab("Aggregate catch (median)") +
  theme(legend.title = element_blank()) +
  annotate( "text",  x = -Inf, y = Inf, label = "c",  hjust = -1,
            vjust = 1.8, size = 4)



if(FALSE){
  gto3_com <- (gto3_NoHatch_NonTV_SimpleFecVul_TF_SingleAge_MedSRPars_NoEnroute_Newphitau  +
                 gto3_NoHatch_NonTV_SimpleFecVul_TF_MedSRPars_NoEnroute_Newphitau)/
    # plot_spacer() /
    (gto3_NoHatch_NonTV + gto3_NoHatch )
    # plot_layout(widths = c(1, 2)) +
    # plot_layout(heights = c(1,0.5,1)) +
    # plot_layout(guides = "collect")
gto3_com
ggsave(file.path("figures", "SMSE", pop, "NoHatch", paste0("gto3_combined", pop, file_suffix, ".png")), gto3_com,
       height = 7, width = 7)
}

if(FALSE){
  gUmsy_com <- (gUmsy_NoHatch_NonTV_SimpleFecVul_TF_SingleAge_MedSRPars_NoEnroute_Newphitau  +
                 gUmsy_NoHatch_NonTV_SimpleFecVul_TF_MedSRPars_NoEnroute_Newphitau)/
    # plot_spacer() /
    (gUmsy_NoHatch_NonTV + gUmsy_NoHatch )
  # plot_layout(widths = c(1, 2)) +
  # plot_layout(heights = c(1,0.5,1)) +
  # plot_layout(guides = "collect")
  gUmsy_com
  ggsave(file.path("figures", "SMSE", pop, "NoHatch", paste0("gUmsy_combined", pop, file_suffix, ".png")), gUmsy_com,
         height = 7, width = 7)
}


if(FALSE){
  row2 <- (gUmsy_c_d + plot_spacer() +  plot_layout(widths = c(2, 1)))
  gUmsy_com2 <- (gUmsy_NoHatch_NonTV_SimpleFecVul_TF_SingleAge_MedSRPars_NoEnroute_Newphitau  +
                  gUmsy_NoHatch_NonTV_SimpleFecVul_TF_MedSRPars_NoEnroute_Newphitau)/
    (row2)
  # plot_layout(widths = c(1, 2)) +
  # plot_layout(heights = c(1,0.5,1)) +
  # plot_layout(guides = "collect")
  gUmsy_com2
  ggsave(file.path("figures", "SMSE", pop, "NoHatch", paste0("gUmsy_combined2", pop, file_suffix, ".png")), gUmsy_com2,
         height = 7, width = 7)
}

