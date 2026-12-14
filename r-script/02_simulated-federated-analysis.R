#------------------------------------------------------------------------------------------#
#     Simulated Federated Analysis for CCASAnet Federated Survival Analysis Study         #
#------------------------------------------------------------------------------------------#
# This script performs a simulated federated analysis in which all participating sites'
# data are available locally. The ODACH algorithm (pda package; model = 'ODAC' with
# heterogeneity = TRUE) replicates the communication protocol of a genuine federated
# analysis without actual data transfer across institutions. Chile is the lead site.
#
# The site-specific Cox regression estimates (bhat_i) and variances (Vhat_i) written to
# *_initialize.json during initialization are used for the complete-case meta-analysis
# in 03_meta-analysis.R.
#
# Analyses focus on 3 sites: Brazil, Chile, Mexico
# Outcomes: (1) major regimen change; (2) virologic failure
#
# Prerequisites: run 01_centralized-analysis.R to prepare the following objects:
#   trt.95.3sites, vl.95.3sites             (complete-case analysis datasets)
#   trt.95.mi.3sites.split.mi.d             (list of m imputed datasets, major regimen change)
#   vl.95.mi.3sites.split.mi.d              (list of m imputed datasets, virologic failure)
#   trt.95.3sites.fit, vl.95.3sites.fit     (centralized Cox fits, for labeling)


# --- Load libraries and source files --- #

source("./main/loadlibrary-ccasanet.R")
source("./main/distributed-analysis-ccasanet.R")

mydir = getwd()


# ======================================================================================== #
#                     MAJOR REGIMEN CHANGE -- COMPLETE CASE                               #
# ======================================================================================== #

trt.95.3sites.chile.fit.dist = regimenchange.cscox.distributed(
  data      = list(trt.95.3sites),
  leadsite  = "chile",
  mydir     = mydir,
  method    = "Nelder-Mead",
  merge     = TRUE
)
trt.95.3sites.chile.fit.dist[[1]] %>%
  as.data.frame() %>%
  select(all_of(c("hr", "lower.95", "upper.95", "std.error", "p.value"))) %>%
  mutate(name=names(coefficients(trt.95.3sites.fit))) %>%
  column_to_rownames(var = "name") %>% knitr::kable("simple")


# ======================================================================================== #
#                   MAJOR REGIMEN CHANGE -- MULTIPLE IMPUTATION                           #
# ======================================================================================== #
# Local imputation is performed at each site (see 01_centralized-analysis.R).
# The ODACH algorithm is applied to each imputed dataset; results are pooled via Rubin's rules.

trt.95.mi.3sites.split.mi.fit.dist = regimenchange.cscox.distributed(
  data      = trt.95.mi.3sites.split.mi.d,
  leadsite  = "chile",
  mydir     = mydir,
  method    = "Nelder-Mead",
  merge     = TRUE
)
mi.pool.rubin(trt.95.mi.3sites.split.mi.fit.dist,
              nrow(trt.95.mi.3sites.split.mi.d[[1]])) %>%
  as.data.frame() %>%
  mutate(lower.95 = exp(estimate - qnorm(.975)*std.error),
         upper.95 = exp(estimate + qnorm(.975)*std.error)) %>%
  select(all_of(c("hr", "lower.95", "upper.95", "std.error", "p.value"))) %>%
  mutate(name=names(coefficients(trt.95.3sites.fit))) %>%
  column_to_rownames(var = "name") %>% knitr::kable("simple")


# ======================================================================================== #
#                       VIROLOGIC FAILURE -- COMPLETE CASE                                #
# ======================================================================================== #

vl.95.3sites.chile.fit.dist = virologicfailure.cscox.distributed(
  data      = list(vl.95.3sites),
  leadsite  = "chile",
  mydir     = mydir,
  method    = "Nelder-Mead",
  merge     = TRUE
)
vl.95.3sites.chile.fit.dist[[1]] %>%
  as.data.frame() %>%
  select(all_of(c("hr", "lower.95", "upper.95", "std.error", "p.value"))) %>%
  mutate(name=names(coefficients(vl.95.3sites.fit))) %>%
  column_to_rownames(var = "name") %>% knitr::kable("simple")


# ======================================================================================== #
#                     VIROLOGIC FAILURE -- MULTIPLE IMPUTATION                            #
# ======================================================================================== #

vl.95.mi.3sites.split.mi.fit.dist = virologicfailure.cscox.distributed(
  data      = vl.95.mi.3sites.split.mi.d,
  leadsite  = "chile",
  mydir     = mydir,
  method    = "Nelder-Mead",
  merge     = TRUE
)
mi.pool.rubin(vl.95.mi.3sites.split.mi.fit.dist,
              nrow(vl.95.mi.3sites.split.mi.d[[1]])) %>%
  as.data.frame() %>%
  mutate(lower.95 = exp(estimate - qnorm(.975)*std.error),
         upper.95 = exp(estimate + qnorm(.975)*std.error)) %>%
  select(all_of(c("hr", "lower.95", "upper.95", "std.error", "p.value"))) %>%
  mutate(name=names(coefficients(vl.95.3sites.fit))) %>%
  column_to_rownames(var = "name") %>% knitr::kable("simple")
