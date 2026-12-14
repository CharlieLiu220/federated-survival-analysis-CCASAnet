#------------------------------------------------------------------------------------------#
#           Meta-analysis for CCASAnet Federated Survival Analysis Study                  #
#------------------------------------------------------------------------------------------#
# Fixed-effect meta-analysis of site-specific Cox regression estimates.
#   - Complete case: site-specific estimates (bhat_i) and variances (Vhat_i) are taken
#     from the *_initialize.json files generated in 02_simulated-federated-analysis.R.
#   - Multiple imputation: site-specific Cox fits on each locally imputed dataset are
#     pooled within site via Rubin's rules, then combined across sites.
#
# Analyses focus on 3 sites: Brazil, Chile, Mexico
# Outcomes: (1) major regimen change; (2) virologic failure
#
# Prerequisites:
#   - 01_centralized-analysis.R: trt.95.3sites.fit, vl.95.3sites.fit (for labeling),
#       trt.95.mi.3sites.split.mi, vl.95.mi.3sites.split.mi (locally imputed datasets by site)
#   - 02_simulated-federated-analysis.R: ./regimenchange/chile/complete-case/*_initialize.json,
#       ./virologicfailure/chile/complete-case/*_initialize.json


# --- Load libraries and source files --- #

source("./main/loadlibrary-ccasanet.R")
source("./main/distributed-analysis-ccasanet.R")


# ======================================================================================== #
#                         MAJOR REGIMEN CHANGE -- COMPLETE CASE                          #
# ======================================================================================== #

# site-specific estimates from *_initialize.json (02_simulated-federated-analysis.R)

site_1_AD = fromJSON(file = "./regimenchange/chile/complete-case/chile_initialize.json")
site_2_AD = fromJSON(file = "./regimenchange/chile/complete-case/brazil_initialize.json")
site_3_AD = fromJSON(file = "./regimenchange/chile/complete-case/mexico_initialize.json")
trt.95.3sites.fit.meta = meta(list(site_1_AD, site_2_AD, site_3_AD), random = FALSE)
trt.95.3sites.fit.meta %>%
  select(-all_of(c("estimate"))) %>%
  mutate(name=names(coefficients(trt.95.3sites.fit))) %>%
  column_to_rownames(var = "name") %>%
  select(all_of(c("hr", "lower.95", "upper.95", "std.error", "p.value"))) %>%
  knitr::kable("simple")


# ======================================================================================== #
#                      MAJOR REGIMEN CHANGE -- MULTIPLE IMPUTATION                       #
# ======================================================================================== #

## local fit for each imputed dataset
trt.95.mi.3sites.split.mi.fit.meta = sapply(trt.95.mi.3sites.split.mi, function(x) {
  sapply(x, function(y)
    coxph(Surv(ARTchange_status.years, ARTchange_status=="major treatment change") ~
            sex_mode+age+clinicalAIDS+cd4_v_initial_sqrt+rna_v_initial_log+
            calendaryear+initialARTtype, data = y), simplify = F)
}, simplify = F)
## account for imputation uncertainty within each site
trt.95.mi.3sites.split.mi.fit.meta = sapply(trt.95.mi.3sites.split.mi.fit.meta, function(x) {
  summary(pool(x))
}, simplify = F)
## meta-analysis across sites
trt.95.mi.3sites.split.mi.fit.meta = meta.mi(trt.95.mi.3sites.split.mi.fit.meta, random = FALSE)
trt.95.mi.3sites.split.mi.fit.meta %>%
  select(-all_of(c("estimate"))) %>%
  mutate(name=names(coefficients(trt.95.3sites.fit))) %>%
  column_to_rownames(var = "name") %>%
  select(all_of(c("hr", "lower.95", "upper.95", "std.error", "p.value"))) %>%
  knitr::kable("simple")


# ======================================================================================== #
#                           VIROLOGIC FAILURE -- COMPLETE CASE                           #
# ======================================================================================== #

# site-specific estimates from *_initialize.json (02_simulated-federated-analysis.R)

site_1_AD = fromJSON(file = "./virologicfailure/chile/complete-case/chile_initialize.json")
site_2_AD = fromJSON(file = "./virologicfailure/chile/complete-case/brazil_initialize.json")
site_3_AD = fromJSON(file = "./virologicfailure/chile/complete-case/mexico_initialize.json")
vl.95.3sites.fit.meta = meta(list(site_1_AD, site_2_AD, site_3_AD), random = FALSE)
vl.95.3sites.fit.meta %>%
  select(-all_of(c("estimate"))) %>%
  mutate(name=names(coefficients(vl.95.3sites.fit))) %>%
  column_to_rownames(var = "name") %>%
  select(all_of(c("hr", "lower.95", "upper.95", "std.error", "p.value"))) %>%
  knitr::kable("simple")


# ======================================================================================== #
#                        VIROLOGIC FAILURE -- MULTIPLE IMPUTATION                        #
# ======================================================================================== #

## local fit for each imputed dataset
vl.95.mi.3sites.split.mi.fit.meta = sapply(vl.95.mi.3sites.split.mi, function(x) {
  sapply(x, function(y)
    coxph(Surv(vlfailure_status.years, vlfailure_status=="virologic failure") ~
            sex_mode+age+clinicalAIDS+cd4_v_initial_sqrt+rna_v_initial_log+
            calendaryear+initialARTtype, data = y), simplify = F)
}, simplify = F)
## account for imputation uncertainty within each site
vl.95.mi.3sites.split.mi.fit.meta = sapply(vl.95.mi.3sites.split.mi.fit.meta, function(x) {
  summary(pool(x))
}, simplify = F)
## meta-analysis across sites
vl.95.mi.3sites.split.mi.fit.meta = meta.mi(vl.95.mi.3sites.split.mi.fit.meta, random = FALSE)
vl.95.mi.3sites.split.mi.fit.meta %>%
  select(-all_of(c("estimate"))) %>%
  mutate(name=names(coefficients(vl.95.3sites.fit))) %>%
  column_to_rownames(var = "name") %>%
  select(all_of(c("hr", "lower.95", "upper.95", "std.error", "p.value"))) %>%
  knitr::kable("simple")
