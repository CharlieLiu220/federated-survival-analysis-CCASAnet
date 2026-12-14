#------------------------------------------------------------------------------------------#
#        Centralized Analysis for CCASAnet Federated Survival Analysis Study              #
#------------------------------------------------------------------------------------------#
# This script performs:
# 1. Preparation of the analysis samples from the cleaned analysis dataset
# 2. Summary statistics by site (Table 1)
# 3. Centralized stratified cause-specific Cox regression (complete case)
# 4. Site-specific (local) Cox regression (complete case)
# 5. Local multiple imputation by site and centralized stratified Cox regression
#    pooled via Rubin's rules
#
# Analyses focus on 3 sites: Brazil, Chile, Mexico
# Outcomes: (1) major regimen change; (2) virologic failure (death as a competing event)
# Closing date defined as the .95 quantile of the distribution of last observations per site
#
# Run order: 01_centralized-analysis.R -> 02_simulated-federated-analysis.R
#            -> 03_meta-analysis.R


# --- Load libraries and source files --- #

source("./main/loadlibrary-ccasanet.R")
source("./main/centralized-analysis-ccasanet2024.R")
source("./main/distributed-analysis-ccasanet.R")


# ======================================================================================== #
#                                   ANALYSIS DATASET                                      #
# ======================================================================================== #
# The cleaned analysis dataset (one row per patient) is not included in this repository.
# Initial ART type and major regimen change are derived from ART records re-classified
# with a clinician-reviewed ARV dictionary (NNRTI, PI, INSTI, Other).
# Required columns include: patient_id, site, recart_d, sex, mode_new, age, clinicalAIDS,
#   cd4_v_initial_sqrt, rna_v_initial_log, calendaryear, initialARTtype,
#   ARTchange_y_d, ARTchange_y_oth, ARTchange_status.95, vlfailure_y_d,
#   vlfailure_status.95, death_y_d, lastobs_d, siteclosedate.95

hiv = readRDS("./Data/ccasanet-analysis-data.rds")

# --- Exclusions and analysis variables --- #

# exclude subjects whose major regimen change is to a 'non-HAART' regimen
hiv = hiv[sapply(hiv$ARTchange_y_oth, function(x) {
  ifelse(is.na(x), TRUE,
         ifelse(str_detect(x, pattern = "non-HAART"), FALSE, TRUE))
}), ]
# exclude subjects whose initial ART type is 'Other'
hiv = hiv %>% subset(initialARTtype!="Other")
hiv$initialARTtype = factor(hiv$initialARTtype, levels = c("NNRTI", "PI", "INSTI"))
# sex + probable route of infection
hiv$sex_mode = sapply(1:nrow(hiv), function(i) {
  ifelse(is.na(hiv$sex[i]), NA,
         ifelse(hiv$sex[i]=="Female", "Female",
                ifelse(is.na(hiv$mode_new[i]), NA,
                       ifelse(hiv$mode_new[i]=="MSM", "Male-MSM", "Male-Other"))))
}) %>% factor(levels = c("Female", "Male-MSM", "Male-Other"))

## variables of interest
trt.var.model = c("ARTchange_status.years", "ARTchange_status", "site", "sex_mode", "age",
                  "clinicalAIDS", "cd4_v_initial_sqrt", "rna_v_initial_log", "calendaryear", "initialARTtype")
vl.var.model  = c("vlfailure_status.years", "vlfailure_status", "site", "sex_mode", "age",
                  "clinicalAIDS", "cd4_v_initial_sqrt", "rna_v_initial_log", "calendaryear", "initialARTtype")
## variables for multiple imputation
trt.var.model.imp = c("ARTchange_status.years", "ARTchange_status", "site", "sex", "age",
                      "mode_new", "clinicalAIDS", "cd4_v_initial_sqrt", "rna_v_initial_log",
                      "calendaryear", "initialARTtype")
vl.var.model.imp  = c("vlfailure_status.years", "vlfailure_status", "site", "sex", "age",
                      "mode_new", "clinicalAIDS", "cd4_v_initial_sqrt", "rna_v_initial_log",
                      "calendaryear", "initialARTtype")

m = 10 # number of imputed datasets


# --- Analysis samples (3 sites) --- #

## all subjects (used for multiple imputation)
trt.95.mi = regimenchange.cscox(data = hiv, quantile = .95, complete = FALSE, includeHaiti = FALSE, merge = TRUE)
vl.95.mi  = virologicfailure.cscox(data = hiv, quantile = .95, complete = FALSE, includeHaiti = FALSE, merge = TRUE)
trt.95.mi.3sites = trt.95.mi$trt %>%
  subset(site=="brazil" | site=="chile" | site=="mexico") %>%
  mutate(site = factor(site, levels=c("brazil", "chile", "mexico")))
vl.95.mi.3sites = vl.95.mi$vl %>%
  subset(site=="brazil" | site=="chile" | site=="mexico") %>%
  mutate(site = factor(site, levels=c("brazil", "chile", "mexico")))

## complete cases
trt.95 = regimenchange.cscox(data = hiv, quantile = .95, complete = TRUE, includeHaiti = FALSE, merge = TRUE)
vl.95  = virologicfailure.cscox(data = hiv, quantile = .95, complete = TRUE, includeHaiti = FALSE, merge = TRUE)
trt.95.3sites = trt.95$trt %>%
  subset(site=="brazil" | site=="chile" | site=="mexico") %>%
  mutate(site = factor(site, levels=c("brazil", "chile", "mexico")))
vl.95.3sites = vl.95$vl %>%
  subset(site=="brazil" | site=="chile" | site=="mexico") %>%
  mutate(site = factor(site, levels=c("brazil", "chile", "mexico")))


# ======================================================================================== #
#                                      TABLE 1                                            #
# ======================================================================================== #

trt.95.mi.3sites %>% select(all_of(c(intersect(trt.var.model, vl.var.model), "ARTchange_status"))) %>%
  tbl_summary(by=site, missing = "ifany",
              label = list(sex_mode = "Sex+Probable Route of Infection", age="Age",
                           clinicalAIDS = "Clinical AIDS",
                           cd4_v_initial_sqrt = "CD4 count square root",
                           rna_v_initial_log = "Log10 viral load",
                           initialARTtype = "Initial ART",
                           calendaryear = "Calendar year"),
              type = list(calendaryear ~ "continuous"),
              missing_text = "NA") %>%
  add_overall() %>% bold_labels() %>% as_gt() %>%
  gt::tab_header(title = "Summary Table by site",
                 subtitle = "Only keep 3 sites")


# ======================================================================================== #
#                     MAJOR REGIMEN CHANGE -- COMPLETE CASE                               #
# ======================================================================================== #

# --- Centralized analysis --- #

trt.95.3sites.fit = coxph(Surv(ARTchange_status.years, ARTchange_status=="major treatment change") ~
                            strata(site)+sex_mode+age+clinicalAIDS+cd4_v_initial_sqrt+
                            rna_v_initial_log+calendaryear+initialARTtype,
                          data = trt.95.3sites)
## sample size
data.frame(site = c("brazil", "chile", "mexico", "total"),
           sample.size = c(table(trt.95.3sites$site) %>% unname(), nrow(trt.95.3sites)),
           event.size  = c(sapply(levels(trt.95.3sites$site), function(x)
             trt.95.3sites %>% subset(site==x & ARTchange_status=="major treatment change") %>% nrow()) %>% unname(),
             trt.95.3sites %>% subset(ARTchange_status=="major treatment change") %>% nrow())) %>%
  knitr::kable("simple")
## results
cbind(summary(trt.95.3sites.fit)$conf.int[,-2],
      std.error = sqrt(diag(trt.95.3sites.fit$var)),
      pvalue = summary(trt.95.3sites.fit)$coefficients[, "Pr(>|z|)"]) %>%
  knitr::kable("simple")


# --- Local (site-specific) analysis --- #

trt.95.3sites.fit.local = sapply(c("brazil", "chile", "mexico"), function(s) {
  coxph(Surv(ARTchange_status.years, ARTchange_status=="major treatment change") ~
          sex_mode+age+clinicalAIDS+cd4_v_initial_sqrt+rna_v_initial_log+calendaryear+initialARTtype,
        data = trt.95.3sites %>% subset(site == s))
}, simplify = F)
for(s in names(trt.95.3sites.fit.local)){
  fit = trt.95.3sites.fit.local[[s]]
  print(cbind(summary(fit)$conf.int[,-2],
              std.error = sqrt(diag(fit$var)),
              pvalue = summary(fit)$coefficients[, "Pr(>|z|)"]) %>%
          knitr::kable("simple", caption = s))
}


# ======================================================================================== #
#                   MAJOR REGIMEN CHANGE -- MULTIPLE IMPUTATION                           #
# ======================================================================================== #

# --- Local multiple imputation by site (predictive mean matching) --- #

trt.95.mi.3sites.split = split(trt.95.mi.3sites, trt.95.mi.3sites$site)
trt.95.mi.3sites.split.mi = sapply(trt.95.mi.3sites.split, function(x)
  mice(x %>% select(all_of(trt.var.model.imp)), m=m, method = "pmm", seed = 0108, printFlag = FALSE),
  simplify = F)
trt.95.mi.3sites.split.mi = sapply(trt.95.mi.3sites.split.mi, function(x) {
  sapply(1:m, function(y) complete(x, action=y) %>%
           mutate(sex_mode = ifelse(sex=="Female", "Female",
                                    ifelse(mode_new=="MSM", "Male-MSM", "Male-Other")) %>%
                    factor(levels = c("Female", "Male-MSM", "Male-Other"))), simplify = F)
}, simplify = F)
## for each imputed dataset, pool sites after local imputation
trt.95.mi.3sites.split.mi.d = sapply(1:m, function(x) {
  rbind(trt.95.mi.3sites.split.mi[["brazil"]][[x]],
        trt.95.mi.3sites.split.mi[["chile"]][[x]],
        trt.95.mi.3sites.split.mi[["mexico"]][[x]])
}, simplify = F)


# --- Centralized analysis (Rubin's rules) --- #

trt.95.mi.3sites.split.mi.fit = sapply(trt.95.mi.3sites.split.mi.d, function(x) {
  coxph(Surv(ARTchange_status.years, ARTchange_status=="major treatment change") ~
          strata(site)+sex_mode+age+clinicalAIDS+cd4_v_initial_sqrt+
          rna_v_initial_log+calendaryear+initialARTtype, data = x)
}, simplify = F)
trt.95.mi.3sites.split.mi.fit = sapply(trt.95.mi.3sites.split.mi.fit, function(x) {
  tmp = summary(x)$coefficients[,c(1:3, 5)]
  colnames(tmp) = c("estimate","hr","std.error","pvalue")
  ci.tmp = summary(x)$conf.int[,3:4]
  as.data.frame(cbind(tmp, ci.tmp))
}, simplify = F)
trt.95.mi.3sites.split.mi.fit = mi.pool.rubin(trt.95.mi.3sites.split.mi.fit,
                                               nrow(trt.95.mi.3sites.split.mi.d[[1]]))
## sample size
data.frame(site = c("brazil", "chile", "mexico", "total"),
           sample.size = c(table(trt.95.mi.3sites$site) %>% unname(), nrow(trt.95.mi.3sites)),
           event.size  = c(sapply(levels(trt.95.mi.3sites$site), function(x)
             trt.95.mi.3sites %>% subset(site==x & ARTchange_status=="major treatment change") %>% nrow()) %>% unname(),
             trt.95.mi.3sites %>% subset(ARTchange_status=="major treatment change") %>% nrow())) %>%
  knitr::kable("simple")
## results
trt.95.mi.3sites.split.mi.fit %>%
  mutate(lower.95 = exp(estimate - qnorm(.975)*std.error),
         upper.95 = exp(estimate + qnorm(.975)*std.error)) %>%
  select(all_of(c("hr","lower.95","upper.95", "std.error", "p.value"))) %>%
  mutate(name=names(coefficients(trt.95.3sites.fit))) %>%
  column_to_rownames(var = "name") %>% knitr::kable("simple")




# ======================================================================================== #
#                       VIROLOGIC FAILURE -- COMPLETE CASE                                #
# ======================================================================================== #

# --- Centralized analysis --- #

vl.95.3sites.fit = coxph(Surv(vlfailure_status.years, vlfailure_status=="virologic failure") ~
                           strata(site)+sex_mode+age+clinicalAIDS+cd4_v_initial_sqrt+
                           rna_v_initial_log+calendaryear+initialARTtype,
                         data = vl.95.3sites)
## sample size
data.frame(site = c("brazil", "chile", "mexico", "total"),
           sample.size = c(table(vl.95.3sites$site) %>% unname(), nrow(vl.95.3sites)),
           event.size  = c(sapply(levels(vl.95.3sites$site), function(x)
             vl.95.3sites %>% subset(site==x & vlfailure_status=="virologic failure") %>% nrow()) %>% unname(),
             vl.95.3sites %>% subset(vlfailure_status=="virologic failure") %>% nrow())) %>%
  knitr::kable("simple")
## results
cbind(summary(vl.95.3sites.fit)$conf.int[,-2],
      std.error = sqrt(diag(vl.95.3sites.fit$var)),
      pvalue = summary(vl.95.3sites.fit)$coefficients[, "Pr(>|z|)"]) %>%
  knitr::kable("simple")


# --- Local (site-specific) analysis --- #

vl.95.3sites.fit.local = sapply(c("brazil", "chile", "mexico"), function(s) {
  coxph(Surv(vlfailure_status.years, vlfailure_status=="virologic failure") ~
          sex_mode+age+clinicalAIDS+cd4_v_initial_sqrt+rna_v_initial_log+calendaryear+initialARTtype,
        data = vl.95.3sites %>% subset(site == s))
}, simplify = F)
for(s in names(vl.95.3sites.fit.local)){
  fit = vl.95.3sites.fit.local[[s]]
  print(cbind(summary(fit)$conf.int[,-2],
              std.error = sqrt(diag(fit$var)),
              pvalue = summary(fit)$coefficients[, "Pr(>|z|)"]) %>%
          knitr::kable("simple", caption = s))
}


# ======================================================================================== #
#                     VIROLOGIC FAILURE -- MULTIPLE IMPUTATION                            #
# ======================================================================================== #

# --- Local multiple imputation by site (predictive mean matching) --- #

vl.95.mi.3sites.split = split(vl.95.mi.3sites, vl.95.mi.3sites$site)
vl.95.mi.3sites.split.mi = sapply(vl.95.mi.3sites.split, function(x)
  mice(x %>% select(all_of(vl.var.model.imp)), m=m, method = "pmm", seed = 0108, printFlag = FALSE),
  simplify = F)
vl.95.mi.3sites.split.mi = sapply(vl.95.mi.3sites.split.mi, function(x) {
  sapply(1:m, function(y) complete(x, action=y) %>%
           mutate(sex_mode = ifelse(sex=="Female", "Female",
                                    ifelse(mode_new=="MSM", "Male-MSM", "Male-Other")) %>%
                    factor(levels = c("Female", "Male-MSM", "Male-Other"))), simplify = F)
}, simplify = F)
## for each imputed dataset, pool sites after local imputation
vl.95.mi.3sites.split.mi.d = sapply(1:m, function(x) {
  rbind(vl.95.mi.3sites.split.mi[["brazil"]][[x]],
        vl.95.mi.3sites.split.mi[["chile"]][[x]],
        vl.95.mi.3sites.split.mi[["mexico"]][[x]])
}, simplify = F)


# --- Centralized analysis (Rubin's rules) --- #

vl.95.mi.3sites.split.mi.fit = sapply(vl.95.mi.3sites.split.mi.d, function(x) {
  coxph(Surv(vlfailure_status.years, vlfailure_status=="virologic failure") ~
          strata(site)+sex_mode+age+clinicalAIDS+cd4_v_initial_sqrt+
          rna_v_initial_log+calendaryear+initialARTtype, data = x)
}, simplify = F)
vl.95.mi.3sites.split.mi.fit = sapply(vl.95.mi.3sites.split.mi.fit, function(x) {
  tmp = summary(x)$coefficients[,c(1:3,5)]
  colnames(tmp) = c("estimate","hr","std.error","pvalue")
  as.data.frame(tmp)
}, simplify = F)
vl.95.mi.3sites.split.mi.fit = mi.pool.rubin(vl.95.mi.3sites.split.mi.fit,
                                              nrow(vl.95.mi.3sites.split.mi.d[[1]]))
## sample size
data.frame(site = c("brazil", "chile", "mexico", "total"),
           sample.size = c(table(vl.95.mi.3sites$site) %>% unname(), nrow(vl.95.mi.3sites)),
           event.size  = c(sapply(levels(vl.95.mi.3sites$site), function(x)
             vl.95.mi.3sites %>% subset(site==x & vlfailure_status=="virologic failure") %>% nrow()) %>% unname(),
             vl.95.mi.3sites %>% subset(vlfailure_status=="virologic failure") %>% nrow())) %>%
  knitr::kable("simple")
## results
vl.95.mi.3sites.split.mi.fit %>%
  mutate(lower.95 = exp(estimate - qnorm(.975)*std.error),
         upper.95 = exp(estimate + qnorm(.975)*std.error)) %>%
  select(all_of(c("hr","lower.95","upper.95", "std.error", "p.value"))) %>%
  mutate(name=names(coefficients(vl.95.3sites.fit))) %>%
  column_to_rownames(var = "name") %>% knitr::kable("simple")
