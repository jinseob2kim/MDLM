## Data import and preprocessing for the applications (Section 5)
## Run from the project root. Creates
##   out, out.label               : SUPPORT hospital survivors (main application)
##   out.dupont, out.label.dupont : 996-patient SUPPORT teaching subset used in Kim (2018)
##   out.slid, out.label.slid     : Ontario Survey of Labour and Income Dynamics, 1994 (inverted U)

library(data.table); library(magrittr); library(jstable)

## 1. SUPPORT, full public data (Knaus et al. 1995) ------------------------------------
# Source: Vanderbilt Biostatistics data repository
# s <- fread(cmd = "curl -sL https://hbiostat.org/data/repo/support2csv.zip | funzip")
s <- fread("data/support2.csv", drop = 1)[hospdead == 0]     # hospital survivors
s[, loglos := log(slos)]                                      # slos: days from entry to discharge
## Zeros are excluded from the exposure analyses: meanbp = 0 records a cardiac arrest on day 3
## (data provider's description), and zeros of hrt, resp and wblc are not values on the physiological scale.
zero_na <- c("meanbp", "hrt", "resp", "wblc")
zero_n <- c(s[, lapply(.SD, function(v) sum(v == 0, na.rm = TRUE)), .SDcols = zero_na],
            with_arrest = list(s[meanbp == 0, .(hrt = sum(hrt == 0, na.rm = TRUE), resp = sum(resp == 0, na.rm = TRUE))]))
s[, (zero_na) := lapply(.SD, function(v) replace(as.numeric(v), v == 0, NA)), .SDcols = zero_na]
s[, lwblc := log(wblc)]                                       # white cell count is analysed on the log scale
s[, sex := factor(sex, levels = c("female", "male"), labels = c("Female", "Male"))]

varlist <- list(
  Outcome  = "loglos",
  Exposure = c("meanbp", "hrt", "resp", "temp", "sod", "lwblc"),
  Base     = c("age", "sex")
)

out <- s[, .SD, .SDcols = unlist(varlist)]

factor_vars <- names(out)[sapply(out, function(x) length(table(x))) <= 6]
out[, (factor_vars) := lapply(.SD, factor), .SDcols = factor_vars]
conti_vars <- setdiff(names(out), factor_vars)
out[, (conti_vars) := lapply(.SD, as.numeric), .SDcols = conti_vars]

out.label <- mk.lev(out)
out.label[variable == "loglos", var_label := "Log length of stay (days)"]
out.label[variable == "meanbp", var_label := "Mean arterial pressure (mmHg)"]
out.label[variable == "hrt",    var_label := "Heart rate (beats/min)"]
out.label[variable == "resp",   var_label := "Respiratory rate (breaths/min)"]
out.label[variable == "temp",   var_label := "Temperature (\u00b0C)"]
out.label[variable == "sod",    var_label := "Serum sodium (mmol/L)"]
out.label[variable == "lwblc",  var_label := "White blood cell count (\u00d710\u00b3/\u00b5L)"]
out.label[variable == "age",    var_label := "Age (years)"]
out.label[variable == "sex",    var_label := "Sex"]

## 2. SUPPORT teaching subset (Dupont 2009), the example of Kim (2018) ------------------
d <- fread("data/support_dupont.csv")
d[, loglos := log(los)]
d[, fate := factor(fate, levels = 0:1, labels = c("Discharged alive", "Died in hospital"))]

varlist.dupont <- list(Outcome = "loglos", Exposure = "map", Base = "fate")
out.dupont <- d[, .SD, .SDcols = unlist(varlist.dupont)]
out.label.dupont <- mk.lev(out.dupont)
out.label.dupont[variable == "loglos", var_label := "Log length of stay (days)"]
out.label.dupont[variable == "map",    var_label := "Mean arterial pressure (mmHg)"]
out.label.dupont[variable == "fate",   var_label := "Hospital outcome"]

## 3. Ontario Survey of Labour and Income Dynamics, 1994 (carData::SLID) ---------------
sl <- data.table(carData::SLID)[!is.na(wages)]

varlist.slid <- list(Outcome = "wages", Exposure = "age", Base = "sex")
out.slid <- sl[, .SD, .SDcols = unlist(varlist.slid)]
out.label.slid <- mk.lev(out.slid)
out.label.slid[variable == "wages", var_label := "Composite hourly wage (CAD)"]
out.label.slid[variable == "age",   var_label := "Age (years)"]
out.label.slid[variable == "sex",   var_label := "Sex"]
