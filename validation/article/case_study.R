## The case study of the article (absolute risk of progression in MGUS; validation of breast cancer models) as numbers.
##   Rscript validation/article/case_study.R <folder>
## Writes the data (data_*.csv, all digits) and every number of the analysis (case_study_R.csv: quantity, index, value).
## validation/article/case_study.py repeats the calls with the Python package on the same data and compares the numbers.
suppressMessages({ library("survival"); library("SurvX") })
out <- commandArgs(TRUE)[1L]; if (is.na(out)) stop("name the folder of the results"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
num <- list(); keep <- function(name, x) { x <- as.numeric(unlist(x, use.names = FALSE)); num[[length(num) + 1L]] <<- data.frame(quantity = name, index = seq_along(x), value = sprintf("%.17g", x)) }
tab <- function(name, d, cols = names(d)[vapply(d, is.numeric, NA)]) for (k in cols) keep(paste(name, k, sep = ": "), d[[k]])
put <- function(d, f) { i <- vapply(d, is.numeric, NA); d[i] <- lapply(d[i], function(x) sprintf("%.17g", x)); utils::write.csv(d, file.path(out, f), row.names = FALSE, quote = FALSE) }

mgus <- transform(mgus2, years = ifelse(pstat == 1, ptime, futime) / 12, status = ifelse(pstat == 1, 1, 2 * death), age10 = (age - 70) / 10)
mgus <- mgus[complete.cases(mgus[c("age10", "sex", "mspike", "hgb")]), c("years", "status", "age10", "sex", "mspike", "hgb")]
mgus$spike <- factor(mgus$mspike >= 1.5, labels = c("low", "high"))
put(mgus, "data_mgus.csv")
f <- Event(years, status) ~ age10 + sex + mspike + hgb
two <- data.frame(age10 = 0, sex = "F", mspike = c(0.5, 2.5), hgb = 13); at <- c(5, 10, 20)

tab("Aalen-Johansen", summary(aj(Event(years, status) ~ 1, mgus), times = at)@tables[[1L]])
rate <- csc(f, mgus); risk <- fg(f, mgus, cause = 1); direct <- directcif(f, mgus, baseline = "gompertz", estimation = "weighted", cause = 1)
fits <- list("cause-specific Cox" = rate, "Fine-Gray" = risk, "direct Gompertz" = direct)
for (k in names(fits)) tab(paste("effects,", k), estimates(fits[[k]]), c("estimate", "se", "lower", "upper"))
tab("proportional hazards test", ph_test(risk)@table, c("chisq", "p"))
te <- time_effects(risk, seed = 1)
tab("effects over time", as.data.frame(te), c("time", "log_hr", "se")); tab("effects over time, screening", as.data.frame(te, what = "screening"), c("chisq", "p"))
for (k in names(fits)) keep(paste("predicted risk,", k), t(predict(fits[[k]], two, times = at, cause = 1)))
ci <- predict(risk, two, times = at, se = TRUE); keep("predicted risk, Fine-Gray: lower", t(ci$lower)); keep("predicted risk, Fine-Gray: upper", t(ci$upper))

grouped <- csc(Event(years, status) ~ age10 + sex + spike + hgb, mgus)
std <- adjusted_risk(grouped, mgus, treatment = "spike", times = c(10, 20), cause = 1, B = 200, seed = 1, rng = "core")
tab("adjusted risk", as.data.frame(std, what = "risk"), c("risk", "lower", "upper")); tab("adjusted risk, contrast", as.data.frame(std, what = "contrast"))
death <- fg(f, mgus, cause = 2)
total <- predict(risk, mgus, times = c(10, 20)) + predict(death, mgus, times = c(10, 20)); keep("sum of the incidences above 1", colSums(total > 1))
joint <- cif_coherent(progression = risk, death = death, newdata = mgus[which.max(total[, 2L]), ], times = at, seed = 1, rng = "core")
tab("coherent incidences", as.data.frame(joint), c("cif", "coherent", "coherent_lower", "coherent_upper"))

cv <- compare_models(f, mgus, times = 10, cause = 1, folds = 5, seed = 1, rng = "core",
                     models = list(csc = sx_model("csc"), fg = sx_model("fg"), directcif = sx_model("directcif", estimation = "weighted")))
tab("cross-validation", as.data.frame(cv), c("brier_cv", "ipa_cv", "auc_cv", "oe_cv", "ici_cv", "brier_diff_p_cv"))
scan <- model_scan(f, mgus, cause = 1, goal = "prediction", times = c(5, 10), depth = "quick", seed = 1, rng = "core")
tab("model scan", as.data.frame(scan), c("rank", "ibs_cv", "auc_cv"))

code <- function(d) transform(d, lnodes = log(nodes), lpgr = log(pgr + 1), grade3 = as.integer(grade == 3))
v <- c("years", "event", "age", "meno", "size", "grade3", "lnodes", "lpgr", "hormon")
dev <- code(transform(subset(rotterdam, nodes > 0), years = ifelse(recur == 1, rtime, dtime) / 365.25, event = pmax(recur, death), size = as.integer(size)))[v]
val <- code(transform(gbsg, years = rfstime / 365.25, event = status, size = as.integer(cut(size, c(-Inf, 20, 50, Inf)))))[v]
put(dev, "data_development.csv"); put(val, "data_validation.csv")
h <- Event(years, event) ~ age + meno + size + grade3 + lnodes + lpgr + hormon
cox5 <- cox(h, dev); ln5 <- parsurv(h, dev, baseline = "lognormal")
tab("breast cancer, Cox", estimates(cox5), c("estimate", "se")); tab("breast cancer, log-normal", estimates(ln5), c("estimate", "se"))
ext <- assess(list(Cox = cox5, "Log-normal" = ln5), data = val, time = "years", status = "event", times = 5, thresholds = seq(0.2, 0.8, by = 0.01))
tab("external validation", as.data.frame(ext), c("brier", "ipa", "auc", "oe", "ici")); tab("external validation, differences", as.data.frame(ext, what = "differences"), c("difference", "p_holm"))
tab("external validation, decision curve", as.data.frame(ext, what = "decision"), "net_benefit")
tab("value of the covariates", as.data.frame(term_value(cox5, times = 5, seed = 1, rng = "core")), c("aic_diff", "p", "max_coef_change", "brier_cv", "p_holm_brier"))

num <- do.call(rbind, num); utils::write.csv(num, file.path(out, "case_study_R.csv"), row.names = FALSE)
cat(nrow(num), "numbers of", length(unique(num$quantity)), "quantities written with SurvX", as.character(utils::packageVersion("SurvX")), "\n")
