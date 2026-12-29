## Adjusted risks of the vignette "adjusted-effect": three estimators with 100 bootstrap samples (about one minute).
## Run from the directory r/vignettes:   Rscript precompute/adjusted_effect_fit.R
## The vignette reads precomputed/adjusted_effect_fit.rds; the code is the one shown there.
library(SurvX)
d <- subset(survival::rotterdam, nodes > 0)
d$years <- d$dtime / 365.25
d$age10 <- (d$age - 60) / 10
d$hormon <- factor(d$hormon, labels = c("no", "yes"))
d$size <- factor(d$size)

fit <- cox(Event(years, death) ~ hormon + age10 + meno + size + factor(grade) + log(nodes + 1), d)
ps <- hormon ~ age10 + meno + size + factor(grade) + log(nodes + 1)
a <- adjusted_risk(fit, d, "hormon", times = c(5, 10), method = "all", ps_formula = ps, trim = 0.01,
                   B = 100, seed = 1)
a
saveRDS(a, "precomputed/adjusted_effect_fit.rds", compress = "xz")
utils::sessionInfo()
