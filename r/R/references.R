# The scientific sources of every method in SurvX, in one place.
# Every printed result ends with a "Methods:" line built from these entries, and sx_references()
# prints the full references of the methods behind a result.

.bib <- list(
  # Kaplan-Meier, Aalen-Johansen, tests, RMST
  banerjee2012 = c("Banerjee et al. (2012)", "Banerjee M, Ding Y, Noone AM (2012). Identifying representative trees from ensembles. Statistics in Medicine 31:1601-1616."),
  farina2026 = c("Farina et al. (2026)", "Farina R, Tchetgen Tchetgen E, Kuchibhotla AK (2026). Doubly robust and efficient calibration of prediction sets for right-censored time-to-event outcomes. Biometrika 113(3):asag036."),
  ezzatabadipour_delino = c("Ezzatabadipour and Delino (submitted)", "Ezzatabadipour H, Delino R (submitted). Doubly robust calibration of lower predictive bounds for a cause-specific event time under competing risks. Submitted to Biometrics."),
  laabs2024 = c("Laabs et al. (2024)", "Laabs BH, Westenberger A, Koenig IR (2024). Identification of representative trees in random forests based on a new tree-based distance measure. Advances in Data Analysis and Classification 18:363-380."),
  breiman2001 = c("Breiman (2001)", "Breiman L (2001). Random forests. Machine Learning 45:5-32."),
  ishwaran2007 = c("Ishwaran (2007)", "Ishwaran H (2007). Variable importance in binary regression trees and forests. Electronic Journal of Statistics 1:519-537."),
  ishwaran2008 = c("Ishwaran et al. (2008)", "Ishwaran H, Kogalur UB, Blackstone EH, Lauer MS (2008). Random survival forests. Annals of Applied Statistics 2:841-860."),
  ishwaran2010 = c("Ishwaran et al. (2010)", "Ishwaran H, Kogalur UB, Gorodeski EZ, Minn AJ, Lauer MS (2010). High-dimensional variable selection for survival data. Journal of the American Statistical Association 105:205-217."),
  ishwaran2014 = c("Ishwaran et al. (2014)", "Ishwaran H, Gerds TA, Kogalur UB, Moore RD, Gange SJ, Lau BM (2014). Random survival forests for competing risks. Biostatistics 15:757-773."),
  ishwaran_lu2019 = c("Ishwaran & Lu (2019)", "Ishwaran H, Lu M (2019). Standard errors and confidence intervals for variable importance in random forest regression, classification, and survival. Statistics in Medicine 38:558-582."),
  geurts2006 = c("Geurts et al. (2006)", "Geurts P, Ernst D, Wehenkel L (2006). Extremely randomized trees. Machine Learning 63:3-42."),
  wright_dankowski2017 = c("Wright et al. (2017)", "Wright MN, Dankowski T, Ziegler A (2017). Unbiased split variable selection for random survival forests using maximally selected rank statistics. Statistics in Medicine 36:1272-1284."),
  schmid2016 = c("Schmid et al. (2016)", "Schmid M, Wright MN, Ziegler A (2016). On the use of Harrell's C for clinical risk prediction via random survival forests. Expert Systems with Applications 63:450-459."),
  hothorn2006 = c("Hothorn et al. (2006)", "Hothorn T, Hornik K, Zeileis A (2006). Unbiased recursive partitioning: a conditional inference framework. Journal of Computational and Graphical Statistics 15:651-674."),
  athey2019 = c("Athey et al. (2019)", "Athey S, Tibshirani J, Wager S (2019). Generalized random forests. Annals of Statistics 47:1148-1178."),
  wager_athey2018 = c("Wager & Athey (2018)", "Wager S, Athey S (2018). Estimation and inference of heterogeneous treatment effects using random forests. Journal of the American Statistical Association 113:1228-1242."),
  athey_wager2019 = c("Athey & Wager (2019)", "Athey S, Wager S (2019). Estimating treatment effects with causal forests: an application. Observational Studies 5:37-51."),
  cui2023 = c("Cui et al. (2023)", "Cui Y, Kosorok MR, Sverdrup E, Wager S, Zhu R (2023). Estimating heterogeneous treatment effects with right-censored data via causal survival forests. Journal of the Royal Statistical Society, Series B 85:179-211."),
  wager2014 = c("Wager et al. (2014)", "Wager S, Hastie T, Efron B (2014). Confidence intervals for random forests: the jackknife and the infinitesimal jackknife. Journal of Machine Learning Research 15:1625-1651."),
  meinshausen2006 = c("Meinshausen (2006)", "Meinshausen N (2006). Quantile regression forests. Journal of Machine Learning Research 7:983-999."),
  friedman2001 = c("Friedman (2001)", "Friedman JH (2001). Greedy function approximation: a gradient boosting machine. Annals of Statistics 29:1189-1232."),
  goldstein2015 = c("Goldstein et al. (2015)", "Goldstein A, Kapelner A, Bleich J, Pitkin E (2015). Peeking inside the black box: visualizing statistical learning with plots of individual conditional expectation. Journal of Computational and Graphical Statistics 24:44-65."),
  strobl2008 = c("Strobl et al. (2008)", "Strobl C, Boulesteix AL, Kneib T, Augustin T, Zeileis A (2008). Conditional variable importance for random forests. BMC Bioinformatics 9:307."),
  lu_ishwaran2018 = c("Lu & Ishwaran (2018)", "Lu M, Ishwaran H (2018). A prediction-based alternative to P values in regression models. Journal of Thoracic and Cardiovascular Surgery 155:1130-1136."),
  jaeger2024 = c("Jaeger et al. (2024)", "Jaeger BC, Welden S, Lenoir K, Speiser JL, Segar MW, Pandey A, Pajewski NM (2024). Accelerated and interpretable oblique random survival forests. Journal of Computational and Graphical Statistics 33:192-207."),
  shi_horvath2006 = c("Shi & Horvath (2006)", "Shi T, Horvath S (2006). Unsupervised learning with random forest predictors. Journal of Computational and Graphical Statistics 15:118-138."),
  hornung2020 = c("Hornung (2020)", "Hornung R (2020). Ordinal forests. Journal of Classification 37:4-17."),
  mogensen_gerds2013 = c("Mogensen & Gerds (2013)", "Mogensen UB, Gerds TA (2013). A random forest approach for competing risks based on pseudo-values. Statistics in Medicine 32:3102-3114."),
  fu_simonoff2017 = c("Fu & Simonoff (2017)", "Fu W, Simonoff JS (2017). Survival trees for left-truncated and right-censored data, with application to time-varying covariate data. Biostatistics 18:352-369."),
  yao2022 = c("Yao et al. (2022)", "Yao W, Frydman H, Larocque D, Simonoff JS (2022). Ensemble methods for survival function estimation with time-varying covariates. Statistical Methods in Medical Research 31:2217-2236."),
  hothorn2004 = c("Hothorn et al. (2004)", "Hothorn T, Lausen B, Benner A, Radespiel-Troger M (2004). Bagging survival trees. Statistics in Medicine 23:77-91."),
  obrien2019 = c("O'Brien & Ishwaran (2019)", "O'Brien R, Ishwaran H (2019). A random forests quantile classifier for class imbalanced data. Pattern Recognition 90:232-249."),
  segal_xiao2011 = c("Segal & Xiao (2011)", "Segal M, Xiao Y (2011). Multivariate random forests. WIREs Data Mining and Knowledge Discovery 1:80-87."),
  tang_ishwaran2017 = c("Tang & Ishwaran (2017)", "Tang F, Ishwaran H (2017). Random forest missing data algorithms. Statistical Analysis and Data Mining 10:363-377."),
  kaplan_meier1958 = c("Kaplan & Meier (1958)", "Kaplan EL, Meier P (1958). Nonparametric estimation from incomplete observations. Journal of the American Statistical Association 53:457-481."),
  greenwood1926 = c("Greenwood (1926)", "Greenwood M (1926). The natural duration of cancer. Reports on Public Health and Medical Subjects 33:1-26. HMSO, London."),
  brookmeyer1982 = c("Brookmeyer & Crowley (1982)", "Brookmeyer R, Crowley J (1982). A confidence interval for the median survival time. Biometrics 38:29-41."),
  aalen_johansen1978 = c("Aalen & Johansen (1978)", "Aalen OO, Johansen S (1978). An empirical transition matrix for non-homogeneous Markov chains based on censored observations. Scandinavian Journal of Statistics 5:141-150."),
  mantel1966 = c("Mantel (1966)", "Mantel N (1966). Evaluation of survival data and two new rank order statistics arising in its consideration. Cancer Chemotherapy Reports 50:163-170."),
  peto1972 = c("Peto & Peto (1972)", "Peto R, Peto J (1972). Asymptotically efficient rank invariant test procedures. Journal of the Royal Statistical Society, Series A 135:185-207."),
  harrington1982 = c("Harrington & Fleming (1982)", "Harrington DP, Fleming TR (1982). A class of rank test procedures for censored survival data. Biometrika 69:553-566."),
  gray1988 = c("Gray (1988)", "Gray RJ (1988). A class of K-sample tests for comparing the cumulative incidence of a competing risk. Annals of Statistics 16:1141-1154."),
  irwin1949 = c("Irwin (1949)", "Irwin JO (1949). The standard error of an estimate of expectation of life, with special reference to expectation of tumourless life in experiments with mice. Journal of Hygiene 47:188-189."),
  royston_parmar2013 = c("Royston & Parmar (2013)", "Royston P, Parmar MKB (2013). Restricted mean survival time: an alternative to the hazard ratio for the design and analysis of randomized trials with a time-to-event outcome. BMC Medical Research Methodology 13:152."),
  # separable effects
  martinussen2020 = c("Martinussen and Stensrud (2020)", "Martinussen T, Stensrud MJ (2020). Estimation of separable direct and indirect effects in continuous time. arXiv:2008.13126."),
  stensrud2020 = c("Stensrud et al. (2020)", "Stensrud MJ, Young JG, Didelez V, Robins JM, Hernan MA (2020). Separable effects for causal inference in the presence of competing events. Journal of the American Statistical Association, doi:10.1080/01621459.2020.1765783."),
  stensrud2021 = c("Stensrud et al. (2021)", "Stensrud MJ, Hernan MA, Tchetgen Tchetgen EJ, Robins JM, Didelez V, Young JG (2021). A generalized theory of separable effects in competing event settings. Lifetime Data Analysis 27:588-631."),
  # sample size and power
  jennison_turnbull2025 = c("Jennison & Turnbull (2025)", "Jennison C, Turnbull BW (2025). Group Sequential and Adaptive Methods for Clinical Trials, 2nd ed. Chapman and Hall/CRC."),
  wassmer_brannath2016 = c("Wassmer & Brannath (2016)", "Wassmer G, Brannath W (2016). Group Sequential and Confirmatory Adaptive Designs in Clinical Trials. Springer Series in Pharmaceutical Statistics. Springer, Cham."),
  bauer_kohne1994 = c("Bauer & Koehne (1994)", "Bauer P, Koehne K (1994). Evaluation of experiments with adaptive interim analyses. Biometrics 50:1029-1041."),
  proschan_hunsberger1995 = c("Proschan & Hunsberger (1995)", "Proschan MA, Hunsberger SA (1995). Designed extension of studies based on conditional power. Biometrics 51:1315-1324."),
  wassmer2006 = c("Wassmer (2006)", "Wassmer G (2006). Planning and analyzing adaptive group sequential survival trials. Biometrical Journal 48:714-729."),
  lehmacher_wassmer1999 = c("Lehmacher & Wassmer (1999)", "Lehmacher W, Wassmer G (1999). Adaptive sample size calculations in group sequential trials. Biometrics 55:1286-1290."),
  mueller_schaefer2001 = c("Mueller & Schaefer (2001)", "Mueller HH, Schaefer H (2001). Adaptive group sequential designs for clinical trials: combining the advantages of adaptive and of classical group sequential approaches. Biometrics 57:886-891."),
  cui_hung_wang1999 = c("Cui, Hung & Wang (1999)", "Cui L, Hung HMJ, Wang S-J (1999). Modification of sample size in group sequential clinical trials. Biometrics 55:853-857."),
  bauer_roehmel1995 = c("Bauer & Roehmel (1995)", "Bauer P, Roehmel J (1995). An adaptive method for establishing a dose-response relationship. Statistics in Medicine 14:1595-1607."),
  brannath_posch_bauer2002 = c("Brannath, Posch & Bauer (2002)", "Brannath W, Posch M, Bauer P (2002). Recursive combination tests. Journal of the American Statistical Association 97:236-244."),
  lan_demets1983 = c("Lan & DeMets (1983)", "Lan KKG, DeMets DL (1983). Discrete sequential boundaries for clinical trials. Biometrika 70:659-663."),
  jennison_turnbull1989 = c("Jennison & Turnbull (1989)", "Jennison C, Turnbull BW (1989). Interim analyses: the repeated confidence interval approach (with discussion). Journal of the Royal Statistical Society B 51:305-361."),
  armitage1957 = c("Armitage (1957)", "Armitage P (1957). Restricted sequential procedures. Biometrika 44:9-26."),
  armitage_mcpherson_rowe1969 = c("Armitage, McPherson and Rowe (1969)", "Armitage P, McPherson CK, Rowe BC (1969). Repeated significance tests on accumulating data. Journal of the Royal Statistical Society A 132:235-244."),
  lan_simon_halperin1982 = c("Lan, Simon and Halperin (1982)", "Lan KKG, Simon R, Halperin M (1982). Stochastically curtailed tests in long-term clinical trials. Sequential Analysis 1:207-219."),
  pocock1977 = c("Pocock (1977)", "Pocock SJ (1977). Group sequential methods in the design and analysis of clinical trials. Biometrika 64:191-199."),
  obrien_fleming1979 = c("O'Brien & Fleming (1979)", "O'Brien PC, Fleming TR (1979). A multiple testing procedure for clinical trials. Biometrics 35:549-556."),
  wang_tsiatis1987 = c("Wang & Tsiatis (1987)", "Wang SK, Tsiatis AA (1987). Approximately optimal one-parameter boundaries for group sequential trials. Biometrics 43:193-199."),
  haybittle1971 = c("Haybittle (1971)", "Haybittle JL (1971). Repeated assessment of results in clinical trials of cancer treatment. British Journal of Radiology 44:793-797."),
  peto1976 = c("Peto et al. (1976)", "Peto R, Pike MC, Armitage P, et al. (1976). Design and analysis of randomized clinical trials requiring prolonged observation of each patient. I. Introduction and design. British Journal of Cancer 34:585-612."),
  hwang1990 = c("Hwang et al. (1990)", "Hwang IK, Shih WJ, De Cani JS (1990). Group sequential designs using a family of type I error probability spending functions. Statistics in Medicine 9:1439-1445."),
  kim_demets1987 = c("Kim & DeMets (1987)", "Kim K, DeMets DL (1987). Design and analysis of group sequential tests based on the type I error spending rate function. Biometrika 74:149-154."),
  schoenfeld1983 = c("Schoenfeld (1983)", "Schoenfeld DA (1983). Sample-size formula for the proportional-hazards regression model. Biometrics 39:499-503."),
  freedman1982 = c("Freedman (1982)", "Freedman LS (1982). Tables of the number of patients required in clinical trials using the logrank test. Statistics in Medicine 1:121-129."),
  abramowitz_stegun1964 = c("Abramowitz & Stegun (1964)", "Abramowitz M, Stegun IA (1964). Handbook of Mathematical Functions with Formulas, Graphs, and Mathematical Tables. National Bureau of Standards, Washington."),
  lakatos1988 = c("Lakatos (1988)", "Lakatos E (1988). Sample sizes based on the log-rank statistic in complex clinical trials. Biometrics 44:229-241."),
  pintilie2002 = c("Pintilie (2002)", "Pintilie M (2002). Dealing with competing risks: testing covariates and calculating sample size. Statistics in Medicine 21:3317-3324."),
  beyersmann2009 = c("Beyersmann et al. (2009)", "Beyersmann J, Latouche A, Buchholz A, Schumacher M (2009). Simulating competing risks data in survival analysis. Statistics in Medicine 28:956-971."),
  morris2019 = c("Morris, White & Crowther (2019)", "Morris TP, White IR, Crowther MJ (2019). Using simulation studies to evaluate statistical methods. Statistics in Medicine 38:2074-2102."),
  steele2014 = c("Steele, Lea & Flood (2014)", "Steele GL, Lea D, Flood CH (2014). Fast splittable pseudorandom number generators. ACM SIGPLAN Notices 49(10):453-472."),
  beyersmann2012 = c("Beyersmann, Allignol & Schumacher (2012)", "Beyersmann J, Allignol A, Schumacher M (2012). Competing Risks and Multistate Models with R. Springer, New York."),
  hsieh_lavori2000 = c("Hsieh and Lavori (2000)", "Hsieh FY, Lavori PW (2000). Sample-size calculations for the Cox proportional hazards regression model with nonbinary covariates. Controlled Clinical Trials 21:552-560."),
  latouche2004 = c("Latouche et al. (2004)", "Latouche A, Porcher R, Chevret S (2004). Sample size formula for proportional hazards modelling of competing risks. Statistics in Medicine 23:3263-3274."),
  # hazards
  nelson1972 = c("Nelson (1972)", "Nelson W (1972). Theory and applications of hazard plotting for censored failure data. Technometrics 14:945-966."),
  aalen1978 = c("Aalen (1978)", "Aalen OO (1978). Nonparametric inference for a family of counting processes. Annals of Statistics 6:701-726."),
  ramlau1983 = c("Ramlau-Hansen (1983)", "Ramlau-Hansen H (1983). Smoothing counting process intensities by means of kernel functions. Annals of Statistics 11:453-466."),
  muller_wang1994 = c("Mueller & Wang (1994)", "Mueller HG, Wang JL (1994). Hazard rate estimation under random censoring with varying kernels and bandwidths. Biometrics 50:61-76."),
  patil1993 = c("Patil (1993)", "Patil PN (1993). On the least squares cross-validation bandwidth in hazard rate estimation. Annals of Statistics 21:1792-1810."),
  hall_marron1991 = c("Hall & Marron (1991)", "Hall P, Marron JS (1991). Local minima in cross-validation functions. Journal of the Royal Statistical Society, Series B 53:245-252."),
  # Cox
  fu2017 = c("Fu et al. (2017)", "Fu Z, Parikh CR, Zhou B (2017). Penalized variable selection in competing risks regression. Lifetime Data Analysis 23:353-376."),
  simon2011 = c("Simon et al. (2011)", "Simon N, Friedman J, Hastie T, Tibshirani R (2011). Regularization paths for Cox's proportional hazards model via coordinate descent. Journal of Statistical Software 39(5):1-13."),
  friedman2010 = c("Friedman et al. (2010)", "Friedman J, Hastie T, Tibshirani R (2010). Regularization paths for generalized linear models via coordinate descent. Journal of Statistical Software 33(1):1-22."),
  breheny2011 = c("Breheny & Huang (2011)", "Breheny P, Huang J (2011). Coordinate descent algorithms for nonconvex penalized regression, with applications to biological feature selection. Annals of Applied Statistics 5:232-253."),
  tibshirani1997 = c("Tibshirani (1997)", "Tibshirani R (1997). The lasso method for variable selection in the Cox model. Statistics in Medicine 16:385-395."),
  zou_hastie2005 = c("Zou & Hastie (2005)", "Zou H, Hastie T (2005). Regularization and variable selection via the elastic net. Journal of the Royal Statistical Society, Series B 67:301-320."),
  zou2006 = c("Zou (2006)", "Zou H (2006). The adaptive lasso and its oracle properties. Journal of the American Statistical Association 101:1418-1429."),
  fan_li2001 = c("Fan & Li (2001)", "Fan J, Li R (2001). Variable selection via nonconcave penalized likelihood and its oracle properties. Journal of the American Statistical Association 96:1348-1360."),
  zhang2010 = c("Zhang (2010)", "Zhang CH (2010). Nearly unbiased variable selection under minimax concave penalty. Annals of Statistics 38:894-942."),
  cox1972 = c("Cox (1972)", "Cox DR (1972). Regression models and life-tables. Journal of the Royal Statistical Society, Series B 34:187-220."),
  kawaguchi2021 = c("Kawaguchi et al. (2021)", "Kawaguchi ES, Shen JI, Suchard MA, Li G (2021). Scalable algorithms for large competing risks data. Journal of Computational and Graphical Statistics 30:685-693."),
  latouche2013 = c("Latouche et al. (2013)", "Latouche A, Allignol A, Beyersmann J, Labopin M, Fine JP (2013). A competing risks analysis should report results on all cause-specific hazards and cumulative incidence functions. Journal of Clinical Epidemiology 66:648-653."),
  mack2026 = c("Mack et al. (2026)", "Mack S, Ditzhaus M, Munko M, Pauly M (2026). Inference for competing risks based on area between curves statistics. arXiv:2601.16368 (preprint)."),
  pepe_mori1993 = c("Pepe & Mori (1993)", "Pepe MS, Mori M (1993). Kaplan-Meier, marginal or conditional probability curves in summarizing competing risks failure time data? Statistics in Medicine 12:737-751."),
  zhou2013 = c("Zhou et al. (2013)", "Zhou B, Fine J, Laird G (2013). Goodness-of-fit test for proportional subdistribution hazards model. Statistics in Medicine 32:3804-3811."),
  li2015 = c("Li et al. (2015)", "Li J, Scheike TH, Zhang MJ (2015). Checking Fine and Gray subdistribution hazards model with cumulative sums of residuals. Lifetime Data Analysis 21:197-218."),
  lin_wei_ying1993 = c("Lin et al. (1993)", "Lin DY, Wei LJ, Ying Z (1993). Checking the Cox model with cumulative sums of martingale-based residuals. Biometrika 80:557-572."),
  lin1997 = c("Lin (1997)", "Lin DY (1997). Non-parametric inference for cumulative incidence functions in competing risks studies. Statistics in Medicine 16:901-910."),
  beyersmann2013 = c("Beyersmann et al. (2013)", "Beyersmann J, Di Termini S, Pauly M (2013). Weak convergence of the wild bootstrap for the Aalen-Johansen estimator of the cumulative incidence function of a competing risk. Scandinavian Journal of Statistics 40:387-402."),
  dobler2017 = c("Dobler et al. (2017)", "Dobler D, Beyersmann J, Pauly M (2017). Non-strange weird resampling for complex survival data. Biometrika 104:699-711."),
  vanhouwelingen2007 = c("van Houwelingen (2007)", "van Houwelingen HC (2007). Dynamic prediction by landmarking in event history analysis. Scandinavian Journal of Statistics 34:70-85."),
  putter_spitoni2018 = c("Putter & Spitoni (2018)", "Putter H, Spitoni C (2018). Non-parametric estimation of transition probabilities in non-Markov multi-state models: the landmark Aalen-Johansen estimator. Statistical Methods in Medical Research 27:2081-2092."),
  scheike_zhang_gerds2008 = c("Scheike, Zhang & Gerds (2008)", "Scheike TH, Zhang MJ, Gerds TA (2008). Predicting cumulative incidence probability by direct binomial regression. Biometrika 95:205-220."),
  tanaka_scheike2026 = c("Tanaka & Scheike (2026)", "Tanaka S, Scheike TH (2026). Estimating effects on cumulative incidence probabilities by direct polytomous regression and polytomous log-odds product. Biometrics 82(3):ujag160."),
  scheike_zhang2011 = c("Scheike & Zhang (2011)", "Scheike TH, Zhang MJ (2011). Analyzing competing risk data using the R timereg package. Journal of Statistical Software 38(2):1-15."),
  vakulenko2022 = c("Vakulenko-Lagun et al. (2022)", "Vakulenko-Lagun B, Qian J, Chiou SH, Wang N, Betensky RA (2022). Nonparametric estimation of the survival distribution under covariate-induced dependent truncation. Biometrics 78:1390-1401."),
  wang_ying_xu2024 = c("Wang, Ying & Xu (2024)", "Wang Y, Ying A, Xu R (2024). Doubly robust estimation under covariate-induced dependent left truncation. Biometrika 111:789-808."),
  austin_fine2017 = c("Austin & Fine (2017)", "Austin PC, Fine JP (2017). Practical recommendations for reporting Fine-Gray model analyses for competing risk data. Statistics in Medicine 36:4391-4400."),
  marubini1995 = c("Marubini & Valsecchi (1995)", "Marubini E, Valsecchi MG (1995). Analysing Survival Data from Clinical Trials and Observational Studies. Wiley, Chichester."),
  pintilie2006 = c("Pintilie (2006)", "Pintilie M (2006). Competing Risks: A Practical Perspective. Wiley, Chichester."),
  putter2007 = c("Putter et al. (2007)", "Putter H, Fiocco M, Geskus RB (2007). Tutorial in biostatistics: competing risks and multi-state models. Statistics in Medicine 26:2389-2430."),
  andersen2012 = c("Andersen et al. (2012)", "Andersen PK, Geskus RB, de Witte T, Putter H (2012). Competing risks in epidemiology: possibilities and pitfalls. International Journal of Epidemiology 41:861-870."),
  stone1974 = c("Stone (1974)", "Stone M (1974). Cross-validatory choice and assessment of statistical predictions. Journal of the Royal Statistical Society, Series B 36:111-147."),
  breslow1972 = c("Breslow (1972)", "Breslow NE (1972). Discussion of the paper by D. R. Cox. Journal of the Royal Statistical Society, Series B 34:216-217."),
  breslow1974 = c("Breslow (1974)", "Breslow NE (1974). Covariance analysis of censored survival data. Biometrics 30:89-99."),
  andersen_gill1982 = c("Andersen & Gill (1982)", "Andersen PK, Gill RD (1982). Cox's regression model for counting processes: a large sample study. Annals of Statistics 10:1100-1120."),
  lin_wei1989 = c("Lin & Wei (1989)", "Lin DY, Wei LJ (1989). The robust inference for the Cox proportional hazards model. Journal of the American Statistical Association 84:1074-1078."),
  efron1977 = c("Efron (1977)", "Efron B (1977). The efficiency of Cox's likelihood function for censored data. Journal of the American Statistical Association 72:557-565."),
  # competing risks
  prentice1978 = c("Prentice et al. (1978)", "Prentice RL, Kalbfleisch JD, Peterson AV, Flournoy N, Farewell VT, Breslow NE (1978). The analysis of failure times in the presence of competing risks. Biometrics 34:541-554."),
  benichou1990 = c("Benichou & Gail (1990)", "Benichou J, Gail MH (1990). Estimates of absolute cause-specific risk in cohort studies. Biometrics 46:813-826."),
  austin_multiple2022 = c("Austin et al. (2022)", "Austin PC, Putter H, Lee DS, Steyerberg EW (2022). Estimation of the absolute risk of cardiovascular disease and other events: issues with the use of multiple Fine-Gray subdistribution hazard models. Circulation: Cardiovascular Quality and Outcomes 15:e008368."),
  zarantonello1971 = c("Zarantonello (1971)", "Zarantonello EH (1971). Projections on convex sets in Hilbert space and spectral theory. In: Contributions to Nonlinear Functional Analysis, Academic Press, 237-424."),
  fang_santos2019 = c("Fang & Santos (2019)", "Fang Z, Santos A (2019). Inference on directionally differentiable functions. Review of Economic Studies 86:377-412."),
  hong_li2018 = c("Hong & Li (2018)", "Hong H, Li J (2018). The numerical delta method. Journal of Econometrics 206:379-394."),
  fine_gray1999 = c("Fine & Gray (1999)", "Fine JP, Gray RJ (1999). A proportional hazards model for the subdistribution of a competing risk. Journal of the American Statistical Association 94:496-509."),
  jeong_fine2006 = c("Jeong & Fine (2006)", "Jeong JH, Fine J (2006). Direct parametric inference for the cumulative incidence function. Journal of the Royal Statistical Society, Series C 55:187-200."),
  jeong_fine2007 = c("Jeong & Fine (2007)", "Jeong JH, Fine JP (2007). Parametric regression on cumulative incidence function. Biostatistics 8:184-196."),
  dabrowska1988 = c("Dabrowska & Doksum (1988)", "Dabrowska DM, Doksum KA (1988). Estimation and testing in a two-sample generalized odds-rate model. Journal of the American Statistical Association 83:744-749."),
  liu2019 = c("Liu et al. (2019)", "Liu Y, Tang L, Costantino JP, Chang C-CH (2019). Landmark proportional subdistribution hazards models for dynamic prediction of cumulative incidence functions. arXiv:1904.09002 (preprint)."),
  zhang2011 = c("Zhang et al. (2011)", "Zhang X, Zhang MJ, Fine J (2011). A proportional hazards regression model for the subdistribution with right censored and left truncated competing risks data. Statistics in Medicine 30:1933-1951."),
  bellach2020 = c("Bellach et al. (2020)", "Bellach A, Kosorok MR, Gilbert PB, Fine JP (2020). General regression model for the subdistribution of a competing risk under left-truncation and right-censoring. Biometrika 107:949-964."),
  geskus2011 = c("Geskus (2011)", "Geskus RB (2011). Cause-specific cumulative incidence estimation and the Fine and Gray model under both left truncation and right censoring. Biometrics 67:39-49."),
  lambert2017 = c("Lambert et al. (2017)", "Lambert PC, Wilkes SR, Crowther MJ (2017). Flexible parametric modelling of the cause-specific cumulative incidence function. Statistics in Medicine 36:1429-1446."),
  mozumder2018 = c("Mozumder et al. (2018)", "Mozumder SI, Rutherford MJ, Lambert PC (2018). Direct likelihood inference on the cause-specific cumulative incidence function: a flexible parametric regression modelling approach. Statistics in Medicine 37:82-97."),
  shi2013 = c("Shi, Cheng & Jeong (2013)", "Shi H, Cheng Y, Jeong JH (2013). Constrained parametric model for simultaneous inference of two cumulative incidence functions. Biometrical Journal 55:82-96."),
  cheng2009 = c("Cheng (2009)", "Cheng Y (2009). Modeling cumulative incidences of dementia and dementia-free death using a novel three-parameter logistic function. International Journal of Biostatistics 5(1), Article 29."),
  haile2016 = c("Haile et al. (2016)", "Haile SR, Jeong JH, Chen X, Cheng Y (2016). A 3-parameter Gompertz distribution for survival data with competing risks, with an application to breast cancer data. Journal of Applied Statistics 43:2239-2253."),
  larson1985 = c("Larson & Dinse (1985)", "Larson MG, Dinse GE (1985). A mixture model for the regression analysis of competing risks data. Journal of the Royal Statistical Society, Series C 34:201-211."),
  hinchliffe2013 = c("Hinchliffe & Lambert (2013)", "Hinchliffe SR, Lambert PC (2013). Flexible parametric modelling of cause-specific hazards to estimate cumulative incidence functions. BMC Medical Research Methodology 13:13."),
  # parametric models
  kalbfleisch2002 = c("Kalbfleisch & Prentice (2002)", "Kalbfleisch JD, Prentice RL (2002). The Statistical Analysis of Failure Time Data, 2nd ed. Wiley, Hoboken."),
  lawless2003 = c("Lawless (2003)", "Lawless JF (2003). Statistical Models and Methods for Lifetime Data, 2nd ed. Wiley, Hoboken."),
  klein2003 = c("Klein & Moeschberger (2003)", "Klein JP, Moeschberger ML (2003). Survival Analysis: Techniques for Censored and Truncated Data, 2nd ed. Springer, New York."),
  royston_parmar2002 = c("Royston & Parmar (2002)", "Royston P, Parmar MKB (2002). Flexible parametric proportional-hazards and proportional-odds models for censored survival data, with application to prognostic modelling and estimation of treatment effects. Statistics in Medicine 21:2175-2197."),
  friedman1982 = c("Friedman (1982)", "Friedman M (1982). Piecewise exponential models for survival data with covariates. Annals of Statistics 10:101-113."),
  prentice1974 = c("Prentice (1974)", "Prentice RL (1974). A log gamma model and its maximum likelihood estimation. Biometrika 61:539-544."),
  # model_guide()
  latimer2011 = c("Latimer (2011)", "Latimer NR (2011, last updated 2013). NICE DSU Technical Support Document 14: Survival analysis for economic evaluations alongside clinical trials - extrapolation with patient-level data. Report by the Decision Support Unit, University of Sheffield."),
  latimer2013 = c("Latimer (2013)", "Latimer NR (2013). Survival analysis for economic evaluations alongside clinical trials - extrapolation with patient-level data: inconsistencies, limitations, and a practical guide. Medical Decision Making 33:743-754."),
  rutherford2020 = c("Rutherford et al. (2020)", "Rutherford MJ, Lambert PC, Sweeting MJ, Pennington B, Crowther MJ, Abrams KR, Latimer NR (2020). NICE DSU Technical Support Document 21: Flexible methods for survival analysis. Report by the Decision Support Unit, University of Sheffield."),
  austin2016 = c("Austin et al. (2016)", "Austin PC, Lee DS, Fine JP (2016). Introduction to the analysis of survival data in the presence of competing risks. Circulation 133:601-609."),
  berk2013 = c("Berk et al. (2013)", "Berk R, Brown L, Buja A, Zhang K, Zhao L (2013). Valid post-selection inference. Annals of Statistics 41:802-837."),
  cox2008 = c("Cox (2008)", "Cox C (2008). The generalized F distribution: an umbrella for parametric survival analysis. Statistics in Medicine 27:4301-4312."),
  burnham2004 = c("Burnham and Anderson (2004)", "Burnham KP, Anderson DR (2004). Multimodel inference: understanding AIC and BIC in model selection. Sociological Methods and Research 33:261-304."),
  cox2007 = c("Cox et al. (2007)", "Cox C, Chu H, Schneider MF, Munoz A (2007). Parametric survival analysis and taxonomy of hazard functions for the generalized gamma distribution. Statistics in Medicine 26:4352-4374."),
  # cure models
  boag1949 = c("Boag (1949)", "Boag JW (1949). Maximum likelihood estimates of the proportion of patients cured by cancer therapy. Journal of the Royal Statistical Society, Series B 11:15-44."),
  berkson1952 = c("Berkson & Gage (1952)", "Berkson J, Gage RP (1952). Survival curve for cancer patients following treatment. Journal of the American Statistical Association 47:501-515."),
  farewell1982 = c("Farewell (1982)", "Farewell VT (1982). The use of mixture models for the analysis of survival data with long-term survivors. Biometrics 38:1041-1046."),
  yakovlev1996 = c("Yakovlev & Tsodikov (1996)", "Yakovlev AY, Tsodikov AD (1996). Stochastic Models of Tumor Latency and Their Biostatistical Applications. World Scientific, Singapore."),
  chen1999 = c("Chen, Ibrahim & Sinha (1999)", "Chen MH, Ibrahim JG, Sinha D (1999). A new Bayesian model for survival data with a surviving fraction. Journal of the American Statistical Association 94:909-919."),
  lambert2007 = c("Lambert et al. (2007)", "Lambert PC, Thompson JR, Weston CL, Dickman PW (2007). Estimating and modeling the cure fraction in population-based cancer survival analysis. Biostatistics 8:576-594."),
  maller1996 = c("Maller & Zhou (1996)", "Maller RA, Zhou X (1996). Survival Analysis with Long-Term Survivors. Wiley, Chichester."),
  amico2018 = c("Amico & Van Keilegom (2018)", "Amico M, Van Keilegom I (2018). Cure models in survival analysis. Annual Review of Statistics and Its Application 5:311-342."),
  # diagnostics
  cox_snell1968 = c("Cox & Snell (1968)", "Cox DR, Snell EJ (1968). A general definition of residuals. Journal of the Royal Statistical Society, Series B 30:248-275."),
  schoenfeld1982 = c("Schoenfeld (1982)", "Schoenfeld D (1982). Partial residuals for the proportional hazards regression model. Biometrika 69:239-241."),
  therneau1990 = c("Therneau et al. (1990)", "Therneau TM, Grambsch PM, Fleming TR (1990). Martingale-based residuals for survival models. Biometrika 77:147-160."),
  grambsch1994 = c("Grambsch & Therneau (1994)", "Grambsch PM, Therneau TM (1994). Proportional hazards tests and diagnostics based on weighted residuals. Biometrika 81:515-526."),
  cain_lange1984 = c("Cain & Lange (1984)", "Cain KC, Lange NT (1984). Approximate case influence for the proportional hazards regression model with censored data. Biometrics 40:493-499."),
  reid_crepeau1985 = c("Reid & Crepeau (1985)", "Reid N, Crepeau H (1985). Influence functions for proportional hazards regression. Biometrika 72:1-9."),
  therneau2000 = c("Therneau & Grambsch (2000)", "Therneau TM, Grambsch PM (2000). Modeling Survival Data: Extending the Cox Model. Springer, New York."),
  collett2015 = c("Collett (2015)", "Collett D (2015). Modelling Survival Data in Medical Research, 3rd ed. Chapman and Hall/CRC, Boca Raton."),
  # prediction performance
  graf1999 = c("Graf et al. (1999)", "Graf E, Schmoor C, Sauerbrei W, Schumacher M (1999). Assessment and comparison of prognostic classification schemes for survival data. Statistics in Medicine 18:2529-2545."),
  gerds2006 = c("Gerds & Schumacher (2006)", "Gerds TA, Schumacher M (2006). Consistent estimation of the expected Brier score in general survival models with right-censored event times. Biometrical Journal 48:1029-1040."),
  efron1983 = c("Efron (1983)", "Efron B (1983). Estimating the error rate of a prediction rule: improvement on cross-validation. Journal of the American Statistical Association 78:316-331."),
  harrell1996 = c("Harrell et al. (1996)", "Harrell FE, Lee KL, Mark DB (1996). Multivariable prognostic models: issues in developing models, evaluating assumptions and adequacy, and measuring and reducing errors. Statistics in Medicine 15:361-387."),
  gerds2007 = c("Gerds & Schumacher (2007)", "Gerds TA, Schumacher M (2007). Efron-type measures of prediction error for survival analysis. Biometrics 63:1283-1287."),
  steyerberg2004 = c("Steyerberg et al. (2004)", "Steyerberg EW, Borsboom GJJM, van Houwelingen HC, Eijkemans MJC, Habbema JDF (2004). Validation and updating of predictive logistic regression models: a study on sample size and shrinkage. Statistics in Medicine 23:2567-2586."),
  kattan2018 = c("Kattan & Gerds (2018)", "Kattan MW, Gerds TA (2018). The index of prediction accuracy: an intuitive measure useful for evaluating risk prediction models. Diagnostic and Prognostic Research 2:7."),
  blanche2013 = c("Blanche et al. (2013)", "Blanche P, Dartigues JF, Jacqmin-Gadda H (2013). Estimating and comparing time-dependent areas under receiver operating characteristic curves for censored event times with competing risks. Statistics in Medicine 32:5381-5397."),
  gerds2014 = c("Gerds et al. (2014)", "Gerds TA, Andersen PK, Kattan MW (2014). Calibration plots for risk prediction models in the presence of competing risks. Statistics in Medicine 33:3191-3203."),
  hastie2009 = c("Hastie et al. (2009)", "Hastie T, Tibshirani R, Friedman J (2009). The Elements of Statistical Learning, 2nd ed. Springer, New York, Section 7.10."),
  # general inference
  akaike1974 = c("Akaike (1974)", "Akaike H (1974). A new look at the statistical model identification. IEEE Transactions on Automatic Control 19:716-723."),
  burnham2002 = c("Burnham & Anderson (2002)", "Burnham KP, Anderson DR (2002). Model Selection and Multimodel Inference: A Practical Information-Theoretic Approach, 2nd ed. Springer, New York."),
  schwarz1978 = c("Schwarz (1978)", "Schwarz G (1978). Estimating the dimension of a model. Annals of Statistics 6:461-464."),
  wilks1938 = c("Wilks (1938)", "Wilks SS (1938). The large-sample distribution of the likelihood ratio for testing composite hypotheses. Annals of Mathematical Statistics 9:60-62."),
  hothorn2008 = c("Hothorn et al. (2008)", "Hothorn T, Bretz F, Westfall P (2008). Simultaneous inference in general parametric models. Biometrical Journal 50:346-363."),
  andersen2013 = c("Andersen (2013)", "Andersen PK (2013). Decomposition of number of life years lost according to causes of death. Statistics in Medicine 32:5278-5285."),
  conner_trinquart2021 = c("Conner & Trinquart (2021)", "Conner SC, Trinquart L (2021). Estimation and modeling of the restricted mean time lost in the presence of competing risks. Statistics in Medicine 40:2177-2196."),
  sheather1991 = c("Sheather & Jones (1991)", "Sheather SJ, Jones MC (1991). A reliable data-based bandwidth selection method for kernel density estimation. Journal of the Royal Statistical Society, Series B 53:683-690."),
  andersen2003 = c("Andersen, Klein & Rosthoj (2003)", "Andersen PK, Klein JP, Rosthoj S (2003). Generalised linear models for correlated pseudo-observations, with applications to multi-state models. Biometrika 90:15-27."),
  klein_andersen2005 = c("Klein & Andersen (2005)", "Klein JP, Andersen PK (2005). Regression modeling of competing risks data based on pseudovalues of the cumulative incidence function. Biometrics 61:223-229."),
  andersen_perme2010 = c("Andersen & Perme (2010)", "Andersen PK, Perme MP (2010). Pseudo-observations in survival analysis. Statistical Methods in Medical Research 19:71-99."),
  overgaard2017 = c("Overgaard, Parner & Pedersen (2017)", "Overgaard M, Parner ET, Pedersen J (2017). Asymptotic theory of generalized estimating equations based on jack-knife pseudo-observations. Annals of Statistics 45:1988-2015."),
  overgaard2018 = c("Overgaard, Parner & Pedersen (2018)", "Overgaard M, Parner ET, Pedersen J (2018). Estimating the variance in a pseudo-observation scheme with competing risks. Scandinavian Journal of Statistics 45:923-940."),
  sachs_gabriel2022 = c("Sachs & Gabriel (2022)", "Sachs MC, Gabriel EE (2022). Event history regression with pseudo-observations: computational approaches and an implementation in R. Journal of Statistical Software 102(9)."),
  liang_zeger1986 = c("Liang & Zeger (1986)", "Liang KY, Zeger SL (1986). Longitudinal data analysis using generalized linear models. Biometrika 73:13-22."),
  jackson2016 = c("Jackson (2016)", "Jackson CH (2016). flexsurv: a platform for parametric survival modeling in R. Journal of Statistical Software 70(8):1-33."),
  white1982 = c("White (1982)", "White H (1982). Maximum likelihood estimation of misspecified models. Econometrica 50:1-25."),
  wald1943 = c("Wald (1943)", "Wald A (1943). Tests of statistical hypotheses concerning several parameters when the number of observations is large. Transactions of the American Mathematical Society 54:426-482."),
  casella2002 = c("Casella & Berger (2002)", "Casella G, Berger RL (2002). Statistical Inference, 2nd ed. Duxbury, Pacific Grove, Section 5.5 (delta method)."),
  andersen1993 = c("Andersen et al. (1993)", "Andersen PK, Borgan O, Gill RD, Keiding N (1993). Statistical Models Based on Counting Processes. Springer, New York."),
  efron1993 = c("Efron & Tibshirani (1993)", "Efron B, Tibshirani RJ (1993). An Introduction to the Bootstrap. Chapman and Hall, New York."),
  levenberg1944 = c("Levenberg (1944)", "Levenberg K (1944). A method for the solution of certain non-linear problems in least squares. Quarterly of Applied Mathematics 2:164-168."),
  marquardt1963 = c("Marquardt (1963)", "Marquardt DW (1963). An algorithm for least-squares estimation of nonlinear parameters. Journal of the Society for Industrial and Applied Mathematics 11:431-441."),
  # time-varying effects
  holm1979 = c("Holm (1979)", "Holm S (1979). A simple sequentially rejective multiple test procedure. Scandinavian Journal of Statistics 6:65-70."),
  hess1994 = c("Hess (1994)", "Hess KR (1994). Assessing time-by-covariate interactions in proportional hazards regression models using cubic spline functions. Statistics in Medicine 13:1045-1062."),
  gray1992 = c("Gray (1992)", "Gray RJ (1992). Flexible methods for analyzing survival data using splines, with applications to breast cancer prognosis. Journal of the American Statistical Association 87:942-951."),
  robins1986 = c("Robins (1986)", "Robins J (1986). A new approach to causal inference in mortality studies with a sustained exposure period: application to control of the healthy worker survivor effect. Mathematical Modelling 7:1393-1512."),
  cole_hernan2004 = c("Cole & Hernan (2004)", "Cole SR, Hernan MA (2004). Adjusted survival curves with inverse probability weights. Computer Methods and Programs in Biomedicine 75:45-49."),
  neumann2016 = c("Neumann & Billionnet (2016)", "Neumann A, Billionnet C (2016). Covariate adjustment of cumulative incidence functions for competing risks data using inverse probability of treatment weighting. Computer Methods and Programs in Biomedicine 129:63-70."),
  li_morgan_zaslavsky2018 = c("Li, Morgan & Zaslavsky (2018)", "Li F, Morgan KL, Zaslavsky AM (2018). Balancing covariates via propensity score weighting. Journal of the American Statistical Association 113:390-400."),
  li_greene2013 = c("Li & Greene (2013)", "Li L, Greene T (2013). A weighting analogue to pair matching in propensity score analysis. The International Journal of Biostatistics 9:215-234."),
  li_li2019 = c("Li & Li (2019)", "Li F, Li F (2019). Propensity score weighting for causal inference with multiple treatments. The Annals of Applied Statistics 13:2389-2415."),
  yoshida2017 = c("Yoshida et al. (2017)", "Yoshida K, Hernandez-Diaz S, Solomon DH, Jackson JW, Gagne JJ, Glynn RJ, Franklin JM (2017). Matching weights to simultaneously compare three treatment groups: comparison to three-way matching. Epidemiology 28:387-395."),
  mao_li_greene2019 = c("Mao, Li & Greene (2019)", "Mao H, Li L, Greene T (2019). Propensity score weighting analysis and treatment effect discovery. Statistical Methods in Medical Research 28:2439-2454."),
  cheng_li2022 = c("Cheng et al. (2022)", "Cheng C, Li F, Thomas LE, Li F (2022). Addressing extreme propensity scores in estimating counterfactual survival functions via the overlap weights. American Journal of Epidemiology 191:1140-1151."),
  zeng2023 = c("Zeng et al. (2023)", "Zeng S, Li F, Hu L, Li F (2023). Propensity score weighting analysis of survival outcomes using pseudo-observations. Statistica Sinica 33:2161-2184."),
  chernozhukov2018 = c("Chernozhukov et al. (2018)", "Chernozhukov V, Chetverikov D, Demirer M, Duflo E, Hansen C, Newey W, Robins J (2018). Double/debiased machine learning for treatment and structural parameters. The Econometrics Journal 21:C1-C68."),
  ho2011 = c("Ho et al. (2011)", "Ho DE, Imai K, King G, Stuart EA (2011). MatchIt: nonparametric preprocessing for parametric causal inference. Journal of Statistical Software 42(8):1-28."),
  austin_stuart2015 = c("Austin & Stuart (2015)", "Austin PC, Stuart EA (2015). Moving towards best practice when using inverse probability of treatment weighting (IPTW) using the propensity score to estimate causal treatment effects in observational studies. Statistics in Medicine 34:3661-3679."),
  hernan_robins2020 = c("Hernan & Robins (2020)", "Hernan MA, Robins JM (2020). Causal Inference: What If. Chapman and Hall/CRC, Boca Raton."),
  ozenne2020 = c("Ozenne et al. (2020)", "Ozenne BMH, Scheike TH, Staerk L, Gerds TA (2020). On the estimation of average treatment effects with right-censored time to event outcome and competing risks. Biometrical Journal 62:751-763."),
  bang_robins2005 = c("Bang & Robins (2005)", "Bang H, Robins JM (2005). Doubly robust estimation in missing data and causal inference models. Biometrics 61:962-972."),
  tsiatis2006 = c("Tsiatis (2006)", "Tsiatis AA (2006). Semiparametric Theory and Missing Data. Springer, New York."),
  bai2013 = c("Bai et al. (2013)", "Bai X, Tsiatis AA, O'Brien SM (2013). Doubly-robust estimators of treatment-specific survival distributions in observational studies with stratified sampling. Biometrics 69:830-839."),
  gerds_kattan2021 = c("Gerds & Kattan (2021)", "Gerds TA, Kattan MW (2021). Medical Risk Prediction Models: With Ties to Machine Learning. Chapman and Hall/CRC, Boca Raton."),
  scheike_sun2010 = c("Scheike et al. (2010)", "Scheike TH, Sun Y, Zhang MJ, Jensen TK (2010). A semiparametric random effects model for multivariate competing risks data. Biometrika 97:133-145."),
  lin_ying1994 = c("Lin & Ying (1994)", "Lin DY, Ying Z (1994). Semiparametric analysis of the additive risk model. Biometrika 81:61-71."),
  katsahian2006 = c("Katsahian et al. (2006)", "Katsahian S, Resche-Rigon M, Chevret S, Porcher R (2006). Analysing multicentre competing risks data with a mixed proportional hazards model for the subdistribution. Statistics in Medicine 25:4267-4278."),
  clayton1978 = c("Clayton (1978)", "Clayton DG (1978). A model for association in bivariate life tables and its application in epidemiological studies of familial tendency in chronic disease incidence. Biometrika 65:141-151."),
  klein1992 = c("Klein (1992)", "Klein JP (1992). Semiparametric estimation of random effects using the Cox model based on the EM algorithm. Biometrics 48:795-806."),
  nielsen1992 = c("Nielsen et al. (1992)", "Nielsen GG, Gill RD, Andersen PK, Sorensen TIA (1992). A counting process approach to maximum likelihood estimation in frailty models. Scandinavian Journal of Statistics 19:25-43."),
  murphy_vdv2000 = c("Murphy & van der Vaart (2000)", "Murphy SA, van der Vaart AW (2000). On profile likelihood. Journal of the American Statistical Association 95:449-465."),
  volinsky_raftery2000 = c("Volinsky & Raftery (2000)", "Volinsky CT, Raftery AE (2000). Bayesian information criterion for censored survival models. Biometrics 56:256-262."),
  self_liang1987 = c("Self & Liang (1987)", "Self SG, Liang KY (1987). Asymptotic properties of maximum likelihood estimators and likelihood ratio tests under nonstandard conditions. Journal of the American Statistical Association 82:605-610."),
  duchateau2008 = c("Duchateau & Janssen (2008)", "Duchateau L, Janssen P (2008). The Frailty Model. Springer, New York."),
  zhou2011 = c("Zhou et al. (2011)", "Zhou B, Latouche A, Rocha V, Fine J (2011). Competing risks regression for stratified data. Biometrics 67(2):661-670."),
  balan_putter2020 = c("Balan & Putter (2020)", "Balan TA, Putter H (2020). A tutorial on frailty models. Statistical Methods in Medical Research 29(11):3424-3454."),
  balan_putter2019 = c("Balan & Putter (2019)", "Balan TA, Putter H (2019). frailtyEM: an R package for estimating semiparametric shared frailty models. Journal of Statistical Software 90(7):1-29."),
  turnbull1976 = c("Turnbull (1976)", "Turnbull BW (1976). The empirical distribution function with arbitrarily grouped, censored and truncated data. Journal of the Royal Statistical Society, Series B 38:290-295."),
  peto1973 = c("Peto (1973)", "Peto R (1973). Experimental survival curves for interval-censored data. Applied Statistics 22:86-91."),
  gentleman_geyer1994 = c("Gentleman & Geyer (1994)", "Gentleman R, Geyer CJ (1994). Maximum likelihood for interval censored data: consistency and computation. Biometrika 81:618-623."),
  groeneboom_wellner1992 = c("Groeneboom & Wellner (1992)", "Groeneboom P, Wellner JA (1992). Information Bounds and Nonparametric Maximum Likelihood Estimation. Birkhauser, Basel."),
  jongbloed1998 = c("Jongbloed (1998)", "Jongbloed G (1998). The iterative convex minorant algorithm for nonparametric estimation. Journal of Computational and Graphical Statistics 7:310-321."),
  wellner_zhan1997 = c("Wellner & Zhan (1997)", "Wellner JA, Zhan Y (1997). A hybrid algorithm for computation of the nonparametric maximum likelihood estimator from censored data. Journal of the American Statistical Association 92:945-959."),
  finkelstein1986 = c("Finkelstein (1986)", "Finkelstein DM (1986). A proportional hazards model for interval-censored failure time data. Biometrics 42:845-854."),
  fay_shaw2010 = c("Fay & Shaw (2010)", "Fay MP, Shaw PA (2010). Exact and asymptotic weighted logrank tests for interval censored data: the interval R package. Journal of Statistical Software 36(2):1-34."),
  zeng_mao_lin2016 = c("Zeng, Mao & Lin (2016)", "Zeng D, Mao L, Lin DY (2016). Maximum likelihood estimation for semiparametric transformation models with interval-censored data. Biometrika 103:253-271."),
  mao_lin_zeng2017 = c("Mao, Lin & Zeng (2017)", "Mao L, Lin DY, Zeng D (2017). Semiparametric regression analysis of interval-censored competing risks data. Biometrics 73:857-865."),
  lindsey_ryan1998 = c("Lindsey & Ryan (1998)", "Lindsey JC, Ryan LM (1998). Tutorial in biostatistics: methods for interval-censored data. Statistics in Medicine 17:219-238."),
  sun2006 = c("Sun (2006)", "Sun J (2006). The Statistical Analysis of Interval-censored Failure Time Data. Springer, New York."),
  hudgens2001 = c("Hudgens et al. (2001)", "Hudgens MG, Satten GA, Longini IM (2001). Nonparametric maximum likelihood estimation for competing risks survival data subject to interval censoring and truncation. Biometrics 57:74-80."),
  buchholz2011 = c("Buchholz & Sauerbrei (2011)", "Buchholz A, Sauerbrei W (2011). Comparison of procedures to assess non-linear and time-varying effects in multivariable models for survival data. Biometrical Journal 53:308-331."),
  # further performance measures
  harrell1982 = c("Harrell et al. (1982)", "Harrell FE, Califf RM, Pryor DB, Lee KL, Rosati RA (1982). Evaluating the yield of medical tests. JAMA 247:2543-2546."),
  uno2011 = c("Uno et al. (2011)", "Uno H, Cai T, Pencina MJ, D'Agostino RB, Wei LJ (2011). On the C-statistics for evaluating overall adequacy of risk prediction procedures with censored survival data. Statistics in Medicine 30:1105-1117."),
  wolbers2014 = c("Wolbers et al. (2014)", "Wolbers M, Blanche P, Koller MT, Witteman JCM, Gerds TA (2014). Concordance for prognostic models with competing risks. Biostatistics 15:526-539."),
  wolbers2009 = c("Wolbers et al. (2009)", "Wolbers M, Koller MT, Witteman JCM, Steyerberg EW (2009). Prognostic models with competing risks: methods and application to coronary risk prediction. Epidemiology 20:555-561."),
  blanche2019 = c("Blanche et al. (2019)", "Blanche P, Kattan MW, Gerds TA (2019). The c-index is not proper for the evaluation of t-year predicted risks. Biostatistics 20:347-357."),
  therneau_concordance = c("Therneau & Atkinson (2024)", "Therneau T, Atkinson E (2024). Concordance. Vignette of the R package survival."),
  austin2020 = c("Austin et al. (2020)", "Austin PC, Harrell FE, van Klaveren D (2020). Graphical calibration curves and the integrated calibration index (ICI) for survival models. Statistics in Medicine 39:2714-2742."),
  vickers2006 = c("Vickers & Elkin (2006)", "Vickers AJ, Elkin EB (2006). Decision curve analysis: a novel method for evaluating prediction models. Medical Decision Making 26:565-574."),
  vickers2008 = c("Vickers et al. (2008)", "Vickers AJ, Cronin AM, Elkin EB, Gonen M (2008). Extensions to decision curve analysis, a novel method for evaluating diagnostic tests, prediction models and molecular markers. BMC Medical Informatics and Decision Making 8:53."),
  heagerty2000 = c("Heagerty et al. (2000)", "Heagerty PJ, Lumley T, Pepe MS (2000). Time-dependent ROC curves for censored survival data and a diagnostic marker. Biometrics 56:337-344."),
  akritas1994 = c("Akritas (1994)", "Akritas MG (1994). Nearest neighbor estimation of a bivariate distribution under random censoring. Annals of Statistics 22:1299-1327."),
  uno2007 = c("Uno et al. (2007)", "Uno H, Cai T, Tian L, Wei LJ (2007). Evaluating prediction rules for t-year survivors with censored regression models. Journal of the American Statistical Association 102:527-537."),
  zheng2008 = c("Zheng et al. (2008)", "Zheng Y, Cai T, Pepe MS, Levy WC (2008). Time-dependent predictive values of prognostic biomarkers with failure time outcome. Journal of the American Statistical Association 103:362-368."),
  delong1988 = c("DeLong et al. (1988)", "DeLong ER, DeLong DM, Clarke-Pearson DL (1988). Comparing the areas under two or more correlated receiver operating characteristic curves: a nonparametric approach. Biometrics 44:837-845."),
  fluss2005 = c("Fluss et al. (2005)", "Fluss R, Faraggi D, Reiser B (2005). Estimation of the Youden index and its associated cutoff point. Biometrical Journal 47:458-472."),
  perkins2006 = c("Perkins & Schisterman (2006)", "Perkins NJ, Schisterman EF (2006). The inconsistency of optimal cutpoints obtained using two criteria based on the receiver operating characteristic curve. American Journal of Epidemiology 163:670-675."),
  lopezraton2014 = c("Lopez-Raton et al. (2014)", "Lopez-Raton M, Rodriguez-Alvarez MX, Cadarso-Suarez C, Gude-Sampedro F (2014). OptimalCutpoints: an R package for selecting optimal cutpoints in diagnostic tests. Journal of Statistical Software 61(8)."),
  metz1998 = c("Metz et al. (1998)", "Metz CE, Herman BA, Shen JH (1998). Maximum likelihood estimation of receiver operating characteristic (ROC) curves from continuously-distributed data. Statistics in Medicine 17:1033-1053."),
  zou1997 = c("Zou et al. (1997)", "Zou KH, Hall WJ, Shapiro DE (1997). Smooth non-parametric receiver operating characteristic (ROC) curves for continuous diagnostic tests. Statistics in Medicine 16:2143-2156."),
  mcclish1989 = c("McClish (1989)", "McClish DK (1989). Analyzing a portion of the ROC curve. Medical Decision Making 9:190-195."),
  venkatraman1996 = c("Venkatraman & Begg (1996)", "Venkatraman ES, Begg CB (1996). A distribution-free procedure for comparing receiver operating characteristic curves from a paired experiment. Biometrika 83:835-848."),
  venkatraman2000 = c("Venkatraman (2000)", "Venkatraman ES (2000). A permutation test to compare receiver operating characteristic curves. Biometrics 56:1134-1138."),
  hand_till2001 = c("Hand & Till (2001)", "Hand DJ, Till RJ (2001). A simple generalisation of the area under the ROC curve for multiple class classification problems. Machine Learning 45:171-186."),
  hanley1982 = c("Hanley & McNeil (1982)", "Hanley JA, McNeil BJ (1982). The meaning and use of the area under a receiver operating characteristic (ROC) curve. Radiology 143:29-36."),
  obuchowski1997 = c("Obuchowski & McClish (1997)", "Obuchowski NA, McClish DK (1997). Sample size determination for diagnostic accuracy studies involving binormal ROC curve indices. Statistics in Medicine 16:1529-1542."),
  altman1994 = c("Altman et al. (1994)", "Altman DG, Lausen B, Sauerbrei W, Schumacher M (1994). Dangers of using \"optimal\" cutpoints in the evaluation of prognostic factors. Journal of the National Cancer Institute 86:829-835."),
  thiele2021 = c("Thiele & Hirschfeld (2021)", "Thiele C, Hirschfeld G (2021). cutpointr: improved estimation and validation of optimal cutpoints in R. Journal of Statistical Software 98(11):1-27."),
  chambless2006 = c("Chambless & Diao (2006)", "Chambless LE, Diao G (2006). Estimation of time-dependent area under the ROC curve for long-term risk prediction. Statistics in Medicine 25:3474-3486."),
  li2018 = c("Li et al. (2018)", "Li L, Greene T, Hu B (2018). A simple method to estimate the time-dependent receiver operating characteristic curve and the area under the curve with right censored data. Statistical Methods in Medical Research 27:2264-2278."),
  pepe2003 = c("Pepe (2003)", "Pepe MS (2003). The Statistical Evaluation of Medical Tests for Classification and Prediction. Oxford University Press."),
  alonzo_pepe2002 = c("Alonzo & Pepe (2002)", "Alonzo TA, Pepe MS (2002). Distribution-free ROC analysis using binary regression techniques. Biostatistics 3:421-432."),
  janes_pepe2009 = c("Janes & Pepe (2009)", "Janes H, Pepe MS (2009). Adjusting for covariate effects on classification accuracy using the covariate-adjusted receiver operating characteristic curve. Biometrika 96:371-382."),
  song_zhou2008 = c("Song & Zhou (2008)", "Song X, Zhou XH (2008). A semiparametric approach for the covariate specific ROC curve with survival outcome. Statistica Sinica 18:947-965."),
  youden1950 = c("Youden (1950)", "Youden WJ (1950). Index for rating diagnostic tests. Cancer 3:32-35."),
  saha2010 = c("Saha & Heagerty (2010)", "Saha P, Heagerty PJ (2010). Time-dependent predictive accuracy in the presence of competing risks. Biometrics 66:999-1011."),
  cai_sun2003 = c("Cai & Sun (2003)", "Cai Z, Sun Y (2003). Local linear estimation for time-dependent coefficients in Cox's regression models. Scandinavian Journal of Statistics 30:93-111."),
  cai2003 = c("Cai et al. (2003)", "Cai T, Pepe MS, Lumley T, Zheng Y, Jenny NS (2003). The sensitivity and specificity of markers for event times. UW Biostatistics Working Paper Series, Paper 188."),
  heagerty2005 = c("Heagerty & Zheng (2005)", "Heagerty PJ, Zheng Y (2005). Survival model predictive accuracy and ROC curves. Biometrics 61:92-105."),
  # sources named in the core for single steps (estimators, weights, numerical methods)
  cox1975 = c("Cox (1975)", "Cox DR (1975). Partial likelihood. Biometrika 62:269-276."),
  lee_wei_amato1992 = c("Lee, Wei & Amato (1992)", "Lee EW, Wei LJ, Amato DA (1992). Cox-type regression analysis for large numbers of small groups of correlated failure time observations. In Klein JP, Goel PK (eds), Survival Analysis: State of the Art, pp. 237-247. Kluwer, Dordrecht."),
  tsiatis1981 = c("Tsiatis (1981)", "Tsiatis AA (1981). A large sample study of Cox's regression model. Annals of Statistics 9:93-108."),
  heinze2001 = c("Heinze & Schemper (2001)", "Heinze G, Schemper M (2001). A solution to the problem of monotone likelihood in Cox regression. Biometrics 57:114-119."),
  bie1987 = c("Bie, Borgan & Liestol (1987)", "Bie O, Borgan O, Liestol K (1987). Confidence intervals and confidence bands for the cumulative hazard rate function and their small sample properties. Scandinavian Journal of Statistics 14:221-233."),
  cheng1998 = c("Cheng, Fine & Wei (1998)", "Cheng SC, Fine JP, Wei LJ (1998). Prediction of cumulative incidence function under the proportional hazards model. Biometrics 54:219-228."),
  hougaard2000 = c("Hougaard (2000)", "Hougaard P (2000). Analysis of Multivariate Survival Data. Springer, New York."),
  robins2000 = c("Robins, Hernan & Brumback (2000)", "Robins JM, Hernan MA, Brumback B (2000). Marginal structural models and causal inference in epidemiology. Epidemiology 11:550-560."),
  cole_hernan2008 = c("Cole & Hernan (2008)", "Cole SR, Hernan MA (2008). Constructing inverse probability weights for marginal structural models. American Journal of Epidemiology 168:656-664."),
  xie_liu2005 = c("Xie & Liu (2005)", "Xie J, Liu C (2005). Adjusted Kaplan-Meier estimator and log-rank test with inverse probability of treatment weighting for survival data. Statistics in Medicine 24:3089-3110."),
  austin2009 = c("Austin (2009)", "Austin PC (2009). Balance diagnostics for comparing the distribution of baseline covariates between treatment groups in propensity-score matched samples. Statistics in Medicine 28:3083-3107."),
  kish1965 = c("Kish (1965)", "Kish L (1965). Survey Sampling. Wiley, New York."),
  kish1992 = c("Kish (1992)", "Kish L (1992). Weighting for unequal Pi. Journal of Official Statistics 8:183-200."),
  agresti2013 = c("Agresti (2013)", "Agresti A (2013). Categorical Data Analysis, 3rd ed. Wiley, Hoboken."),
  efron1979 = c("Efron (1979)", "Efron B (1979). Bootstrap methods: another look at the jackknife. Annals of Statistics 7:1-26."),
  hyndman_fan1996 = c("Hyndman & Fan (1996)", "Hyndman RJ, Fan Y (1996). Sample quantiles in statistical packages. The American Statistician 50:361-365."),
  gerds2013 = c("Gerds et al. (2013)", "Gerds TA, Kattan MW, Schumacher M, Yu C (2013). Estimating a time-dependent concordance index for survival prediction models with covariate dependent censoring. Statistics in Medicine 32:2173-2184."),
  schoop2011 = c("Schoop et al. (2011)", "Schoop R, Beyersmann J, Schumacher M, Binder H (2011). Quantifying the predictive accuracy of time-to-event models in the presence of competing risks. Biometrical Journal 53:88-112."),
  ozenne2017 = c("Ozenne et al. (2017)", "Ozenne B, Sorensen AL, Scheike T, Torp-Pedersen C, Gerds TA (2017). riskRegression: predicting the risk of an event using Cox regression models. The R Journal 9:440-460."),
  amdahl2022 = c("Amdahl (2022)", "Amdahl J (2022). flexsurvcure: Flexible Parametric Cure Models. R package."),
  more1978 = c("More (1978)", "More JJ (1978). The Levenberg-Marquardt algorithm: implementation and theory. In Watson GA (ed), Numerical Analysis, Lecture Notes in Mathematics 630:105-116. Springer, Berlin."),
  nocedal2006 = c("Nocedal & Wright (2006)", "Nocedal J, Wright SJ (2006). Numerical Optimization, 2nd ed. Springer, New York."),
  griewank2008 = c("Griewank & Walther (2008)", "Griewank A, Walther A (2008). Evaluating Derivatives: Principles and Techniques of Algorithmic Differentiation, 2nd ed. SIAM, Philadelphia."),
  maechler2012 = c("Maechler (2012)", "Maechler M (2012). Accurately computing log(1 - exp(-|a|)). Vignette of the R package Rmpfr."),
  golub2013 = c("Golub & Van Loan (2013)", "Golub GH, Van Loan CF (2013). Matrix Computations, 4th ed. Johns Hopkins University Press, Baltimore."),
  higham2002 = c("Higham (2002)", "Higham NJ (2002). Accuracy and Stability of Numerical Algorithms, 2nd ed. SIAM, Philadelphia."),
  davison1997 = c("Davison & Hinkley (1997)", "Davison AC, Hinkley DV (1997). Bootstrap Methods and Their Application. Cambridge University Press, Cambridge."),
  genz_bretz2009 = c("Genz & Bretz (2009)", "Genz A, Bretz F (2009). Computation of Multivariate Normal and t Probabilities. Springer, Berlin."),
  press2007 = c("Press et al. (2007)", "Press WH, Teukolsky SA, Vetterling WT, Flannery BP (2007). Numerical Recipes: The Art of Scientific Computing, 3rd ed. Cambridge University Press, Cambridge."),
  acklam2003 = c("Acklam (2003)", "Acklam PJ (2003). An algorithm for computing the inverse normal cumulative distribution function. Technical note (web), not peer reviewed."),
  deboor1978 = c("de Boor (1978)", "de Boor C (1978). A Practical Guide to Splines. Springer, New York."),
  mccullagh1989 = c("McCullagh & Nelder (1989)", "McCullagh P, Nelder JA (1989). Generalized Linear Models, 2nd ed. Chapman and Hall, London."),
  kennedy1980 = c("Kennedy & Gentle (1980)", "Kennedy WJ, Gentle JE (1980). Statistical Computing. Marcel Dekker, New York.")
)

# what each key is used for, by topic; values are character vectors of keys
.topics <- list(
  km = c("kaplan_meier1958", "greenwood1926", "brookmeyer1982", "mantel1966", "peto1972", "harrington1982", "klein2003", "lin1997", "dobler2017"),
  aj = c("aalen_johansen1978", "kalbfleisch2002", "marubini1995", "pintilie2006", "andersen1993", "gray1988", "putter2007", "pepe_mori1993", "lin1997", "beyersmann2013", "dobler2017"),
  logrank_test = c("mantel1966", "peto1972", "harrington1982", "klein2003"),
  gray_test = c("gray1988"),
  area_test = c("mack2026", "dobler2017", "aalen_johansen1978", "andersen1993"),
  pepe_mori_test = c("pepe_mori1993", "pintilie2006", "aalen_johansen1978", "kaplan_meier1958"),
  fixed_time_test = c("klein2003", "kaplan_meier1958", "greenwood1926", "aalen_johansen1978"),
  rmst = c("irwin1949", "royston_parmar2013", "klein2003"),
  rmtl = c("andersen2013", "conner_trinquart2021", "hothorn2008", "aalen_johansen1978", "andersen1993", "kalbfleisch2002", "genz_bretz2009", "davison1997", "higham2002"),
  rmtl_test = c("andersen2013", "conner_trinquart2021", "hothorn2008", "aalen_johansen1978", "andersen1993", "kalbfleisch2002", "genz_bretz2009", "davison1997", "higham2002"),
  hazard_np = c("nelson1972", "aalen1978", "ramlau1983", "muller_wang1994", "patil1993", "hall_marron1991", "klein2003"),
  cox = c("cox1972", "breslow1974", "breslow1972", "efron1977", "andersen_gill1982", "lin_wei1989", "kalbfleisch2002",
          "therneau1990", "grambsch1994", "therneau2000", "wilks1938", "akaike1974", "cox1975", "heinze2001", "lee_wei_amato1992"),
  fg = c("fine_gray1999", "zhou2011", "geskus2011", "zhang2011", "bellach2020", "white1982", "lin_wei1989", "efron1993", "kawaguchi2021", "latouche2013", "austin_fine2017",
         "scheike_zhang_gerds2008", "scheike_zhang2011", "vakulenko2022", "wang_ying_xu2024", "lee_wei_amato1992", "tsiatis1981"),
  cif_coherent = c("zarantonello1971", "fang_santos2019", "hong_li2018", "zhang2011", "fine_gray1999", "lin_wei_ying1993", "austin_multiple2022"),
  fg_path = c("fine_gray1999", "fu2017", "kawaguchi2021", "simon2011", "friedman2010", "breheny2011", "tibshirani1997", "zou_hastie2005", "zou2006", "fan_li2001", "zhang2010"),
  landmark = c("vanhouwelingen2007", "putter_spitoni2018", "aalen_johansen1978", "andersen1993", "putter2007", "liu2019", "geskus2011", "zhang2011", "fine_gray1999", "lin_wei1989"),
  pseudo_glm = c("andersen2003", "klein_andersen2005", "andersen_perme2010", "overgaard2017", "overgaard2018", "liang_zeger1986", "aalen_johansen1978", "sachs_gabriel2022", "mccullagh1989"),
  cifreg_binom = c("scheike_zhang_gerds2008", "scheike_zhang2011", "tanaka_scheike2026", "breslow1974", "lin_wei1989", "white1982", "wald1943", "casella2002", "tsiatis1981"),
  csc = c("prentice1978", "cox1972", "breslow1974", "efron1977", "benichou1990", "kalbfleisch2002", "andersen_gill1982", "lin_wei1989",
          "latouche2013", "andersen2012", "hinchliffe2013", "lawless2003", "cox1975", "lee_wei_amato1992", "cheng1998"),
  parsurv = c("lindsey_ryan1998", "sun2006", "kalbfleisch2002", "lawless2003", "klein2003", "royston_parmar2002", "friedman1982", "prentice1974",
              "cox2007", "lin_wei1989", "jackson2016", "collett2015", "casella2002", "akaike1974", "schwarz1978", "levenberg1944", "marquardt1963", "more1978", "press2007", "acklam2003"),
  directcif = c("hudgens2001", "jeong_fine2006", "jeong_fine2007", "conner_trinquart2021", "dabrowska1988", "casella2002", "akaike1974",
                "levenberg1944", "marquardt1963", "fine_gray1999", "geskus2011", "lambert2017", "mozumder2018", "shi2013",
                "larson1985", "kalbfleisch2002", "more1978", "nocedal2006", "griewank2008", "maechler2012", "klein2003",
                "lin_wei1989", "therneau2000", "white1982", "zhang2011", "bellach2020", "scheike_zhang2011", "breslow1974",
                "vakulenko2022"),
  cure = c("boag1949", "berkson1952", "farewell1982", "yakovlev1996", "chen1999", "lambert2007", "maller1996", "amico2018", "lin_wei1989",
           "kalbfleisch2002", "casella2002", "amdahl2022"),
  residuals = c("cox_snell1968", "schoenfeld1982", "therneau1990", "grambsch1994", "cain_lange1984", "reid_crepeau1985", "therneau2000", "zhang2011", "fine_gray1999"),
  link_test = c("jeong_fine2007", "klein2003", "lin_wei1989"),
  cum_resid_test = c("li2015", "lin_wei_ying1993", "lin_wei1989", "jeong_fine2007", "fine_gray1999"),
  ph_test = c("grambsch1994", "therneau2000", "schoenfeld1982", "zhou2013", "fine_gray1999", "zhang2011", "bellach2020", "scheike_zhang_gerds2008"),
  frailty = c("clayton1978", "klein1992", "nielsen1992", "murphy_vdv2000", "self_liang1987", "duchateau2008", "balan_putter2019", "therneau2000",
              "katsahian2006", "fine_gray1999", "hougaard2000"),
  turnbull = c("turnbull1976", "peto1973", "gentleman_geyer1994", "groeneboom_wellner1992", "jongbloed1998", "wellner_zhan1997", "finkelstein1986", "fay_shaw2010",
               "efron1993", "sun2006", "hyndman_fan1996"),
  Interval = c("turnbull1976", "lindsey_ryan1998", "sun2006"),
  adjusted_risk = c("robins1986", "hernan_robins2020", "cole_hernan2004", "neumann2016", "austin_stuart2015", "ozenne2020", "bang_robins2005",
                   "tsiatis2006", "bai2013", "efron1993", "robins2000", "cole_hernan2008", "xie_liu2005", "austin2009", "kish1965", "kish1992", "agresti2013", "efron1979", "hyndman_fan1996",
                   "li_morgan_zaslavsky2018", "li_greene2013", "li_li2019", "yoshida2017", "mao_li_greene2019", "cheng_li2022", "zeng2023", "chernozhukov2018", "ho2011", "lee_wei_amato1992"),
  time_effects = c("grambsch1994", "therneau2000", "zhou2013", "holm1979", "hess1994", "gray1992", "akaike1974", "schwarz1978",
                   "buchholz2011", "fine_gray1999", "geskus2011", "lin_wei1989", "efron1993", "deboor1978"),
  dist_plot = c("klein2003", "collett2015", "nelson1972", "cox_snell1968", "bie1987"),
  hazard_plot = c("nelson1972", "ramlau1983", "muller_wang1994", "klein2003", "bie1987"),
  brier_score = c("graf1999", "gerds2006", "kattan2018", "blanche2013", "schoop2011", "gerds2013"),
  risk_input = c("gerds_kattan2021"),
  assess_unregister = c("gerds_kattan2021"),
  assess_registered = c("gerds_kattan2021"),
  assess_register = c("gerds_kattan2021"),
  assess = c("liang_zeger1986", "lin_wei1989", "efron1993", "austin2020", "austin2016", "graf1999", "gerds2006", "kattan2018", "blanche2013", "gerds2014", "blanche2019", "vickers2006", "vickers2008", "gerds_kattan2021", "vanhouwelingen2007", "uno2011", "hastie2009", "gerds2007", "efron1983", "harrell1996", "schoop2011", "gerds2013", "holm1979", "collett2015", "heagerty2000", "delong1988", "steyerberg2004", "agresti2013"),
  auc_t = c("blanche2013"),
  rforest = c("breiman2001", "ishwaran2007", "ishwaran2008", "ishwaran2010", "ishwaran2014", "ishwaran_lu2019", "geurts2006", "wright_dankowski2017", "schmid2016", "hothorn2006", "athey2019", "wager2014", "meinshausen2006", "friedman2001", "goldstein2015", "strobl2008", "lu_ishwaran2018", "jaeger2024", "shi_horvath2006", "hornung2020", "obrien2019", "segal_xiao2011", "tang_ishwaran2017", "harrell1982", "graf1999", "gerds2006", "mogensen_gerds2013", "fu_simonoff2017", "yao2022", "hothorn2004"),
  model_guide = c("latimer2011", "latimer2013", "rutherford2020", "austin2016", "austin_fine2017", "latouche2013", "andersen2012", "cox2007", "burnham2004", "berk2013", "prentice1974", "royston_parmar2002", "jeong_fine2006", "jeong_fine2007", "shi2013", "holm1979", "scheike_zhang_gerds2008", "tanaka_scheike2026", "austin_multiple2022"),
  methods_used = character(0),   # bookkeeping of the settings of a fit: no method, no source
  term_value = c("self_liang1987", "volinsky_raftery2000", "akaike1974", "schwarz1978", "wilks1938", "holm1979", "hastie2009", "efron1979", "davison1997", "balan_putter2020", "burnham2002"),
  predictive_bound = c("farina2026", "ezzatabadipour_delino", "fine_gray1999", "kaplan_meier1958"),
  representative_tree = c("banerjee2012", "laabs2024", "ishwaran2008", "ishwaran2014", "breiman2001"),
  forest_tree = c("breiman2001", "ishwaran2008", "ishwaran2014"),
  average_effect = c("athey_wager2019", "cui2023"),
  causal_forest = c("athey2019", "wager_athey2018", "athey_wager2019", "cui2023", "breiman2001"),
  roc_curve = c("blanche2013", "heagerty2000", "akritas1994", "uno2007", "zheng2008", "heagerty2005", "saha2010", "grambsch1994", "cai_sun2003", "cai2003",
                "delong1988", "youden1950", "gerds2006", "perkins2006", "lopezraton2014", "fluss2005", "mcclish1989", "metz1998", "zou1997", "efron1993", "hastie2009", "efron1983",
                "venkatraman1996", "altman1994", "thiele2021", "chambless2006", "li2018"),
  roc_compare = c("delong1988", "venkatraman1996", "venkatraman2000"),
  roc_multiclass = c("hand_till2001", "efron1993"),
  roc_power = c("hanley1982", "obuchowski1997"),
  roc_reg = c("pepe2003", "alonzo_pepe2002", "janes_pepe2009", "song_zhou2008", "cox1972", "breslow1974", "efron1993"),
  calibration = c("gerds2014", "aalen_johansen1978", "austin2020", "efron1993", "liang_zeger1986", "lin_wei1989", "hyndman_fan1996", "andersen2003", "sheather1991"),
  compare_models = c("stone1974", "graf1999", "gerds2006", "kattan2018", "blanche2013", "gerds2014", "austin2020", "hastie2009", "gerds2007",
                     "akaike1974", "blanche2019", "schoop2011", "ozenne2017", "hornung2020", "holm1979", "collett2015", "heagerty2000"),
  sx_model = c("hastie2009", "gerds2007"),
  model_scan = c("graf1999", "gerds2006", "kattan2018", "blanche2013", "heagerty2005", "gerds2014", "austin2020", "hastie2009", "akaike1974",
                 "burnham2002", "putter2007", "latouche2013", "schoop2011", "collett2015", "heagerty2000"),
  cindex = c("liang_zeger1986", "lin_wei1989", "harrell1982", "uno2011", "wolbers2009", "wolbers2014", "therneau_concordance", "blanche2019"),
  decision_curve = c("vickers2006", "vickers2008", "aalen_johansen1978"),
  anova = c("wilks1938", "cox1972"),
  tt_effect = c("therneau2000", "cox1972", "wald1943"),
  cif_plot = c("aalen_johansen1978", "benichou1990", "efron1993", "casella2002", "cheng1998"),
  cif_data = c("aalen_johansen1978", "benichou1990", "efron1993", "casella2002", "cheng1998"),
  estimates = c("wald1943", "casella2002", "white1982"),
  predict = c("breslow1974", "benichou1990", "casella2002", "kalbfleisch2002", "cheng1998", "collett2015", "jeong_fine2007",
              "conner_trinquart2021"),
  adaptive_design = c("wassmer_brannath2016", "bauer_kohne1994", "bauer_roehmel1995", "proschan_hunsberger1995", "lehmacher_wassmer1999"),
  cond_error = c("wassmer_brannath2016", "proschan_hunsberger1995", "lehmacher_wassmer1999"),
  adaptive_crp = c("wassmer_brannath2016", "mueller_schaefer2001", "jennison_turnbull2025"),
  adaptive_analysis = c("wassmer_brannath2016", "cui_hung_wang1999", "proschan_hunsberger1995"),
  cp_futility = c("wassmer_brannath2016", "lan_simon_halperin1982"),
  adaptive_inference = c("wassmer_brannath2016", "brannath_posch_bauer2002", "lehmacher_wassmer1999"),
  adaptive_logrank = c("wassmer_brannath2016", "wassmer2006", "lehmacher_wassmer1999"),
  cond_power = c("jennison_turnbull2025", "lan_simon_halperin1982", "schoenfeld1983"),
  curtail_bounds = c("jennison_turnbull2025", "lan_simon_halperin1982", "schoenfeld1983"),
  gs_rci = c("jennison_turnbull2025", "jennison_turnbull1989"),
  gs_derived = c("jennison_turnbull2025", "jennison_turnbull1989"),
  monitor_plot = c("jennison_turnbull2025", "jennison_turnbull1989"),
  expand_scenarios = c("morris2019"),
  sim_study = c("morris2019"),
  sim_trial = c("lakatos1988", "beyersmann2009"),
  sim_look = c("lakatos1988", "beyersmann2009"),
  simulate = c("beyersmann2009"),
  sim_covariates = c("beyersmann2009", "beyersmann2012", "robins2000"),
  sim_describe = c("lin_ying1994", "breslow1974", "scheike_sun2010", "katsahian2006", "morris2019", "steele2014", "beyersmann2009", "beyersmann2012", "therneau2000", "mozumder2018", "jeong_fine2007", "shi2013", "larson1985", "royston_parmar2002", "andersen1993", "clayton1978", "balan_putter2020", "farewell1982", "chen1999", "zeng_mao_lin2016", "stensrud2020", "stensrud2021", "martinussen2020", "robins2000", "blanche2013", "wolbers2014", "gerds2006", "schoop2011", "kattan2018", "gerds2014", "austin2020", "vickers2006", "steyerberg2004"),
  sim_censoring = c("beyersmann2009", "beyersmann2012", "andersen1993", "clayton1978", "balan_putter2020"),
  sim_surv = c("lin_ying1994", "breslow1974", "scheike_sun2010", "katsahian2006", "beyersmann2009", "beyersmann2012", "therneau2000", "mozumder2018", "fine_gray1999", "jeong_fine2006", "jeong_fine2007", "shi2013", "larson1985", "kalbfleisch2002", "royston_parmar2002", "friedman1982", "jackson2016", "andersen1993", "klein2003", "clayton1978", "hougaard2000", "duchateau2008", "balan_putter2020", "boag1949", "berkson1952", "farewell1982", "yakovlev1996", "chen1999", "lambert2007", "zeng_mao_lin2016", "mao_lin_zeng2017", "stensrud2020", "stensrud2021", "martinussen2020", "robins2000", "blanche2013", "wolbers2014", "gerds2006", "schoop2011", "kattan2018", "gerds2014", "austin2020", "vickers2006", "steyerberg2004"),
  adaptive_plot = c("wassmer_brannath2016", "brannath_posch_bauer2002"),
  gs_monitor = c("jennison_turnbull2025", "armitage1957", "armitage_mcpherson_rowe1969", "lan_demets1983"),
  gs_design = c("jennison_turnbull2025", "lan_demets1983", "hwang1990", "kim_demets1987", "pocock1977", "obrien_fleming1979", "wang_tsiatis1987", "haybittle1971", "peto1976", "schoenfeld1983", "pintilie2002"),
  sample_size_surv = c("schoenfeld1983", "freedman1982", "lakatos1988", "pintilie2002", "latouche2004", "hsieh_lavori2000", "beyersmann2009",
                       "beyersmann2012", "fine_gray1999", "mantel1966", "cox1972", "efron1977", "gray1988", "klein2003",
                       "royston_parmar2013", "royston_parmar2002"),
  power_surv = c("schoenfeld1983", "freedman1982", "lakatos1988", "pintilie2002", "latouche2004", "hsieh_lavori2000", "beyersmann2009",
                       "beyersmann2012", "fine_gray1999", "mantel1966", "cox1972", "efron1977", "gray1988", "klein2003",
                       "royston_parmar2013", "royston_parmar2002"),
  separable_effects = c("stensrud2020", "stensrud2021", "robins2000", "efron1993"),
  Event = c("klein2003", "geskus2011")
)

# keys behind one fitted object: the method itself and the options that were used
.method_keys <- function(x) {
  if (inherits(x, "DecisionCurve")) return(.topics$decision_curve)
  if (inherits(x, "SurvXConcordance")) return(.topics$cindex)
  if (S7::S7_inherits(x, SurvXFGPath))
    return(c("fine_gray1999", "fu2017", "friedman2010", if (!is.null(x@entry)) "geskus2011" else "kawaguchi2021",
             switch(x@penalty, lasso = "tibshirani1997", ridge = "friedman2010", enet = "zou_hastie2005", alasso = "zou2006",
                    scad = c("fan_li2001", "breheny2011"), mcp = c("zhang2010", "breheny2011")), if (x@select == "cv") "simon2011"))
  if (S7::S7_inherits(x, SurvXSim)) return(.topics$sim_surv)
  if (S7::S7_inherits(x, SurvXSimDescription)) return(names(.bib)[vapply(.bib, `[[`, "", 2L) %in% x@references])
  if (S7::S7_inherits(x, SurvXCoherentCIF)) return(.topics$cif_coherent)
  if (S7::S7_inherits(x, SurvXPredictiveBound)) return(.topics$predictive_bound)
  if (S7::S7_inherits(x, SurvXTermValue)) return(.topics$term_value)
  if (S7::S7_inherits(x, SurvXModelGuide)) return(.topics$model_guide)
  if (S7::S7_inherits(x, SurvXForest)) return(.topics$rforest)
  if (S7::S7_inherits(x, SurvXCausalForest)) return(.topics$causal_forest)
  if (S7::S7_inherits(x, CoxFit))
    return(c("cox1972", if (x@ties == "efron") "efron1977" else "breslow1974", "breslow1974", .design_keys(x),
             if (is.null(x@entry) && is.null(x@strata) && is.null(x@tt) && is.null(x@weights) && is.null(x@offset)) "harrell1982"))
  if (S7::S7_inherits(x, LandmarkSuperCSCFit)) return(c("liu2019", "vanhouwelingen2007", "cox1972", "breslow1974", "efron1977", "lin_wei1989", "andersen_gill1982"))
  if (S7::S7_inherits(x, LandmarkSuperBinFit)) return(c("vanhouwelingen2007", "scheike_zhang_gerds2008", "scheike_zhang2011", "breslow1974", "lin_wei1989"))
  if (S7::S7_inherits(x, LandmarkSuperFit)) return(c("liu2019", "vanhouwelingen2007", "fine_gray1999", "geskus2011", "zhang2011", "lin_wei1989"))
  if (S7::S7_inherits(x, FineGrayFit))
    return(c("fine_gray1999", if (!is.null(x@entry)) c("geskus2011", "andersen_gill1982"),
             if (identical(x@variance, "robust")) (if (is.null(x@entry)) "white1982" else "lin_wei1989"),
             if (identical(x@variance, "bootstrap")) "efron1993", if (!is.null(x@cens_z)) c("scheike_zhang_gerds2008", "scheike_zhang2011", "breslow1974"),
             if (!is.null(x@trunc_z)) c("vakulenko2022", "wang_ying_xu2024")))
  if (S7::S7_inherits(x, PseudoGLMFit))
    return(c("andersen2003", "klein_andersen2005", "overgaard2017", "liang_zeger1986", "aalen_johansen1978"))
  if (S7::S7_inherits(x, BinRegJointFit))
    return(c("tanaka_scheike2026", "scheike_zhang_gerds2008", "breslow1974", "lin_wei1989", if (!is.null(x@cens_z)) "cox1972", "white1982", if (!is.null(x@constancy)) "wald1943"))
  if (S7::S7_inherits(x, BinRegFit))
    return(c("scheike_zhang_gerds2008", "scheike_zhang2011", "breslow1974", "lin_wei1989", if (!is.null(x@cens_z)) "cox1972", "white1982"))
  if (S7::S7_inherits(x, CSCFit))
    return(c("prentice1978", "cox1972", if (x@ties == "efron") "efron1977", "breslow1974", "benichou1990", .design_keys(x)))
  if (S7::S7_inherits(x, CureFit))
    return(c(if (x@mixture) c("boag1949", "berkson1952", "farewell1982") else c("yakovlev1996", "chen1999"), "lambert2007",
             "kalbfleisch2002", if (x@dist == "rp") "royston_parmar2002", if (x@dist == "pwexp") "friedman1982",
             if (x@dist == "gengamma") c("prentice1974", "cox2007"), if (!is.null(x@entry)) "klein2003", if (isTRUE(x@robust)) "lin_wei1989", "casella2002"))
  if (S7::S7_inherits(x, ParSurvFit) || S7::S7_inherits(x, ParCSCFit)) {
    d <- unique(x@dist)
    k <- c(if (S7::S7_inherits(x, ParCSCFit)) c("prentice1978", "hinchliffe2013"), "kalbfleisch2002", "lawless2003",
           if (any(d == "rp")) "royston_parmar2002", if (any(d == "pwexp")) "friedman1982",
           if (any(d == "gengamma")) c("prentice1974", "cox2007"),
           if (!is.null(x@entry)) "klein2003", if (.is_ic(x)) c("lindsey_ryan1998", "sun2006"),
           if (isTRUE(x@robust)) "lin_wei1989",
           if (S7::S7_inherits(x, ParSurvFit) && !is.null(x@anc)) "jackson2016", "casella2002")
    return(k)
  }
  if (S7::S7_inherits(x, DirectCIFFit)) {
    k <- switch(x@estimation,
                joint = c("jeong_fine2006", "jeong_fine2007"),
                weighted = c("jeong_fine2007", "fine_gray1999", "geskus2011", "lambert2017", "white1982",
                             if (!is.null(x@entry) && is.null(x@cens_z)) "zhang2011",
                             if (!is.null(x@cens_z)) c("scheike_zhang2011", "breslow1974"), if (!is.null(x@trunc_z)) "vakulenko2022",
                             if (!is.null(x@entry) || !is.null(x@weights) || !is.null(x@cens_group) || !is.null(x@cens_z))
                               "bellach2020",
                             if (!is.null(x@cluster)) c("lin_wei1989", "therneau2000")),
                constrained = c("shi2013", "cheng2009", if (x@K > 2L) "larson1985", if (!is.null(.cc_of(x))) "kalbfleisch2002"))
    b <- unique(x@baseline)
    k <- c(k, if (any(b == "gompertz3")) "haile2016", if (any(b == "logistic3")) "cheng2009",
           if (any(b == "spline")) "royston_parmar2002", if (any(startsWith(b, "mix_"))) "larson1985",
           if (any(!x@link %in% c("PH", "PO"))) "dabrowska1988", if (.is_ic(x)) c("hudgens2001", "sun2006"),
           if (!is.null(x@entry) && x@estimation %in% c("joint", "constrained")) "klein2003", if (isTRUE(x@robust)) c("lin_wei1989", "therneau2000"),
           if (!is.null(x@tvc)) "mozumder2018", "casella2002")
    return(k)
  }
  if (S7::S7_inherits(x, KMFit)) return(c("kaplan_meier1958", "greenwood1926", "brookmeyer1982", if (!is.null(x@test)) "mantel1966", if (!is.null(attr(x@curves, "band"))) c("lin1997", "dobler2017")))
  if (S7::S7_inherits(x, RMTLFit)) return(.topics$rmtl)
  if (S7::S7_inherits(x, SurvXSeparable))
    return(c("stensrud2020", "stensrud2021", if (x@method != "gformula" && !x@randomized) "robins2000", if (x@B > 0L) "efron1993"))
  if (S7::S7_inherits(x, SurvXAdaptiveAnalysis)) return(c("wassmer_brannath2016", "cui_hung_wang1999", "proschan_hunsberger1995"))
  if (S7::S7_inherits(x, SurvXAdaptiveDesign)) { st <- x@settings
    return(c("wassmer_brannath2016", switch(st$test, fisher = c("bauer_kohne1994", "bauer_roehmel1995"), inverse_normal = "lehmacher_wassmer1999", circular = "proschan_hunsberger1995"))) }
  if (S7::S7_inherits(x, SurvXGSDesign)) { st <- x@settings
    return(c("jennison_turnbull2025", "schoenfeld1983", if (!is.null(st$survival)) "pintilie2002",
             if (st$boundary == "spending") switch(st$spending, obf = , pocock = "lan_demets1983", hsd = "hwang1990", kim_demets = "kim_demets1987")
             else switch(st$boundary, pocock = "pocock1977", obf = "obrien_fleming1979", wang_tsiatis = "wang_tsiatis1987", haybittle_peto = c("haybittle1971", "peto1976")),
             if (st$futility != "none") "jennison_turnbull2025")) }
  if (S7::S7_inherits(x, SurvXPower)) { st <- x@settings
    if (st$type == "roc") return(if (st$method == "hanley") "hanley1982" else "obuchowski1997")
    rmst_est <- if (identical(st$rmst_estimator, "km")) "klein2003" else "royston_parmar2002"
    if (st$method == "royston_parmar") return(c("royston_parmar2013", rmst_est))
    if (st$method == "simulation" && st$type == "rmst") return(c("beyersmann2009", "royston_parmar2013", rmst_est))
    if (st$method == "simulation")
      return(c("beyersmann2009", if (st$type == "subdistribution") c("fine_gray1999", "beyersmann2012"),
               if (st$noncompliance > 0 || st$dropin > 0 || !is.null(st$strata)) "lakatos1988",
               switch(st$test, logrank = "mantel1966", cox_score = c("cox1972", "klein2003"), cox_wald = c("cox1972", "efron1977"),
                      gray = "gray1988", fg_wald = "fine_gray1999")))
    return(switch(st$method, freedman = "freedman1982", lakatos = "lakatos1988",
                  switch(st$type, cause_specific = c("pintilie2002", "schoenfeld1983"), subdistribution = c("latouche2004", "schoenfeld1983"),
                         if (!is.null(st$sd_x) || isTRUE(st$r2 != 0)) c("hsieh_lavori2000", "schoenfeld1983") else "schoenfeld1983"))) }
  if (S7::S7_inherits(x, AJFit)) return(c("aalen_johansen1978", "andersen1993", "kalbfleisch2002", if (!is.null(attr(x@curves, "band"))) c("lin1997", "beyersmann2013", "dobler2017"), if (!is.null(x@tests)) (switch(attr(x@tests, "method") %||% "gray", area = c("mack2026", "dobler2017"), ks = c("lin1997", "dobler2017"), pepe_mori = "pepe_mori1993", "gray1988"))))
  if (S7::S7_inherits(x, LandmarkFit)) return(c("vanhouwelingen2007", "putter_spitoni2018", "aalen_johansen1978", "andersen1993",
    if (any(vapply(x@fits, function(f) !is.null(f@tests), logical(1)))) "gray1988"))
  if (S7::S7_inherits(x, HazardFit)) { a <- x@settings$args; return(c("nelson1972", "aalen1978", if (!is.null(x@bandwidth))
    c("ramlau1983", if (!isFALSE(a$boundary)) "muller_wang1994", if (is.null(a$bw)) c("patil1993", "hall_marron1991")))) }
  if (S7::S7_inherits(x, ModelComparison)) return(c("graf1999", "gerds2006", "kattan2018", "blanche2013", "gerds2014", "austin2020", "holm1979", if ("d" %in% x@measures) "collett2015", if ("threshold" %in% x@measures) "heagerty2000",
                                                     if (x@folds >= 2L) "hastie2009"))
  if (S7::S7_inherits(x, CumResidTest)) return(c("li2015", "lin_wei_ying1993", "jeong_fine2007"))
  if (S7::S7_inherits(x, LinkTest)) return(c("jeong_fine2007", "klein2003", if (x@variance == "robust") "lin_wei1989"))
  if (S7::S7_inherits(x, PHTest)) return(if (identical(x@tests[[1L]]$kind, "fg")) c("zhou2013", "fine_gray1999") else c("grambsch1994", "therneau2000"))
  if (S7::S7_inherits(x, ModelScan)) return(.topics$model_scan)
  if (S7::S7_inherits(x, SurvXRisk)) return(.topics$risk_input)
  if (S7::S7_inherits(x, SurvXMultiROC)) return(c("hand_till2001", if (x@B > 0L) "efron1993"))
  if (S7::S7_inherits(x, SurvXROCReg))
    return(c(switch(x@approach, induced = "pepe2003", direct = c("alonzo_pepe2002", "pepe2003"), adjusted = "janes_pepe2009",
                    survival = c("song_zhou2008", "cox1972", "breslow1974")), if (x@B > 0L) "efron1993"))
  if (S7::S7_inherits(x, SurvXROC))
    return(c(if (!is.null(x@compare$venkatraman)) "venkatraman1996",
             if ("min_p" %in% x@cutoffs$criterion) "altman1994", if ("youden_bagged" %in% x@cutoffs$criterion) "thiele2021",
             if (any(c("youden_normal", "youden_boxcox", "youden_kernel") %in% x@cutoffs$criterion)) "fluss2005",
             if (any(c("sens_spec", "max_min", "product", "odds_ratio", "kappa", "minimax", "ppv", "npv", "ppv_npv", "proc01") %in% x@cutoffs$criterion)) "lopezraton2014",
             if (x@kind == "binary") "delong1988"
             else if (x@kind == "survival" && x@estimator %in% c("recursive", "cox", "weighted"))
               switch(x@estimator, recursive = "chambless2006", cox = c("chambless2006", "cox1972"), weighted = "li2018")
             else c(switch(x@estimator, ipcw = c("blanche2013", "uno2007"), km = c("heagerty2000", "zheng2008"), nne = c("heagerty2000", "akritas1994", "zheng2008"),
                           cox = c("heagerty2005", "saha2010"), schoenfeld = c("heagerty2005", "saha2010", "grambsch1994"),
                           local = c("heagerty2005", "saha2010", "cai_sun2003"), regression = "cai2003"),
                    if (x@estimator == "ipcw") "gerds2006"),
             if ("youden" %in% x@cutoffs$criterion) "youden1950", if ("topleft" %in% x@cutoffs$criterion) "perkins2006",
             if ("cost" %in% x@cutoffs$criterion) "lopezraton2014", if (x@B > 0L && !is.null(x@cutoffs)) "fluss2005",
             if (!is.null(x@partial)) "mcclish1989",
             if (identical(x@estimator, "binormal")) "metz1998", if (identical(x@estimator, "kernel")) "zou1997",
             if (x@B > 0L) "efron1993", if (!is.null(x@band) && x@kind != "binary") "saha2010", if (!is.null(x@validation)) c("hastie2009", "efron1983")))
  if (S7::S7_inherits(x, RiskAssessment) && !is.null(x@outcome))
    return(c("gerds_kattan2021", if ("auc" %in% x@measures) "delong1988", if ("calibration" %in% x@measures) "austin2020", if (any(c("calibration", "slope") %in% x@measures)) "agresti2013",
             if ("slope" %in% x@measures) "steyerberg2004", if ("decision" %in% x@measures) "vickers2006", if ("threshold" %in% x@measures) "efron1993",
             if (!is.null(x@validation)) c("hastie2009", if (x@validation$method == "bootstrap") c("efron1983", "harrell1996"))))
  if (S7::S7_inherits(x, RiskAssessment))
    return(c("graf1999", "gerds2006", "blanche2013", "gerds2014", "gerds_kattan2021", if ("decision" %in% x@measures) c("vickers2006", "vickers2008"),
             if ("cindex" %in% x@measures) "blanche2019"))
  if (S7::S7_inherits(x, AdjustedRisk))
    return(unique(c(if (any(c("gformula", "both", "all") == x@method)) "robins1986",
             if (.ar_fixed(x)) c("ozenne2020", if (S7::S7_inherits(x@fit, BinRegJointFit)) "tanaka_scheike2026" else "scheike_zhang_gerds2008"),
             if (x@method != "gformula") c("cole_hernan2004", if (x@kind == "competing") "neumann2016", "austin_stuart2015"),
             if (any(c("aiptw", "all") == x@method)) c("bang_robins2005", "tsiatis2006", "bai2013", if (x@kind == "competing") "ozenne2020"),
             if (x@estimand != "ATE") c("li_morgan_zaslavsky2018", if (length(x@levels) > 2L) "li_li2019", if (x@estimand == "matching") c("li_greene2013", if (length(x@levels) > 2L) "yoshida2017")),
             if (x@estimand != "ATE" && any(c("aiptw", "all") == x@method)) c("mao_li_greene2019", "zeng2023", if (!is.null(x@focal)) "chernozhukov2018"),
             "hernan_robins2020", if (x@B > 0L) "efron1993")))
  if (S7::S7_inherits(x, FrailtyFit))
    return(c("clayton1978", if (!is.null(x@fg_cause)) c("katsahian2006", "fine_gray1999"),
             if (x@kind == "cox") c("klein1992", "nielsen1992", "murphy_vdv2000", "breslow1974", "therneau2000", "hougaard2000")
             else c("kalbfleisch2002", if (x@base@dist == "rp") "royston_parmar2002", if (x@base@dist == "pwexp") "friedman1982",
                    if (x@base@dist == "gengamma") c("prentice1974", "cox2007")),
             "self_liang1987", "duchateau2008"))
  if (S7::S7_inherits(x, TurnbullFit))
    return(c("turnbull1976", "peto1973", "wellner_zhan1997", "groeneboom_wellner1992", "jongbloed1998", "gentleman_geyer1994",
             if (!is.null(x@test)) c("finkelstein1986", "fay_shaw2010"), if (x@B > 0L) "efron1993"))
  if (S7::S7_inherits(x, TimeEffects)) {
    s <- x@settings; f <- x@forms
    return(c(if (x@kind == "fg") "zhou2013" else "grambsch1994", "therneau2000", if (s$screen == "holm") "holm1979", if ("spline" %in% f) c("hess1994", "gray1992"),
             if (s$criterion == "aic") "akaike1974" else "schwarz1978", "buchholz2011",
             if (x@kind == "fg") c("fine_gray1999", "geskus2011", "lin_wei1989"),
             if (x@kind == "csc") "prentice1978", if (!is.null(x@bootstrap)) "efron1993"))
  }
  character(0)
}

.design_keys <- function(x) {
  c(if (!is.null(x@strata)) "kalbfleisch2002", if (!is.null(x@entry)) "andersen_gill1982", if (isTRUE(x@robust)) "lin_wei1989",
    if (S7::S7_inherits(x, CoxFit) && !is.null(x@tt)) "therneau2000")
}

# the line printed under every result
.method_lines <- function(keys) {
  keys <- unique(keys[keys %in% names(.bib)])
  if (!length(keys)) return(character(0))
  short <- gsub(" ", "\001", vapply(.bib[keys], `[[`, character(1), 1L), fixed = TRUE)   # keep each citation on one line
  txt <- paste0("Methods: ", paste(short, collapse = "; "), ". Full references: sx_references(fit).")
  gsub("\001", " ", strwrap(txt, width = 100L, exdent = 2L), fixed = TRUE)
}

#' References of the methods behind a result
#'
#' @description
#' Every result of SurvX rests on published methods. \code{sx_references()} prints the full references
#' of the methods that produced a fitted object, or of a function of the package, so that they can be
#' cited and checked. The printed output of every model ends with the short form of the same list
#' (the \dQuote{Methods:} line).
#'
#' \strong{Use it when} a result is to be reported or published and the methods behind it must be
#' cited, or when the source of a computation is to be checked: every estimator, variance and test of
#' the package has a published source, listed here.
#' @param x a fitted object (from \code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}},
#'   \code{\link{directcif}}, \code{\link{parsurv}}, \code{\link{cure}}, \code{\link{km}}, \code{\link{aj}},
#'   \code{\link{hazard_np}}, \code{\link{compare_models}} or \code{\link{ph_test}}), or the name of a
#'   function of the package as a character string (for example \code{"brier_score"}); \code{NULL}
#'   lists all references of the package.
#' @details
#' For a fitted object the list depends on the options that were used: for example the Efron or
#' Breslow method for ties of a Cox model, the estimation method and baselines of a direct model, or
#' delayed entry and the distribution of a parametric model.
#' @return
#' an object of class \code{"SurvXReferences"}: a character vector of the full references, printed as a list by
#' \code{print()}.
#' @seealso
#' The \code{References} section of the help page of every function, which groups the references by
#' what they are used for; \code{\link{SurvX-package}} for an overview.
#' @examples
#' sx_references("ph_test")
#' set.seed(1)
#' d <- data.frame(time = rexp(50), status = rbinom(50, 1, 0.8), x = rnorm(50))
#' sx_references(cox(Event(time, status) ~ x, d))
#' @export
sx_references <- function(x = NULL) {
  .sx_check_args()
  keys <- if (is.null(x)) names(.bib)
          else if (is.character(x)) {
            if (length(x) != 1L) stop("x must be one name of a function, or a fitted object", call. = FALSE)
            if (!x %in% names(.topics)) stop("no references stored for '", x, "'; available: ",
                                             paste(names(.topics), collapse = ", "), call. = FALSE)
            .topics[[x]]
          } else .method_keys(x)
  keys <- unique(keys)
  if (!length(keys)) return(structure(character(0), class = "SurvXReferences", what = x))
  full <- vapply(.bib[keys], `[[`, character(1), 2L)
  full <- full[order(full)]
  structure(unname(full), class = "SurvXReferences", what = x)
}

#' @export
print.SurvXReferences <- function(x, ...) {
  what <- attr(x, "what")
  if (!length(x)) { cat("No references are stored for this object.\n"); return(invisible(x)) }
  cat("References of the methods used", if (is.character(what)) paste0(" by ", what, "()") else "", ":\n\n", sep = "")
  for (r in unclass(x)) cat(strwrap(r, width = 100L, exdent = 2L), "", sep = "\n")
  invisible(x)
}
