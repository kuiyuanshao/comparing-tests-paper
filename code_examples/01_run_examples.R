library(survey)
library(survival)

nhanes <- read.csv("data/nhanes.csv")
nhanesdesign <- svydesign(
  id = ~ SDMVPSU,
  strata = ~ SDMVSTRA,
  weights = ~ fouryearwt,
  nest = TRUE,
  data = subset(nhanes, !is.na(WTDRD1))
)

nhanes_w <- weights(nhanesdesign)
nhanes_df <- as.numeric(degf(nhanesdesign))
mod <- svyglm(DR1TVARA ~ BMXBMI + factor(RIDRETH1) * factor(RIAGENDR), design = nhanesdesign, family = poisson)

waldF <- regTermTest(mod, ~ factor(RIDRETH1):factor(RIAGENDR), method = "Wald")
scoreF <- svyscoretest(mod, drop.terms = ~ factor(RIDRETH1):factor(RIAGENDR), method = "pseudoscore")
lrtF <- regTermTest(mod, ~ factor(RIDRETH1):factor(RIAGENDR), method = "LRT")
wwaldF <- regTermTest(mod, ~ factor(RIDRETH1):factor(RIAGENDR), method = "WorkingWald")
wscoreF <- svyscoretest(mod, drop.terms = ~ factor(RIDRETH1):factor(RIAGENDR), method = "working", lrt.approximation = "saddlepoint")

waldC <- regTermTest(mod, ~ factor(RIDRETH1):factor(RIAGENDR), method = "Wald", df = Inf)
scoreC <- svyscoretest(mod, drop.terms = ~ factor(RIDRETH1):factor(RIAGENDR), ddf = Inf, method = "pseudoscore")
lrtC <- regTermTest(mod, ~ factor(RIDRETH1):factor(RIAGENDR), method = "LRT", df = Inf)
wwaldC <- regTermTest(mod, ~ factor(RIDRETH1):factor(RIAGENDR), method = "WorkingWald", df = Inf)
wscoreC <- svyscoretest(mod, drop.terms = ~ factor(RIDRETH1):factor(RIAGENDR), ddf = Inf, method = "working", lrt.approximation = "saddlepoint")

nhanes_q <- as.numeric(waldC$df)
nhanes_adj_wald_p <- pf(
  ((nhanes_df - nhanes_q + 1) / (nhanes_df * nhanes_q)) * as.numeric(waldC$chisq),
  df1 = nhanes_q,
  df2 = nhanes_df - nhanes_q + 1,
  lower.tail = FALSE
)

cat("NHANES n:", nrow(nhanesdesign), "design df:", nhanes_df, "residual df:", mod$df.residual,
    "weight CV:", round(sd(nhanes_w) / mean(nhanes_w), 4), "\n")
cat("NHANES eigenvalues:", round(sort(as.numeric(lrtC$lambda), decreasing = TRUE), 4), "\n")
cat("NHANES F:", round(c(waldF$p, scoreF[["p"]], lrtF$p, wwaldF$p, wscoreF[["p"]]), 4), "\n")
cat("NHANES Adjusted Wald F:", round(nhanes_adj_wald_p, 4), "\n")
cat("NHANES Chi2:", round(c(waldC$p, scoreC[["p"]], lrtC$p, wwaldC$p, wscoreC[["p"]]), 4), "\n")

data(nwtco)
set.seed(234)
nwtco$incc2 <- as.logical(with(nwtco, ifelse(rel | instit == 2, 1, rbinom(nrow(nwtco), 1, 0.1))))
dcchs <- twophase(
  id = list(~ seqno, ~ seqno),
  strata = list(NULL, ~ interaction(rel, instit)),
  data = nwtco,
  subset = ~ incc2
)

w_ipw <- weights(dcchs, type = "sampling")
w_ipw <- w_ipw[w_ipw > 0]
mod_ipw <- svyglm(rel ~ age + factor(stage) * factor(histol), design = dcchs, family = quasibinomial)
waldC <- regTermTest(mod_ipw, ~ factor(stage):factor(histol), method = "Wald", df = Inf)
scoreC <- svyscoretest(mod_ipw, drop.terms = ~ factor(stage):factor(histol), ddf = Inf, method = "pseudoscore")
lrtC <- regTermTest(mod_ipw, ~ factor(stage):factor(histol), method = "LRT", df = Inf)
wwaldC <- regTermTest(mod_ipw, ~ factor(stage):factor(histol), method = "WorkingWald", df = Inf)
wscoreC <- svyscoretest(mod_ipw, drop.terms = ~ factor(stage):factor(histol), ddf = Inf, method = "working", lrt.approximation = "saddlepoint")

cat("Wilms phase-2 n:", sum(nwtco$incc2), "design df:", as.numeric(degf(dcchs)),
    "IPW weight CV:", round(sd(w_ipw) / mean(w_ipw), 4), "\n")
print(table(stage = nwtco$stage[nwtco$incc2], histol = nwtco$histol[nwtco$incc2], rel = nwtco$rel[nwtco$incc2]))
cat("Wilms IPW eigenvalues:", round(sort(as.numeric(lrtC$lambda), decreasing = TRUE), 4), "\n")
cat("Wilms IPW Chi2:", round(c(waldC$p, scoreC[["p"]], lrtC$p, wwaldC$p, wscoreC[["p"]]), 4), "\n")

gccs8 <- calibrate(dcchs, phase = 2, formula = ~ interaction(rel, stage, instit))
w_cal <- weights(gccs8, type = "sampling")
w_cal <- w_cal[w_cal > 0]
mod_cal <- svyglm(rel ~ age + factor(stage) * factor(histol), design = gccs8, family = quasibinomial)
waldC <- regTermTest(mod_cal, ~ factor(stage):factor(histol), method = "Wald", df = Inf)
scoreC <- svyscoretest(mod_cal, drop.terms = ~ factor(stage):factor(histol), ddf = Inf, method = "pseudoscore")
lrtC <- regTermTest(mod_cal, ~ factor(stage):factor(histol), method = "LRT", df = Inf)
wwaldC <- regTermTest(mod_cal, ~ factor(stage):factor(histol), method = "WorkingWald", df = Inf)
wscoreC <- svyscoretest(mod_cal, drop.terms = ~ factor(stage):factor(histol), ddf = Inf, method = "working", lrt.approximation = "saddlepoint")

cat("Wilms Calibrated weight CV:", round(sd(w_cal) / mean(w_cal), 4), "\n")
cat("Wilms Calibrated eigenvalues:", round(sort(as.numeric(lrtC$lambda), decreasing = TRUE), 4), "\n")
cat("Wilms Calibrated Chi2:", round(c(waldC$p, scoreC[["p"]], lrtC$p, wwaldC$p, wscoreC[["p"]]), 4), "\n")

print(sessionInfo())
