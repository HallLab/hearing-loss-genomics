# TCOF1 x hearing loss (phecode 389) gene-burden test; copy of ../znf175_burden/scripts/03_firth.R (same model).
# Schemes: Hui = hui_pLOF_missense (one p, Hui 2023 mask). BRaVa / BRaVa + AM = ACAT of pLOF, pDM, pLOF_pDM.
# Run (from base_analysis/tcof1): /appl/R-4.5/bin/Rscript scripts/08_firth.R [releases]
#
# Original header (ZNF175 x tinnitus):
#
#   burden = number of qualifying ZNF175 alleles (additive), per mask (02_model_input.py)
#   covariates = age, age2, sex, PC1..PC10 (Park)
#
#   per stratum   EUR and AFR separately: Firth logistic, y ~ burden + covariates
#   primary       ONE Firth model over EUR+AFR with ancestry-specific intercept and covariate
#                 effects (y ~ burden + anc * covariates). Same adjustment as a two-stratum
#                 analysis, but a single burden effect tested by penalised likelihood ratio.
#   exact check   Cochran-Mantel-Haenszel exact test, carrier x case stratified by ancestry
#                 (no covariates).
#
# WHY NOT A WALD META-ANALYSIS (Park's description). With ~0.2% carriers, Firth's penalty acts like
# Haldane's +0.5 per cell and pulls the OR up: in v4 EUR, 4 brava_pLOF carriers / 0 cases give
# OR 2.3. Wald z on those betas, meta-analysed, gave p = 0.047 for park_pLOF in v4 where the
# penalised-LR p is 0.11 (EUR) and 0.39 (AFR). The PLR p from one joint model avoids that.
#
# A stratum with no carrier contributes no burden information (its covariate terms still fit).
# Schemes: Park = park_pLOF (one p). BRaVa / BRaVa + AM = Cauchy (ACAT) of pLOF, pDM, pLOF_pDM.
#
# Run (from base_analysis/znf175_burden): /appl/R-4.5/bin/Rscript scripts/03_firth.R [releases...]
suppressMessages(library(logistf))

RELS  <- c("F17", "v2.0", "v3.0", "v4.0")
args <- commandArgs(TRUE); if (length(args)) RELS <- args     # optional: some releases only
MASKS <- c("hui_pLOF", "hui_missense", "hui_pLOF_missense",
           "brava_pLOF", "brava_pDM", "brava_pLOF_pDM",
           "brava_am_pLOF", "brava_am_pDM", "brava_am_pLOF_pDM")
SCHEMES <- list(Hui = "hui_pLOF_missense",
                BRaVa = c("brava_pLOF", "brava_pDM", "brava_pLOF_pDM"),
                `BRaVa + AM` = c("brava_am_pLOF", "brava_am_pDM", "brava_am_pLOF_pDM"))
COV <- c("age", "age2", "sex", paste0("PC", 1:10))

# Cauchy combination (Liu & Xie 2020), as in STAAR's CCT
cct <- function(p) {
  p <- p[!is.na(p)]
  if (length(p) == 0) return(NA_real_)
  if (any(p == 0)) return(0)
  p[p == 1] <- 1 - 1e-12
  t <- mean(ifelse(p < 1e-16, 1 / p / pi, tan((0.5 - p) * pi)))
  if (t > 1e15) return(1 / t / pi)
  1 - pcauchy(t)
}

firth <- function(d, rhs) {
  f <- logistf(reformulate(rhs, "y"), data = d, plconf = 2,
               control = logistf.control(maxit = 500), plcontrol = logistpl.control(maxit = 500))
  c(beta = unname(coef(f)["burden"]), p = unname(f$prob["burden"]),
    lo = f$ci.lower[["burden"]], hi = f$ci.upper[["burden"]])
}

counts <- function(d, m) data.frame(n = nrow(d), cases = sum(d$y), carriers = sum(d[[m]] > 0),
                                    carrier_cases = sum(d[[m]] > 0 & d$y == 1),
                                    carrier_controls = sum(d[[m]] > 0 & d$y == 0))
NA4 <- c(beta = NA, p = NA, lo = NA, hi = NA)

rows <- list()
for (r in RELS) {
  d <- read.delim(sprintf("data/model/model_%s.tsv", r), colClasses = c(id = "character"))
  d <- d[d$anc %in% c("EUR", "AFR"), ]
  d$age2 <- d$age2 / 100                        # scale only; keeps the design well conditioned
  d$anc <- factor(d$anc, levels = c("EUR", "AFR"))
  for (m in MASKS) {
    d$burden <- d[[m]]
    for (a in levels(d$anc)) {
      s <- d[d$anc == a, ]
      est <- if (sum(s$burden > 0) > 0) firth(s, c("burden", COV)) else NA4
      rows[[length(rows) + 1]] <- data.frame(release = r, mask = m, model = paste("Firth", a),
                                             counts(s, m), t(est))
    }
    tested <- levels(d$anc)[sapply(levels(d$anc), function(a) any(d$burden[d$anc == a] > 0))]
    est <- if (length(tested)) firth(d, c("burden", "anc", paste0("anc:", COV))) else NA4
    rows[[length(rows) + 1]] <- data.frame(release = r, mask = m, model = "Firth EUR+AFR (primary)",
                                           counts(d, m), t(est))
    tab <- table(factor(d$burden > 0, c(FALSE, TRUE)), factor(d$y, 0:1), d$anc)
    cmh <- tryCatch(mantelhaen.test(tab, exact = TRUE), error = function(e) NULL)
    rows[[length(rows) + 1]] <- data.frame(release = r, mask = m, model = "CMH exact EUR+AFR",
                                           counts(d, m),
                                           beta = if (is.null(cmh)) NA else log(unname(cmh$estimate)),
                                           p = if (is.null(cmh)) NA else cmh$p.value,
                                           lo = if (is.null(cmh)) NA else log(cmh$conf.int[1]),
                                           hi = if (is.null(cmh)) NA else log(cmh$conf.int[2]))
    cat(r, m, "primary p =", signif(est[["p"]], 3), "\n")
  }
}
res <- do.call(rbind, rows)
res$OR <- exp(res$beta); res$OR_lo <- exp(res$lo); res$OR_hi <- exp(res$hi)
write.table(res, "results/tcof1_burden_by_mask.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# side by side: one p per scheme x release (primary model)
prim <- res[res$model == "Firth EUR+AFR (primary)", ]
side <- do.call(rbind, lapply(RELS, function(r) {
  pm <- setNames(prim$p[prim$release == r], prim$mask[prim$release == r])
  data.frame(release = r,
             Hui = pm[["hui_pLOF_missense"]],
             BRaVa_ACAT = cct(pm[SCHEMES$BRaVa]),
             BRaVa_AM_ACAT = cct(pm[SCHEMES$`BRaVa + AM`]),
             t(pm[c(SCHEMES$BRaVa, SCHEMES$`BRaVa + AM`, "hui_pLOF", "hui_missense")]),
             check.names = FALSE)
}))
write.table(side, "results/tcof1_burden_side_by_side.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(side, digits = 3)
