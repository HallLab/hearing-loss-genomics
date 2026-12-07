# Gene-burden test in AoU, same model as the PMBB runs (../znf175_burden/scripts/03_firth.R).
#
#   Rscript scripts/06_firth.R ZNF175      (or TCOF1)
#
#   per ancestry   Firth logistic, y ~ burden + age + age2 + sex + PC1..PC10
#   primary        ONE Firth model over the ancestries with ancestry-specific intercept and covariates
#                  (y ~ burden + anc + anc:covariates), penalised-likelihood-ratio p
#   exact check    CMH exact test, carrier x case stratified by ancestry (no covariates)
#
# Output:
#   out/<gene>_burden_full.tsv     every count, unsuppressed            -> NEVER leaves the Workbench
#   out/<gene>_burden_export.tsv   counts 1-19 replaced by "<20"        -> the only file fit to export
# Needs logistf: install.packages("logistf") once in the app.
suppressMessages(library(logistf))
gene <- commandArgs(TRUE)[1]
MIN_CELL <- 20
COV <- c("age", "age2", "sex", paste0("PC", 1:10))

d <- read.delim(sprintf("out/%s_model.tsv", gene), colClasses = c(id = "character"))
d$age2 <- d$age2 / 100
d$anc <- factor(d$anc)
MASKS <- setdiff(names(d), c("id", "y", "anc", "age", "age2", "sex", paste0("PC", 1:10)))

firth <- function(x, rhs) {
  f <- logistf(reformulate(rhs, "y"), data = x, plconf = 2,
               control = logistf.control(maxit = 500), plcontrol = logistpl.control(maxit = 500))
  c(beta = unname(coef(f)["burden"]), p = unname(f$prob["burden"]),
    lo = f$ci.lower[["burden"]], hi = f$ci.upper[["burden"]])
}
counts <- function(x) data.frame(n = nrow(x), cases = sum(x$y), carriers = sum(x$burden > 0),
                                 carrier_cases = sum(x$burden > 0 & x$y == 1),
                                 carrier_controls = sum(x$burden > 0 & x$y == 0))
NA4 <- c(beta = NA, p = NA, lo = NA, hi = NA)

rows <- list()
for (m in MASKS) {
  d$burden <- d[[m]]
  for (a in levels(d$anc)) {
    s <- d[d$anc == a, ]
    est <- if (any(s$burden > 0)) firth(s, c("burden", COV)) else NA4
    rows[[length(rows) + 1]] <- data.frame(mask = m, model = paste("Firth", a), counts(s), t(est))
  }
  est <- if (any(d$burden > 0)) firth(d, c("burden", "anc", paste0("anc:", COV))) else NA4
  rows[[length(rows) + 1]] <- data.frame(mask = m, model = "Firth joint (primary)", counts(d), t(est))
  cmh <- tryCatch(mantelhaen.test(table(factor(d$burden > 0, c(FALSE, TRUE)), factor(d$y, 0:1), d$anc),
                                  exact = TRUE), error = function(e) NULL)
  rows[[length(rows) + 1]] <- data.frame(mask = m, model = "CMH exact", counts(d),
                                         beta = if (is.null(cmh)) NA else log(unname(cmh$estimate)),
                                         p = if (is.null(cmh)) NA else cmh$p.value,
                                         lo = if (is.null(cmh)) NA else log(cmh$conf.int[1]),
                                         hi = if (is.null(cmh)) NA else log(cmh$conf.int[2]))
  cat(m, "primary p =", signif(est[["p"]], 3), "\n")
}
res <- do.call(rbind, rows)
res$OR <- exp(res$beta); res$OR_lo <- exp(res$lo); res$OR_hi <- exp(res$hi)
write.table(res, sprintf("out/%s_burden_full.tsv", gene), sep = "\t", quote = FALSE, row.names = FALSE)

# AoU dissemination rule: no participant count between 1 and 19 may leave the Workbench.
# A small count must not be recoverable by subtraction either (carriers - carrier_controls = carrier_cases),
# so when either carrier split is small, all three carrier counts are suppressed together.
small <- function(v) v > 0 & v < MIN_CELL
exp_ <- res
hide <- small(res$carrier_cases) | small(res$carrier_controls) | small(res$carriers)
for (c in c("carriers", "carrier_cases", "carrier_controls"))
  exp_[[c]] <- ifelse(hide & res[[c]] > 0, "<20", as.character(res[[c]]))
for (c in c("n", "cases")) exp_[[c]] <- ifelse(small(res[[c]]), "<20", as.character(res[[c]]))
write.table(exp_, sprintf("out/%s_burden_export.tsv", gene), sep = "\t", quote = FALSE, row.names = FALSE)
print(res[res$model == "Firth joint (primary)", c("mask", "n", "cases", "carriers", "carrier_cases", "p", "OR", "OR_lo", "OR_hi")], digits = 3)
