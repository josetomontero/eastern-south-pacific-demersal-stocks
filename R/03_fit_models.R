# Candidate models of each stock and their selection.
#
# Model (Royama 2021, equation 4.9). R_t = ln(B_t+1 / B_t) is the realized per capita rate of
# change and X_t = ln(B_t).
#   R_t = (Rm + vertical terms) - exp[(C + lateral terms) + X_t]
# Rm is fixed at the highest observed R_t of the stock, rounded to two decimals. C = ln(c) is the
# logarithm of the intraspecific competition parameter. Each predictor enters as a lateral
# effect (on C, inside the exponential) or as a vertical effect (on Rm), never both. Every model
# holds at most three predictors: the exploitation rate U and at most two of the five
# environmental variables (SAMwi, SAMsp, PPT, SST, ENSO).
#
# Candidate set. royama_models() fits the 27 structures of three predictors (U and a pair of
# environmental variables) for each of the 10 pairs. Structures that repeat among pairs are kept
# once, which leaves 153 models per stock.
#
# For every model:
#   AICc    MuMIn::AICc (the residual variance counts as a parameter).
#   R2      squared correlation between observed and fitted R_t. Descriptive only.
#   RMSD    root mean squared deviation of the complete trajectory on log biomass. The model
#           receives the first observed biomass and predicts the following years. Every
#           predicted year is compared with the observation of the same year. The first year is
#           the initial value and is not counted. RMSD = sqrt(sum((P - O)^2) / (n - 1)), with n
#           the number of predicted years.
#   estimable  FALSE when the model has no finite estimate of C: the fit removes the
#           intraspecific competition, so the model has no equilibrium (see
#           R/lib/royama_models.R). These models are listed without parameters and are not part
#           of the comparison.
#   C_mean  C plus the lateral terms at the mean of the lateral predictors, that is, the
#           logarithm of the competition parameter in mean conditions.
# AICc differences and Akaike weights are computed over the estimable models of the stock.
#
# Selection rule (Burnham & Anderson 2002, section 2.6). Models within two AICc units of the
# lowest AICc have substantial support. Among them the model with fewest parameters is taken
# and, with the same number of parameters, the one with the lowest RMSD.
#
# Outputs: results/tables/candidate_models_SBW.csv, _PTG.csv, _SH.csv (every candidate model)
#          results/tables/candidate_models_selection.txt
#          results/tables/selected_models.txt (selected model, models within two AICc units
#          and U-only model of each stock)
#          results/models/fits_SBW.rds, _PTG.rds, _SH.rds (fitted objects of those models)
if (!exists("PROJ")) source(file.path(rprojroot::find_root(rprojroot::has_file("R/config.R")), "R", "config.R"))
suppressPackageStartupMessages({ library(minpack.lm); library(plyr) })

PAIRS <- combn(ENV, 2)
vars_in <- function(x) sort(unlist(regmatches(x, gregexpr("V[123]", x))))

# RMSD of the complete trajectory on log biomass. simula3() starts from the observed biomass of
# the first year and predicts the following Tn years. The last one is the year after the last
# row of the data, and its observed log biomass is X[Tn] + R[Tn].
rmsd_traj <- function(m, strings, d) {
  x <- simula3(d$Xt[1], m, strings, d$Year, d$Xt, d$V1, d$V2, d$V3, iter = 5000, log = "yes", process_error = FALSE)
  Tn <- nrow(d)
  obs <- c(d$Xt, d$Xt[Tn] + d$R[Tn])
  stopifnot(length(x$Sim2) == Tn + 1, x$years == c(d$Year, max(d$Year) + 1), abs(x$Sim2[1] - obs[1]) < 1e-9)
  sqrt(sum((obs[-1] - x$Sim2[-1])^2) / (Tn - 1))            # n - 1 in the denominator, n = Tn predicted years
}

fit_stock <- function(code) {
  st <- STOCKS[[code]]
  d0 <- tsv_read(file.path(PROJ, "data", "derived", paste0(code, "_dataset.txt")))
  d0 <- d0[d0$year >= st$years[1] & d0$year <= st$years[2], ]
  stopifnot(nrow(d0) == diff(st$years) + 1, !anyNA(d0[, c("X", "R", "U", ENV)]))
  rm <- round(max(d0$R), 2)
  models <- list(); labels <- c(); keys <- c(); datas <- list(); strings <- list(); est <- c(); cmean <- c()
  for (k in seq_len(ncol(PAIRS))) {
    v2 <- PAIRS[1, k]; v3 <- PAIRS[2, k]
    d <- data.frame(Year = d0$year, Xt = d0$X, R = d0$R, V1 = d0$U, V2 = d0[[v2]], V3 = d0[[v3]])
    am <- royama_models(d, rm)
    nm <- c(V1 = "U", V2 = v2, V3 = v3)
    key <- sapply(am$formulas, function(x) { p <- royama_parts(x)
      paste0("L:", paste(sort(nm[vars_in(p$lateral)]), collapse = "+"), "|V:", paste(sort(nm[vars_in(p$vertical)]), collapse = "+")) })
    models <- c(models, am$models); keys <- c(keys, unname(key)); est <- c(est, am$estimable); cmean <- c(cmean, am$C_mean)
    labels <- c(labels, gsub("V3", v3, gsub("V2", v2, gsub("V1", "U", am$formulas))))
    datas <- c(datas, rep(list(d), length(am$formulas))); strings <- c(strings, am$strings)
  }
  keep <- !duplicated(keys)                                  # structures that repeat among pairs are kept once
  models <- models[keep]; labels <- labels[keep]; keys <- keys[keep]; datas <- datas[keep]; strings <- strings[keep]; est <- est[keep]; cmean <- cmean[keep]
  stopifnot(length(models) == 153)
  na_or <- function(f) function(m, ...) if (is.null(m)) NA else f(m, ...)
  pars <- rbind.fill(lapply(models, function(m) if (is.null(m)) data.frame(C = NA) else as.data.frame(t(coef(m)))))
  for (q in c("C", "b", "e", "d")) if (is.null(pars[[q]])) pars[[q]] <- NA
  npar <- lengths(regmatches(labels, gregexpr("[bed] \\*|[bed]\\*", labels))) + 1
  tab <- data.frame(ID = seq_along(models), Models = labels,
                    lateral = sub("\\|V:.*$", "", sub("^L:", "", keys)), vertical = sub("^.*\\|V:", "", keys),
                    N.param = npar, pars[, c("C", "b", "e", "d")], C_mean = ifelse(est, cmean, NA),
                    AICc = sapply(models, na_or(MuMIn::AICc)),
                    R2 = mapply(na_or(function(m, d) cor(d$R, predict(m))^2), models, datas),
                    RMSD = mapply(na_or(rmsd_traj), models, strings, datas),
                    estimable = est)
  v <- tab$estimable
  tab$DAICc <- NA; tab$wi <- NA
  D <- tab$AICc[v] - min(tab$AICc[v]); tab$DAICc[v] <- D; tab$wi[v] <- exp(-D / 2) / sum(exp(-D / 2))
  tab$evidence_ratio <- exp(tab$DAICc / 2)
  o <- order(!tab$estimable, tab$AICc)
  tab <- cbind(rank = seq_along(o), tab[o, ])
  list(code = code, tab = tab, models = models, strings = strings, datas = datas, rm = rm, n = nrow(d0))
}

select_model <- function(tab) {
  near <- subset(tab, estimable & DAICc < 2)
  near[order(near$N.param, near$RMSD), ][1, ]
}

out <- c("Candidate models and selection (R/03_fit_models.R)", "")
sel_rows <- list()
for (code in names(STOCKS)) {
  x <- fit_stock(code); tab <- x$tab
  write.csv(tab, file.path(RES, "tables", paste0("candidate_models_", code, ".csv")), row.names = FALSE)
  v <- subset(tab, estimable); near <- subset(v, DAICc < 2); sel <- select_model(tab)
  uonly <- tab[tab$lateral == "" & tab$vertical == "U", ]; stopifnot(nrow(uonly) == 1)
  base  <- tab[tab$lateral == "" & tab$vertical == "", ];  stopifnot(nrow(base) == 1)
  has <- function(p) grepl(paste0("(^|\\+)", p, "($|\\+)"), v$lateral) | grepl(paste0("(^|\\+)", p, "($|\\+)"), v$vertical)
  lines <- c(sprintf("== %s (%s), %d-%d, n = %d, Rm = %.2f", STOCKS[[code]]$name, code, STOCKS[[code]]$years[1], STOCKS[[code]]$years[2], x$n, x$rm),
    sprintf("models fitted: %d; with a finite estimate of C: %d; models with DAICc < 2: %d", nrow(tab), nrow(v), nrow(near)),
    "models with DAICc < 2:",
    sprintf("   ID %3d  %-62s K %d  DAICc %.2f  ER %.2f  wi %.3f  R2 %.3f  RMSD %.4f",
            near$ID, near$Models, near$N.param, near$DAICc, near$evidence_ratio, near$wi, near$R2, near$RMSD),
    sprintf("selected (fewest parameters, then lowest RMSD): ID %d  %s  [DAICc %.2f, wi %.3f, R2 %.3f, RMSD %.4f]",
            sel$ID, sel$Models, sel$DAICc, sel$wi, sel$R2, sel$RMSD),
    sprintf("model with U only (vertical): ID %d  %s  [estimable %s, DAICc %.2f, wi %.3f, R2 %.3f, RMSD %.4f]", uonly$ID, uonly$Models, uonly$estimable, uonly$DAICc, uonly$wi, uonly$R2, uonly$RMSD),
    sprintf("model without predictors: ID %d  [estimable %s, DAICc %.2f, R2 %.3f, RMSD %.4f]", base$ID, base$estimable, base$DAICc, base$R2, base$RMSD),
    sprintf("sum of weights by predictor: %s", paste(sprintf("%s %.3f", c("U", ENV), sapply(c("U", ENV), function(p) sum(v$wi[has(p)]))), collapse = "; ")),
    sprintf("95%% confidence set of models: %d models", sum(cumsum(sort(v$wi, decreasing = TRUE)) < 0.95) + 1), "")
  writeLines(lines); out <- c(out, lines)
  ids <- unique(c(sel$ID, near$ID, if (uonly$estimable) uonly$ID))   # a model without a finite estimate of C is not simulated
  saveRDS(list(code = code, rm = x$rm, selected = sel$ID, near = near$ID, u_only = if (uonly$estimable) uonly$ID else NA,
               models = setNames(x$models[ids], ids), strings = setNames(x$strings[ids], ids), datas = setNames(x$datas[ids], ids)),
          file.path(RES, "models", paste0("fits_", code, ".rds")))
  both <- rbind(cbind(role = "U only", uonly), cbind(role = "selected", sel))
  if (nrow(near) > 1) both <- rbind(both, cbind(role = "DAICc < 2", near[near$ID != sel$ID, ]))
  both <- both[!duplicated(paste(both$ID)), ]                # the U-only model can be the selected one
  sel_rows[[code]] <- cbind(stock = code, Rm = x$rm, both[, c("role", "ID", "Models", "N.param", "C", "b", "e", "d", "C_mean", "AICc", "DAICc", "wi", "R2", "RMSD", "estimable")])
}
writeLines(out, file.path(RES, "tables", "candidate_models_selection.txt"))
tsv_write(do.call(rbind, sel_rows), file.path(RES, "tables", "selected_models.txt"))
