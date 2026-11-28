# Candidate models of the endogenous-exogenous process of Royama (2021, equation 4.9).
#
#   R_t = (Rm + eps_t) - exp[(C + zeta_t) + X_t]
#
# R_t = ln(B_t+1 / B_t) and X_t = ln(B_t). Rm is the maximum per capita rate of change and
# C = ln(c) is the logarithm of the intraspecific competition parameter of
# R_t = Rm - c exp(X_t) (Royama 2021, equations 4.4b and 4.8). An exogenous variable acts on Rm
# (eps_t, vertical effect: the reproduction curve moves up or down) or on C (zeta_t, lateral
# effect: the curve moves along the X axis). Both are linear functions of the predictors.
# Because the lateral effect is inside the exponential, the competition term exp(C + zeta_t) is
# positive for any value of the predictors.
#
# royama_models() fits the 27 structures of three predictors V1, V2, V3 (each one absent, lateral
# or vertical, never both), listed in data/model_templates/allComb2.txt. Rm is fixed at `rm`.
# Parameters: C, and b, e, d for V1, V2, V3, in the units of the predictors.
#
# Fitting: nonlinear least squares (minpack.lm::nlsLM), in two steps.
#   1. Search. The model is written with standardized predictors (lateral predictors centered
#      and divided by their standard deviation, vertical predictors divided by their standard
#      deviation). It is the same model, better conditioned. It is fitted from N_START starting
#      values: C places the equilibrium at the lowest, the mean or the highest observed X, and the
#      other parameters are 0 in the first three and random in the rest (fixed seed). The fit with
#      the lowest residual sum of squares is kept.
#   2. The estimates are converted to the units of the predictors and the model is fitted once
#      more from them, which gives the fitted object in those units. The two residual sums of
#      squares must agree.
#
# Models without a finite estimate of C. In some structures the residual sum of squares keeps
# decreasing as C goes to minus infinity: the fit removes the intraspecific competition, and the
# least-squares estimate does not exist. Such a model has no equilibrium at the mean of its
# predictors. In the search C (at the mean of the lateral predictors) is bounded below at the
# value that places the equilibrium at BOUND_FACTOR times the highest observed biomass. A model
# whose best fit ends at that bound is flagged `estimable = FALSE` and has no fitted object.
#
# Returns a list with `formulas` (as fitted, with V1-V3), `models` (nls objects, NULL when not
# estimable), `estimable`, `C_mean` (C + zeta at the mean of the lateral predictors) and
# `strings` (the two expressions that simula3() evaluates: complete trajectory and one step ahead).
N_START <- 33
BOUND_FACTOR <- 1000
royama_models <- function(d, rm, seed = 1) {
  stopifnot(all(c("Xt", "R", "V1", "V2", "V3") %in% names(d)), rm > 0)
  comb <- read.delim(file.path(PROJ, "data", "model_templates", "allComb2.txt"))
  sim  <- read.delim(file.path(PROJ, "data", "model_templates", "allComb2_sim.txt"))
  comb[is.na(comb)] <- ""; sim[is.na(sim)] <- ""
  set.seed(seed)
  V <- c("V1", "V2", "V3"); par_of <- c(V1 = "b", V2 = "e", V3 = "d")
  mu <- colMeans(d[, V]); s <- apply(d[, V], 2, sd)
  z <- d
  for (v in V) { z[[paste0(v, "z")]] <- (d[[v]] - mu[[v]]) / s[[v]]; z[[paste0(v, "s")]] <- d[[v]] / s[[v]] }
  C_MIN <- log(rm) - max(d$Xt) - log(BOUND_FACTOR)
  ctrl <- minpack.lm::nls.lm.control(maxiter = 1000)
  n <- nrow(comb)
  formulas <- character(n); models <- vector("list", n); strings <- vector("list", n); estimable <- logical(n); C_mean <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    lat <- comb$det1[i]; ver <- comb$det2[i]
    vl <- unlist(regmatches(lat, gregexpr("V[123]", lat))); vv <- unlist(regmatches(ver, gregexpr("V[123]", ver)))
    f  <- sprintf("R ~ %s - exp(C%s + Xt)%s", format(rm), lat, ver)
    fz <- sprintf("R ~ %s - exp(C%s + Xt)%s", format(rm), gsub("(V[123])", "\\1z", lat), gsub("(V[123])", "\\1s", ver))
    pars <- c("C", par_of[c(vl, vv)]); np <- length(pars) - 1
    best <- NULL
    for (k in seq_len(N_START)) {
      x0 <- c(mean(d$Xt), min(d$Xt), max(d$Xt))[(k - 1) %% 3 + 1]
      start <- as.list(setNames(c(log(rm) - x0, if (k <= 3) rep(0, np) else rnorm(np, 0, c(rep(1, length(vl)), rep(0.1, length(vv))))), pars))
      m <- tryCatch(minpack.lm::nlsLM(as.formula(fz), data = z, start = start, lower = c(C_MIN, rep(-Inf, np)), control = ctrl),
                    error = function(e) NULL)
      if (!is.null(m) && (is.null(best) || deviance(m) < deviance(best))) best <- m
    }
    if (is.null(best)) stop("no fit: ", f)
    cz <- coef(best)
    formulas[i] <- f; C_mean[i] <- cz[["C"]]
    estimable[i] <- cz[["C"]] > C_MIN + 0.01
    if (estimable[i]) {
      raw <- cz
      for (v in vl) { raw[[par_of[[v]]]] <- cz[[par_of[[v]]]] / s[[v]]; raw[["C"]] <- raw[["C"]] - cz[[par_of[[v]]]] * mu[[v]] / s[[v]] }
      for (v in vv) raw[[par_of[[v]]]] <- cz[[par_of[[v]]]] / s[[v]]
      m <- minpack.lm::nlsLM(as.formula(f), data = d, start = as.list(raw), control = ctrl)
      if (abs(deviance(m) - deviance(best)) > 1e-6 * deviance(best)) stop("the fit in the units of the predictors differs from the search: ", f)
      models[[i]] <- m
    }
    strings[[i]] <- c(sprintf("%s-exp(C[j]%s+N1a)%s", format(rm), sim$det1[i], sim$det2[i]),
                      sprintf("%s-exp(C[j]%s+N1b)%s", format(rm), sim$det1[i], sim$det2[i]))
  }
  list(formulas = formulas, models = models, estimable = estimable, C_mean = C_mean, strings = strings)
}

# Lateral and vertical parts of a formula written by royama_models()
royama_parts <- function(f) {
  list(lateral = sub("^.*exp\\(C(.*) \\+ Xt\\).*$", "\\1", f), vertical = sub("^.*\\+ Xt\\)", "", f))
}
