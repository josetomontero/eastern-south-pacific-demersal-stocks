# Checks of the selected model of each stock.
#   1. Precipitation against a linear trend. The selected model is fitted with the year in the
#      place of precipitation. If a trend did as well as precipitation, precipitation could not
#      be told apart from any other variable with a trend. With Rm fixed, a vertical effect
#      depends on where the zero of the predictor is, so the trend is fitted in three ways:
#      the calendar year, the year centered on the mean year of the stock, and the year with a
#      free origin (one more parameter). For a lateral effect the three are the same model but
#      for the extra parameter. The difference in AICc from the selected model is given for
#      each, and the lowest of the three is the most favourable to the trend.
#   2. Residuals: lag-1 autocorrelation and Ljung-Box test (5 lags).
#   3. Equilibrium biomass that the selected model implies in each year without fishing,
#      exp(ln(Rm + vertical environmental terms) - C - lateral terms), against the range of the
#      observed biomass. It shows how far the lateral and vertical effects move the equilibrium.
# Outputs: results/tables/model_checks.txt
#          results/tables/implied_equilibrium.txt
if (!exists("PROJ")) source(file.path(rprojroot::find_root(rprojroot::has_file("R/config.R")), "R", "config.R"))
suppressPackageStartupMessages(library(minpack.lm))

sel <- tsv_read(file.path(RES, "tables", "selected_models.txt")); sel <- sel[sel$role == "selected", ]
rows <- list(); eqs <- list()
for (code in names(STOCKS)) {
  st <- STOCKS[[code]]; s <- sel[sel$stock == code, ]
  d <- tsv_read(file.path(PROJ, "data", "derived", paste0(code, "_dataset.txt")))
  d <- d[d$year >= st$years[1] & d$year <= st$years[2], ]; d$Xt <- d$X
  est <- c(C = s$C, b = s$b, e = s$e, d = s$d); est <- as.list(est[!is.na(est)])
  f <- as.formula(s$Models)
  m <- nlsLM(f, data = d, start = est, control = nls.lm.control(maxiter = 1000))
  stopifnot(abs(MuMIn::AICc(m) - s$AICc) < 1e-4)                      # the same fit as in 03_fit_models.R
  # 1. the year in the place of precipitation
  d_aicc <- c(calendar = NA, centered = NA, free_origin = NA)
  if (grepl("PPT", s$Models)) {
    yz <- (d$year - mean(d$year)) / sd(d$year)                 # standardized year; the offsets below set its origin
    fit_year <- function(offset, free = FALSE) {
      dy <- d; dy$yz <- yz; dy$off <- offset
      fy <- as.formula(gsub("PPT", if (free) "(yz + g)" else "(yz + off)", s$Models))
      best <- NULL
      for (k in 1:80) {
        start <- lapply(est, function(v) rnorm(1, 0, 0.5)); start$C <- log(s$Rm) - runif(1, min(d$Xt) - 1, max(d$Xt) + 1)
        if (k %% 2 == 0) for (q in names(est)) if (!grepl(paste0(q, "\\*PPT"), s$Models) && q != "C") start[[q]] <- est[[q]]
        if (free) start$g <- rnorm(1, 0, 20)
        my <- tryCatch(nlsLM(fy, data = dy, start = start, control = nls.lm.control(maxiter = 1000)), error = function(e) NULL)
        if (!is.null(my) && (is.null(best) || deviance(my) < deviance(best))) best <- my
      }
      MuMIn::AICc(best) - MuMIn::AICc(m)
    }
    set.seed(1)
    d_aicc <- c(calendar = fit_year(mean(d$year) / sd(d$year)), centered = fit_year(0), free_origin = fit_year(0, free = TRUE))
  }
  # 2. residuals
  re <- residuals(m); lb <- Box.test(re, lag = 5, type = "Ljung-Box")
  rows[[code]] <- data.frame(stock = code, ID = s$ID, model = s$Models, AICc = MuMIn::AICc(m),
                             DAICc_calendar_year_for_PPT = d_aicc[["calendar"]], DAICc_centered_year_for_PPT = d_aicc[["centered"]],
                             DAICc_year_free_origin_for_PPT = d_aicc[["free_origin"]], residual_lag1_autocorrelation = acf(re, plot = FALSE)$acf[2],
                             Ljung_Box_p = lb$p.value)
  # 3. equilibrium without fishing in each year
  p <- royama_parts(s$Models)
  term <- function(x, what) { m <- regmatches(x, gregexpr("[bed]\\*[A-Za-z]+", x))[[1]]; out <- rep(0, nrow(d))
    for (t in m) { v <- sub(".*\\*", "", t); if (what == "env" && v == "U") next; out <- out + est[[sub("\\*.*", "", t)]] * d[[v]] }; out }
  rm_t <- s$Rm + term(p$vertical, "env"); c_t <- s$C + term(p$lateral, "env")
  eqs[[code]] <- data.frame(stock = code, year = d$year, biomass_kt = exp(d$Xt) / 1000,
                            equilibrium_without_fishing_kt = ifelse(rm_t > 0, exp(log(pmax(rm_t, 1e-12)) - c_t) / 1000, NA))
}
chk <- do.call(rbind, rows); eq <- do.call(rbind, eqs)
tsv_write(chk, file.path(RES, "tables", "model_checks.txt"))
tsv_write(eq, file.path(RES, "tables", "implied_equilibrium.txt"))
print(chk[, -3], row.names = FALSE, digits = 3)
print(do.call(rbind, lapply(split(eq, eq$stock), function(x) data.frame(stock = x$stock[1], B_min = min(x$biomass_kt), B_max = max(x$biomass_kt),
  eq_min = min(x$equilibrium_without_fishing_kt, na.rm = TRUE), eq_median = median(x$equilibrium_without_fishing_kt, na.rm = TRUE),
  eq_max = max(x$equilibrium_without_fishing_kt, na.rm = TRUE), years_without_equilibrium = sum(is.na(x$equilibrium_without_fishing_kt))))), row.names = FALSE, digits = 4)
