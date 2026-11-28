# Figure of the appendix: effect of each environmental predictor of the selected model on the
# reproduction curve of its stock.
# For every stock and every environmental predictor of its selected model: observed R_t against
# total biomass (points) and the reproduction curve of the selected model with that predictor at
# its lower quartile and at its upper quartile, the other predictors (including the exploitation
# rate) held at their means. The equilibrium of each curve (R = 0) is marked when it lies within
# the biomass observed in the stock. An equilibrium outside the observed biomass is not drawn.
# Outputs: results/figs/Predictor_effects.png
#          results/tables/predictor_effects_equilibria.txt
if (!exists("PROJ")) source(file.path(rprojroot::find_root(rprojroot::has_file("R/config.R")), "R", "config.R"))
source(file.path(PROJ, "R", "lib", "fig_theme.R"))

LOW_COL <- "#0072B2"; HIGH_COL <- "#D55E00"
sel <- tsv_read(file.path(RES, "tables", "selected_models.txt")); sel <- sel[sel$role == "selected", ]
lab <- c(SAMwi = "SAM winter", SAMsp = "SAM spring", PPT = "Precipitation", SST = "SST", ENSO = "ENSO")
panels <- list(); eq <- list(); k <- 0
for (code in names(STOCKS)) {
  d <- tsv_read(file.path(PROJ, "data", "derived", paste0(code, "_dataset.txt")))
  s <- sel[sel$stock == code, ]; f <- s$Models
  lat <- sub("^.*exp\\(C(.*) \\+ Xt\\).*$", "\\1", f); ver <- sub("^.*\\+ Xt\\)", "", f)
  terms <- function(x) { m <- regmatches(x, gregexpr("[bed]\\*[A-Za-z]+", x))[[1]]
    if (length(m) == 0) return(data.frame(par = character(), var = character())); data.frame(par = sub("\\*.*", "", m), var = sub(".*\\*", "", m)) }
  tl <- terms(lat); tv <- terms(ver)
  coefs <- c(b = s$b, e = s$e, d = s$d)
  R_of <- function(X, vals) {                                # vals: named values of the predictors
    eps  <- if (nrow(tv)) sum(coefs[tv$par] * unlist(vals[tv$var])) else 0
    zeta <- if (nrow(tl)) sum(coefs[tl$par] * unlist(vals[tl$var])) else 0
    list(R = s$Rm + eps - exp(s$C + zeta + X), xstar = if (s$Rm + eps > 0) log(s$Rm + eps) - (s$C + zeta) else NA)
  }
  preds <- unique(c(tl$var, tv$var)); means <- as.list(colMeans(d[, preds, drop = FALSE]))
  Xg <- seq(min(d$X) - 0.15, max(d$X) + 0.15, length.out = 200)
  for (v in setdiff(preds, "U")) {
    k <- k + 1; q <- quantile(d[[v]], c(0.25, 0.75)); cur <- list(); pts <- list()
    for (j in 1:2) {
      vals <- means; vals[[v]] <- q[[j]]; r <- R_of(Xg, vals)
      cur[[j]] <- data.frame(B = exp(Xg) / 1000, R = r$R, level = c("Lower quartile", "Upper quartile")[j])
      inside <- !is.na(r$xstar) && r$xstar >= min(d$X) && r$xstar <= max(d$X)
      eq[[length(eq) + 1]] <- data.frame(stock = code, predictor = v, effect = if (v %in% tl$var) "lateral" else "vertical",
        level = c("lower quartile", "upper quartile")[j], value = q[[j]], equilibrium_kt = exp(r$xstar) / 1000,
        observed_min_kt = exp(min(d$X)) / 1000, observed_max_kt = exp(max(d$X)) / 1000, within_observed = inside)
      if (inside) pts[[j]] <- data.frame(B = exp(r$xstar) / 1000, level = c("Lower quartile", "Upper quartile")[j])
    }
    cur <- do.call(rbind, cur); pts <- do.call(rbind, pts)
    yl <- range(c(d$R, cur$R)); yl <- yl + c(-0.05, 0.22) * diff(yl)
    p <- ggplot() + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
      geom_line(data = cur, aes(B, R, colour = level), linewidth = 0.7) +
      geom_point(data = d, aes(exp(X) / 1000, R), shape = 21, fill = OBS_COL, colour = "white", size = 1.7, stroke = 0.35) +
      { if (!is.null(pts)) geom_point(data = pts, aes(B, 0, colour = level), shape = 21, fill = "white", size = 2.2, stroke = 0.9, show.legend = FALSE) } +
      annotate("text", x = min(cur$B), y = yl[2], label = paste0(letters[k], ")"), hjust = 0, vjust = 1.2, size = 3.4, fontface = "plain") +   # panel letter inside, upper left
      annotate("text", x = max(cur$B), y = yl[2], hjust = 1, vjust = 1.4, size = 2.6,
               label = sprintf("%s, %s (%s effect)", STOCKS[[code]]$name, lab[[v]], if (v %in% tl$var) "lateral" else "vertical")) +
      scale_colour_manual(values = c("Lower quartile" = LOW_COL, "Upper quartile" = HIGH_COL)) +
      scale_x_log10() + coord_cartesian(ylim = yl) +
      labs(x = "Biomass (thousand tons)", y = expression(italic(R)[t]), colour = NULL) + theme_pub()
    panels[[k]] <- p
  }
}
tsv_write(do.call(rbind, eq), file.path(RES, "tables", "predictor_effects_equilibria.txt"))
fig <- wrap_plots(panels, ncol = 2, guides = "collect") & theme(legend.position = "top")   # one key for all the panels
save_fig(fig, "Predictor_effects", width_cm = 18, height_cm = 6.5 * ceiling(length(panels) / 2) + 0.8)
