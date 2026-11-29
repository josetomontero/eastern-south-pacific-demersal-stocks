# Figure 4: biomass predicted from 2010 under scenarios of climate and fishing.
#
# Aim. To show, in biomass, how much the megadrought and the fishing pressure of the last decade
# weighed on each stock. The best model of each stock (Table 1) is run again with one input changed
# from 2010, the first year of the megadrought. It is a simulation over the observed years with the
# fitted model, not a forecast.
#
# Method. simula3(), as for Figure 3: 5000 draws of the parameters from a multivariate normal
# distribution with the estimates and their covariance matrix. Each draw runs its trajectory from
# the first observed biomass, X_t+1 = X_t + R_t, with the predictors of each year. The line is the
# median of the draws. Scenarios, each with one input changed from 2010 on:
#   no megadrought      precipitation at its mean before 2010 (fishing and the other predictors as observed)
#   half exploitation   exploitation rate multiplied by 0.5 (climate as observed)
#   no fishing          exploitation rate equal to zero (climate as observed)
# The same seed gives the same parameter draws to every run, so the change of a scenario is
# computed draw by draw: biomass of the last year in the scenario over biomass of the last year with
# the observed fishing and climate. Its 95% interval is the 2.5% and 97.5% quantiles over the draws.
#
# Checks written to the table: whether the exploitation rate of a scenario and the biomass it
# reaches lie within the values observed in the stock, and the same effects with the other
# models within two AICc units of the lowest AICc.
#
# Panels a-c have the axes, limits and points of Figure 3. Panels d-f give the change of the
# biomass of the last year, on a shared logarithmic axis labeled in percent.
# Outputs: results/figs/Fig_4.png
#          results/tables/scenario_trajectories.txt
#          results/tables/scenario_effects.txt
if (!exists("PROJ")) source(file.path(rprojroot::find_root(rprojroot::has_file("R/config.R")), "R", "config.R"))
source(file.path(PROJ, "R", "lib", "fig_theme.R"))

START <- 2010
LEV <- c("Actual fishing and climate", "No megadrought from 2010", "Half the exploitation rate from 2010", "No fishing from 2010")
SC <- c("No megadrought", "Half exploitation", "No fishing")
BLUE <- "#2a78d6"; GREEN <- "#1baf7a"
COLS <- setNames(c(PRED_COL, BLUE, GREEN, GREEN), LEV); LTY <- setNames(c("solid", "solid", "42", "solid"), LEV); LWD <- setNames(c(0.9, 0.7, 0.7, 0.7), LEV)
XLIM <- c(1976, 2021.5); PT_IN <- 2.0; PT_STROKE <- 0.35                    # as in Figure 3
letter <- function(l) annotate("text", x = -Inf, y = Inf, label = paste0(l, ")"), hjust = -0.7, vjust = 1.5, size = 3.4, fontface = "plain")
ylab_centre <- function(i) theme(axis.title.y = element_text(colour = if (i == 2) "black" else "transparent"))
fy <- function(lim, f) lim[1] + f * diff(lim)

# Scenarios of one fitted model. Returns the median trajectories and the change of the last year.
scenarios <- function(code, id, fit) {
  m <- fit$models[[id]]; d <- fit$datas[[id]]
  ds <- tsv_read(file.path(PROJ, "data", "derived", paste0(code, "_dataset.txt"))); ds <- ds[ds$year %in% d$Year, ]
  stopifnot(all(abs(d$V1 - ds$U) < 1e-12))                                  # V1 is the exploitation rate
  vp <- c("V2", "V3")[c(all(abs(d$V2 - ds$PPT) < 1e-9), all(abs(d$V3 - ds$PPT) < 1e-9))]; stopifnot(length(vp) == 1)   # the predictor that is precipitation
  run <- function(dd) simula3(dd$Xt[1], m, fit$strings[[id]], dd$Year, dd$Xt, dd$V1, dd$V2, dd$V3, iter = 5000, log = "yes", process_error = TRUE, keep_draws = TRUE)
  late <- d$Year >= START
  nd <- d; nd[[vp]][late] <- mean(d[[vp]][!late]); hd <- d; hd$V1[late] <- 0.5 * d$V1[late]; zd <- d; zd$V1[late] <- 0
  r <- list(a = run(d), b = run(nd), c = run(hd), z = run(zd))
  traj <- data.frame(stock = code, ID = as.integer(id), year = r$a$years, actual = exp(r$a$Sim2) / 1000, no_megadrought = exp(r$b$Sim2) / 1000,
                     half_exploitation = exp(r$c$Sim2) / 1000, no_fishing = exp(r$z$Sim2) / 1000)
  n <- nrow(traj); da <- attr(r$a, "draws")[n, ]
  obsB <- exp(c(d$Xt, d$Xt[nrow(d)] + d$R[nrow(d)])) / 1000
  eff <- do.call(rbind, lapply(seq_along(SC), function(k) {
    x <- r[[k + 1]]; ratio <- exp(attr(x, "draws")[n, ] - da); B <- exp(x$Sim2[n]) / 1000; u <- list(d$V1, hd$V1, zd$V1)[[k]][late]
    data.frame(stock = code, ID = as.integer(id), last_year = traj$year[n], scenario = SC[k], biomass_kt = B, biomass_actual_kt = traj$actual[n],
               change_pct = 100 * (B / traj$actual[n] - 1), lower_pct = 100 * (quantile(ratio, 0.025) - 1), upper_pct = 100 * (quantile(ratio, 0.975) - 1),
               U_within_observed = min(u) >= min(d$V1) - 1e-12, biomass_within_observed = B <= max(obsB) & B >= min(obsB))
  }))
  rownames(eff) <- NULL
  list(traj = traj, eff = eff, obs = obsB)
}

left <- list(); right <- list(); TR <- list(); EF <- list()
for (i in seq_along(STOCKS)) {
  code <- names(STOCKS)[i]; st <- STOCKS[[code]]
  fit <- readRDS(file.path(RES, "models", paste0("fits_", code, ".rds")))
  sel <- scenarios(code, as.character(fit$selected), fit)
  s <- tsv_read(file.path(RES, "models", paste0("sim_", code, ".txt"))); s <- s[s$role == "selected", ]
  w <- sel$traj; w$obs <- s$observed; stopifnot(max(abs(w$actual - s$Sim2)) < 1e-6)                 # the predicted trajectory of Figure 3
  TR[[code]] <- cbind(w[, c("stock", "ID", "year")], observed = w$obs, w[, c("actual", "no_megadrought", "half_exploitation", "no_fishing")])
  EF[[code]] <- cbind(role = "selected", sel$eff)
  for (id in setdiff(as.character(fit$near), as.character(fit$selected)))                           # the other models within two AICc units
    EF[[paste(code, id)]] <- cbind(role = "DAICc < 2", scenarios(code, id, fit)$eff)

  n <- nrow(w); from <- w$year >= START
  long <- rbind(data.frame(year = w$year, B = w$actual, sc = LEV[1]), data.frame(year = w$year[from], B = w$no_megadrought[from], sc = LEV[2]),
                data.frame(year = w$year[from], B = w$half_exploitation[from], sc = LEV[3]), data.frame(year = w$year[from], B = w$no_fishing[from], sc = LEV[4]))
  long$sc <- factor(long$sc, levels = LEV)
  yr <- range(c(s$Sim2.PI.L, s$Sim2.PI.U, s$observed))
  ylim <- if (code == "SH") c(yr[1] - 0.04 * diff(yr), yr[2] + 0.16 * diff(yr)) else c(0, yr[2] * 1.14)   # the limits of Figure 3
  stopifnot(max(long$B) < ylim[2])
  left[[i]] <- ggplot() +
    annotate("rect", xmin = START, xmax = XLIM[2], ymin = ylim[1], ymax = ylim[2], fill = "grey90") +
    annotate("text", x = (START + XLIM[2]) / 2, y = fy(ylim, 0.955), label = "Megadrought", hjust = 0.5, vjust = 0.5, size = 2.6, colour = "grey25") +   # centered in its band
    geom_ribbon(data = w[from, ], aes(year, ymin = pmin(actual, no_megadrought), ymax = pmax(actual, no_megadrought)), fill = BLUE, alpha = 0.30) +
    geom_line(data = long[long$sc != LEV[1], ], aes(year, B, colour = sc, linetype = sc, linewidth = sc)) +
    geom_line(data = long[long$sc == LEV[1], ], aes(year, B, colour = sc, linetype = sc, linewidth = sc)) +
    geom_point(data = w, aes(year, obs, shape = "Observed biomass"), fill = OBS_COL, colour = "white", size = PT_IN, stroke = PT_STROKE) +
    letter(letters[i]) + annotate("text", x = 1979.6, y = fy(ylim, 0.955), label = st$name, hjust = 0, vjust = 0.5, size = 2.6) +
    scale_colour_manual(values = COLS, drop = FALSE, name = "Predicted biomass with") + scale_linetype_manual(values = LTY, drop = FALSE, name = "Predicted biomass with") +
    scale_linewidth_manual(values = LWD, drop = FALSE, name = "Predicted biomass with") + scale_shape_manual(values = c("Observed biomass" = 21), name = NULL) +
    scale_x_continuous(breaks = seq(1980, 2020, 10)) + coord_cartesian(xlim = XLIM, ylim = ylim, expand = FALSE, clip = "off") +
    guides(shape = guide_legend(order = 1, override.aes = list(size = 2.2)), colour = guide_legend(order = 2, nrow = 2, byrow = TRUE),
           linetype = guide_legend(order = 2, nrow = 2, byrow = TRUE), linewidth = guide_legend(order = 2, nrow = 2, byrow = TRUE)) +
    labs(x = if (i == length(STOCKS)) "Year" else NULL, y = "Biomass (thousand tons)") + theme_pub() + ylab_centre(i)

  e <- sel$eff; e$sc <- factor(e$scenario, levels = rev(SC)); e$ratio <- 1 + e$change_pct / 100; e$lo <- 1 + e$lower_pct / 100; e$hi <- 1 + e$upper_pct / 100
  e$col <- c(BLUE, GREEN, GREEN); e$fillc <- c(BLUE, "white", GREEN); e$lab <- sub("-", "−", sprintf("%+.0f%%", e$change_pct))
  right[[i]] <- ggplot(e, aes(ratio, sc)) +
    geom_vline(xintercept = 1, colour = "grey40", linewidth = 0.4, linetype = "22") +
    geom_segment(aes(x = 1, xend = ratio, yend = sc), colour = e$col, linewidth = 0.7) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.16, colour = "grey20", linewidth = 0.35) +
    geom_point(shape = 21, colour = e$col, fill = e$fillc, size = 2.4, stroke = 0.8) +
    geom_text(aes(label = lab, x = ifelse(ratio > 1, hi * 1.12, lo / 1.12), hjust = ifelse(ratio > 1, 0, 1)), size = 2.6, colour = "#0b0b0b") +
    annotate("text", x = 0.19, y = 3.85, label = paste0(letters[i + 3], ")"), hjust = 0, vjust = 1, size = 3.4) +
    scale_x_log10(breaks = c(0.5, 1, 2.5, 10), labels = c("−50%", "0%", "+150%", "+900%"), limits = c(0.17, 30), expand = c(0, 0)) +
    scale_y_discrete(expand = expansion(add = c(0.75, 0.95))) + coord_cartesian(clip = "off") +
    labs(x = if (i == length(STOCKS)) "Change in the biomass of the last year, relative to\nthe prediction with actual fishing and climate" else NULL, y = NULL) +
    theme_pub() + theme(axis.title.x = element_text(size = 8, hjust = 1), axis.text.x = element_text(size = 7))
}
panels <- list(); for (i in 1:3) { panels[[2 * i - 1]] <- left[[i]]; panels[[2 * i]] <- right[[i]] }
fig <- wrap_plots(panels, ncol = 2, widths = c(1.6, 1), guides = "collect") &
  theme(legend.position = "top", legend.box = "horizontal", legend.text = element_text(size = 7.5), legend.title = element_text(size = 7.5),
        legend.key.width = unit(0.85, "cm"), legend.key.height = unit(0.34, "cm"), legend.margin = margin(0, 4, 0, 4), legend.box.margin = margin(0, 0, 2, 0))
save_fig(fig, "Fig_4", width_cm = 18, height_cm = 21.4)
tsv_write(do.call(rbind, TR), file.path(RES, "tables", "scenario_trajectories.txt"))
ef <- do.call(rbind, EF); rownames(ef) <- NULL
tsv_write(ef, file.path(RES, "tables", "scenario_effects.txt"))
print(ef, row.names = FALSE, digits = 3)
