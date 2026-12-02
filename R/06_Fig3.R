# Figure 3. Complete-trajectory prediction of the selected model of each stock (04_simulations.R).
# Left (a-c): observed total biomass (points) and the median trajectory of the model (line).
#   Dark band = 95% confidence interval from parameter uncertainty. Light band = 95% prediction
#   interval, which adds the residual error of the fit each year (process error).
# Right (d-f): observed against predicted biomass of the same model. Dashed line = 1:1.
# The first year is the initial value given to the model and is not drawn in d-f.
# The key is drawn once, in panel a. Every panel a-c carries the predictors of its model, with
# 'M' the model without predictors. Rows: southern blue whiting (a, d), Patagonian grenadier (b, e)
# and southern hake (c, f).
if (!exists("PROJ")) source(file.path(rprojroot::find_root(rprojroot::has_file("R/config.R")), "R", "config.R"))
source(file.path(PROJ, "R", "lib", "fig_theme.R"))

sel <- tsv_read(file.path(RES, "tables", "selected_models.txt"))
model_label <- function(code) {
  f <- sel$Models[sel$stock == code & sel$role == "selected"]
  v <- unlist(regmatches(f, gregexpr("U|SAMwi|SAMsp|PPT|SST|ENSO", f)))
  paste(c("M", v[order(match(v, c("U", ENV)))]), collapse = " + ")   # U first, then the environmental predictors
}
letter <- function(l) annotate("text", x = -Inf, y = Inf, label = paste0(l, ")"), hjust = -0.7, vjust = 1.5, size = 3.4, fontface = "plain")   # inside, upper left
XLIM <- c(1976, 2021.5)
# The y-axis title is written once per column, in the center panel (as in Figure 2). The other panels keep
# the title in a transparent colour, so the three panels of a column have the same size.
ylab_center <- function(i) theme(axis.title.y = element_text(colour = if (i == 2) "black" else "transparent"))
PT_IN <- 2.0; PT_STROKE <- 0.35                       # observed points: black with a thin white rim
CI_ALPHA <- 0.30; PI_ALPHA <- 0.12                    # bands of the prediction
fy <- function(lim, f) lim[1] + f * diff(lim)         # position as a fraction of the axis range

# key of panel a: rows below the label of the model, in the upper-right corner. The label of the model starts
# at LEG_X in every panel, so it is aligned with the key.
LEG_X <- 2004.5; LEG_W <- 1.6; LEG_T <- 2.3; LEG_S <- 2.2
LEG_F <- c(0.895, 0.845, 0.795, 0.745)
k_obs  <- function(x, y, dy) list(annotate("point", x = x + LEG_W / 2, y = y, shape = 21, fill = OBS_COL, colour = "white", size = PT_IN, stroke = PT_STROKE))
k_line <- function(x, y, dy) list(annotate("segment", x = x, xend = x + LEG_W, y = y, yend = y, colour = PRED_COL, linewidth = 0.9))
k_ci   <- function(x, y, dy) list(annotate("rect", xmin = x, xmax = x + LEG_W, ymin = y - dy, ymax = y + dy, fill = PRED_COL, alpha = CI_ALPHA))
k_pi   <- function(x, y, dy) list(annotate("rect", xmin = x, xmax = x + LEG_W, ymin = y - dy, ymax = y + dy, fill = PRED_COL, alpha = PI_ALPHA))
leg_rows <- function(lim, keys, labs) {
  ys <- fy(lim, LEG_F[seq_along(keys)]); dy <- 0.013 * diff(lim); out <- list()
  for (k in seq_along(keys)) out <- c(out, keys[[k]](LEG_X, ys[k], dy))
  c(out, list(annotate("text", x = LEG_X + LEG_T, y = ys, hjust = 0, vjust = 0.5, size = LEG_S, colour = "grey20", label = labs)))
}

panels <- list()
for (i in seq_along(STOCKS)) {
  code <- names(STOCKS)[i]
  s <- tsv_read(file.path(RES, "models", paste0("sim_", code, ".txt")))
  s <- s[s$role == "selected", ]
  yr <- range(c(s$Sim2.PI.L, s$Sim2.PI.U, s$observed))
  # The y axis of southern hake covers the range of its biomass and does not start at zero.
  ylim <- if (code == "SH") c(yr[1] - 0.04 * diff(yr), yr[2] + 0.16 * diff(yr)) else c(0, yr[2] * 1.14)   # room above for the letter and the key

  panels[[2 * i - 1]] <- ggplot() +
    geom_ribbon(data = s, aes(year, ymin = Sim2.PI.L, ymax = Sim2.PI.U), fill = PRED_COL, alpha = PI_ALPHA) +
    geom_ribbon(data = s, aes(year, ymin = Sim2.CI.L, ymax = Sim2.CI.U), fill = PRED_COL, alpha = CI_ALPHA) +
    geom_line(data = s, aes(year, Sim2), colour = PRED_COL, linewidth = 0.9) +
    geom_point(data = s, aes(year, observed), shape = 21, fill = OBS_COL, colour = "white", size = PT_IN, stroke = PT_STROKE) +
    letter(letters[i]) +
    annotate("text", x = LEG_X, y = fy(ylim, 0.955), label = model_label(code), hjust = 0, vjust = 0.5, size = 2.6) +   # left edge on the left edge of the key
    scale_x_continuous(breaks = seq(1980, 2020, 10)) +
    coord_cartesian(xlim = XLIM, ylim = ylim, expand = FALSE, clip = "off") +
    labs(x = if (i == length(STOCKS)) "Year" else NULL, y = "Biomass (thousand tons)") +
    theme_pub() + ylab_center(i)
  if (i == 1) panels[[1]] <- panels[[1]] +
    leg_rows(ylim, list(k_obs, k_line, k_ci, k_pi), c("Observed", "Predicted", "95% CI (parameters)", "95% PI (+ process)"))

  p <- s[s$year > min(s$year), ]
  rg <- range(c(p$observed, p$Sim2)); lim <- c(rg[1] - 0.05 * diff(rg), rg[2] + 0.14 * diff(rg))   # range of the data, room for the letter
  panels[[2 * i]] <- ggplot(p, aes(Sim2, observed)) +
    geom_abline(slope = 1, intercept = 0, linetype = "22", colour = "grey40", linewidth = 0.4) +
    geom_point(shape = 21, fill = PRED_COL, colour = "white", size = PT_IN, stroke = PT_STROKE, alpha = 0.85) +
    letter(letters[i + 3]) +
    coord_fixed(xlim = lim, ylim = lim, expand = FALSE) +
    labs(x = if (i == length(STOCKS)) "Predicted biomass (thousand tons)" else NULL, y = "Observed biomass (thousand tons)") +
    theme_pub() + ylab_center(i)
}
fig <- wrap_plots(panels, ncol = 2, widths = c(1.6, 1))
save_fig(fig, "Fig_3", width_cm = 18, height_cm = 20)
