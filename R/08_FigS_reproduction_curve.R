# Figure of the appendix: vertical and lateral effects on the reproduction curve
# (Royama 2021, equations 4.8 and 4.9). Illustrative values, not fitted.
#   R_t = (Rm + eps_t) - exp[(C + zeta_t) + X_t]
# (a) Vertical effect: eps_t changes Rm and moves the curve up or down.
# (b) Lateral effect: zeta_t changes C and moves the curve along the X axis without changing
#     its shape. The equilibrium X* (R = 0) moves in both cases. The arrow of (a) shows the
#     vertical shift of the curve. The arrow of (b) lies on the R = 0 line and shows the change
#     of the equilibrium.
# Output: results/figs/Reproduction_curve_effects.png
if (!exists("PROJ")) source(file.path(rprojroot::find_root(rprojroot::has_file("R/config.R")), "R", "config.R"))
source(file.path(PROJ, "R", "lib", "fig_theme.R"))

RM <- 0.6; C0 <- -3
curve_df <- function(eps, zeta, lab) { X <- seq(0, 4.2, length.out = 300); data.frame(X = X, R = RM + eps - exp(C0 + zeta + X), curve = lab) }
xstar <- function(eps, zeta) log(RM + eps) - (C0 + zeta)
letter <- function(l) annotate("text", x = -Inf, y = Inf, label = paste0(l, ")"), hjust = -0.7, vjust = 1.5, size = 3.4, fontface = "plain")
panel <- function(curves, pts, l, eq, arrow_df) {
  ggplot(curves, aes(X, R, linetype = curve)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_line(colour = "black", linewidth = 0.6) +
    geom_segment(data = arrow_df, aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE, colour = PRED_COL,
                 arrow = arrow(length = unit(0.15, "cm"), ends = "both"), linewidth = 0.5) +
    geom_point(data = pts, aes(X, 0), inherit.aes = FALSE, shape = 21, fill = "white", size = 1.8) +
    annotate("text", x = 4.1, y = 0.74, label = eq, parse = TRUE, hjust = 1, size = 3) +
    letter(l) + scale_linetype_manual(values = c("solid", "22"), guide = "none") +
    coord_cartesian(xlim = c(0, 4.2), ylim = c(-0.55, 0.85), expand = FALSE) +
    labs(x = expression(italic(X)[t]), y = expression(italic(R)[t])) + theme_pub()
}
a <- panel(rbind(curve_df(0, 0, "1"), curve_df(-0.3, 0, "2")), data.frame(X = c(xstar(0, 0), xstar(-0.3, 0))), "a",
           "italic(R)[t] == (italic(R)[m] + epsilon[t]) - exp*'['*italic(C) + italic(X)[t]*']'",
           data.frame(x = 0.5, xend = 0.5, y = RM - 0.3 - exp(C0 + 0.5), yend = RM - exp(C0 + 0.5)))
b <- panel(rbind(curve_df(0, 0, "1"), curve_df(0, 0.8, "2")), data.frame(X = c(xstar(0, 0), xstar(0, 0.8))), "b",
           "italic(R)[t] == italic(R)[m] - exp*'['*(italic(C) + zeta[t]) + italic(X)[t]*']'",
           data.frame(x = xstar(0, 0.8) + 0.07, xend = xstar(0, 0) - 0.07, y = 0, yend = 0))   # on the R = 0 line, between the two equilibria
save_fig(wrap_plots(a, b, ncol = 2), "Reproduction_curve_effects", width_cm = 16, height_cm = 7.5)
