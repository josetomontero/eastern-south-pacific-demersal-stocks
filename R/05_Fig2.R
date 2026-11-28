# Figure 2. Left (a-c): total biomass of each stock (points) and its exploitation rate (red
# line, right axis). Right (d-h): Southern Annular Mode of winter and of spring, anomaly of the
# Nino 3.4 sea surface temperature (dotted lines at +0.5 and -0.5 C), anomaly of the precipitation
# of southern Chile and sea surface temperature of the fishing region.
# The upper limit of every panel leaves room for its letter.
# The environmental panels show the annual values, joined by an interpolating spline. The models
# use the smoothed series (01_smooth_climate.R, results/figs/climate_smoothing.png).
#   ENSO anomaly: annual mean minus the mean of 1981-2010.
#   PPT anomaly: (annual value - mean) / standard deviation, over 1901-2021.
if (!exists("PROJ")) source(file.path(rprojroot::find_root(rprojroot::has_file("R/config.R")), "R", "config.R"))
source(file.path(PROJ, "R", "lib", "fig_theme.R"))

YEARS <- 1977:2020
letter <- function(l) annotate("text", x = -Inf, y = Inf, label = paste0(l, ")"), hjust = -0.7, vjust = 1.5, size = 3.4, fontface = "plain")
theme_fig2 <- theme_pub() + theme(legend.position = "none", plot.margin = margin(3, 6, 1, 3))

# ---- stocks -------------------------------------------------------------------------------
left <- list()
for (i in seq_along(STOCKS)) {
  code <- names(STOCKS)[i]
  d <- tsv_read(file.path(PROJ, "data", "derived", paste0(code, "_dataset.txt")))
  d$B <- d$biomass_t / 1000
  k <- max(d$B) / max(d$U)                                   # scale of the right axis
  left[[i]] <- ggplot(d, aes(year)) +
    geom_line(aes(y = B), colour = "black", alpha = 0.5, linewidth = 0.5) +
    geom_point(aes(y = B), shape = 21, fill = "black", colour = "white", size = 1.9, stroke = 0.5) +
    geom_line(aes(y = U * k), colour = rgb(1, 0, 0, 0.8), linewidth = 0.4) +
    letter(letters[i]) +
    scale_y_continuous(name = if (i == 2) "Biomass (thousand tons)" else "", expand = expansion(mult = c(0.05, 0.16)),
                       sec.axis = sec_axis(~ . / k, name = if (i == 2) "Exploitation rate" else "")) +
    scale_x_continuous(limits = range(YEARS), breaks = seq(1980, 2020, 10)) +
    labs(x = if (i == length(STOCKS)) "Year" else "") + theme_fig2
}

# ---- environment --------------------------------------------------------------------------
env_df <- function(year, value) {                           # interpolating spline, positive and negative parts
  ok <- year %in% YEARS & is.finite(value)
  sp <- spline(year[ok], value[ok])
  data.frame(Year = sp$x, Value = sp$y, pos = pmax(sp$y, 0), neg = pmin(sp$y, 0))
}
area_panel <- function(df, ylab, lim, brk, col_pos, col_neg, alpha, l, last = FALSE, thresholds = FALSE) {
  ggplot(df, aes(Year)) +
    geom_area(aes(y = pos), fill = col_pos, alpha = alpha) +
    geom_area(aes(y = neg), fill = col_neg, alpha = alpha) +
    geom_line(aes(y = Value), colour = "black", linewidth = 0.25) +
    geom_hline(yintercept = 0, linewidth = 0.1, colour = "grey") +
    { if (thresholds) geom_hline(yintercept = c(-0.5, 0.5), linetype = 3, linewidth = 0.2, colour = "black") } +
    letter(l) +
    scale_y_continuous(labels = function(x) sprintf("%.1f", x), limits = lim, breaks = brk) +
    scale_x_continuous(limits = range(YEARS), breaks = seq(1980, 2020, 10)) +
    labs(x = if (last) "Year" else "", y = ylab) + theme_fig2
}
sam  <- tsv_read(file.path(PROJ, "data", "climate", "SAM_seasonal_Marshall.txt"))
enso <- tsv_read(file.path(PROJ, "data", "climate", "enso34.txt"))
ppt  <- tsv_read(file.path(PROJ, "data", "derived", "PPT_southern_Chile_raw.txt"))
sst  <- tsv_read(file.path(PROJ, "data", "derived", "SST_fishing_region_raw.txt"))
enso_an <- enso$ENSO34 - mean(enso$ENSO34[enso$Year >= 1981 & enso$Year <= 2010])
ppt_an  <- (ppt$PPT - mean(ppt$PPT)) / sd(ppt$PPT)
sst_df  <- env_df(sst$year, sst$SST)

right <- list(
  area_panel(env_df(sam$Year, sam$WIN), "SAM winter", c(-5, 6.5), c(-5, -2.5, 0, 2.5, 5), "orangered", "royalblue", 0.7, "d"),
  area_panel(env_df(sam$Year, sam$SPR), "SAM spring", c(-5, 6.5), c(-5, -2.5, 0, 2.5, 5), "orangered", "royalblue", 0.7, "e"),
  area_panel(env_df(enso$Year, enso_an), "ENSO 3.4 (°C)", c(-1.6, 2.1), c(-1, 0, 1), "red", "blue", 0.5, "f", thresholds = TRUE),
  area_panel(env_df(ppt$year, ppt_an), "PPT", c(-2.8, 3.6), -2:3, rgb(1, 0.7, 1), "lightblue", 0.8, "g"),
  ggplot(sst_df, aes(Year, Value)) + geom_line(colour = "red", linewidth = 0.8, alpha = 0.5) + letter("h") +
    scale_y_continuous(labels = function(x) sprintf("%.1f", x), limits = range(sst_df$Value) + c(-0.05, 0.2)) +
    scale_x_continuous(limits = range(YEARS), breaks = seq(1980, 2020, 10)) +
    labs(x = "Year", y = "SST (°C)") + theme_fig2)
stopifnot(abs(range(env_df(sam$Year, sam$WIN)$Value)) <= 5, abs(range(env_df(sam$Year, sam$SPR)$Value)) <= 5,
          abs(range(env_df(enso$Year, enso_an)$Value)) <= 1.6, abs(range(env_df(ppt$year, ppt_an)$Value)) <= 2.8)

fig <- wrap_plots(wrap_plots(left, ncol = 1), wrap_plots(right, ncol = 1), ncol = 2)
save_fig(fig, "Fig_2", width_cm = 18, height_cm = 17)
