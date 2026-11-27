# Shared figure styling and export helpers (ggplot2).
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

OBS_COL  <- "black"
PRED_COL <- "#C0392B"   # predicted trajectories and their bands

theme_pub <- function(base_size = 9) {
  theme_classic(base_size = base_size) +
    theme(axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
          axis.ticks.length = unit(0.12, "cm"),
          axis.title = element_text(size = base_size), axis.text = element_text(size = base_size - 1, colour = "black"),
          legend.text = element_text(size = base_size - 1.5), legend.title = element_blank(),
          legend.key.size = unit(0.35, "cm"), legend.background = element_blank(),
          plot.tag = element_text(size = base_size), plot.tag.position = c(0.01, 0.99),
          plot.margin = margin(4, 6, 2, 2))
}

# Journal figure sizes: max 18 cm wide x 22 cm tall. Figures are written as PNG at 600 dpi only.
save_fig <- function(plot, name, width_cm, height_cm, dir = file.path(RES, "figs")) {
  ggsave(file.path(dir, paste0(name, ".png")), plot, width = width_cm, height = height_cm, units = "cm", dpi = 600, bg = "white")
  cat("wrote", paste0(name, ".png"), "in", sub(paste0(PROJ, "/"), "", dir, fixed = TRUE), "\n")
}
