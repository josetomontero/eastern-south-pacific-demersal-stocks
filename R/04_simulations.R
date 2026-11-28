# Complete-trajectory simulations of the selected model, of the other models within two AICc
# units and of the model with the exploitation rate only (when it has a finite estimate of C), for each stock.
#
# simula3() gives the model the first observed biomass and predicts the rest of the series.
# Each of 5000 draws of the parameters (multivariate normal with the estimates and their
# covariance matrix) runs its own trajectory.
#   Sim2            median trajectory
#   Sim2.CI.L/U     95% confidence interval from parameter uncertainty
#   Sim2.PI.L/U     95% prediction interval, which adds the residual error of the fit each year
# The simulation predicts one year beyond the last row of the data. That year is observed
# (its biomass defines the last R_t of the fit) and it is written in column `observed`.
#
# Outputs: results/models/sim_SBW.txt, sim_PTG.txt, sim_SH.txt (biomass in thousand t)
#          results/tables/simulation_summary.txt (RMSD and coverage of the intervals)
if (!exists("PROJ")) source(file.path(rprojroot::find_root(rprojroot::has_file("R/config.R")), "R", "config.R"))

to_kt <- c("t" = 1 / 1000, "thousand t" = 1)                 # from the biomass unit of the models to thousand t
summ <- list()
for (code in names(STOCKS)) {
  fit <- readRDS(file.path(RES, "models", paste0("fits_", code, ".rds")))
  k <- to_kt[[STOCKS[[code]]$unit]]
  sims <- list()
  for (id in names(fit$models)) {
    m <- fit$models[[id]]; d <- fit$datas[[id]]; Tn <- nrow(d)
    x <- simula3(d$Xt[1], m, fit$strings[[id]], d$Year, d$Xt, d$V1, d$V2, d$V3, iter = 5000, log = "yes", process_error = TRUE)
    obs <- c(d$Xt, d$Xt[Tn] + d$R[Tn])                       # observed log biomass of years 1 to Tn + 1
    stopifnot(x$years == c(d$Year, max(d$Year) + 1), abs(x$Sim2[1] - obs[1]) < 1e-9)
    role <- if (as.integer(id) == fit$selected) "selected" else if (identical(as.integer(id), as.integer(fit$u_only))) "U only" else "DAICc < 2"
    cols <- c("Sim2", "Sim2.CI.L", "Sim2.CI.U", "Sim2.PI.L", "Sim2.PI.U")
    s <- data.frame(stock = code, ID = as.integer(id), role = role, year = x$years, observed = exp(obs) * k, exp(as.matrix(x[, cols])) * k)
    sims[[id]] <- s
    p <- -1                                                  # the first year is the initial value, not a prediction
    summ[[paste(code, id)]] <- data.frame(stock = code, ID = as.integer(id), role = role, model = as.character(formula(m))[3],
      n_predicted = Tn, RMSD_log = sqrt(sum((obs[p] - x$Sim2[p])^2) / (Tn - 1)),
      cor_obs_pred = cor(obs[p], x$Sim2[p]),
      coverage_CI = mean(obs[p] >= x$Sim2.CI.L[p] & obs[p] <= x$Sim2.CI.U[p]),
      coverage_PI = mean(obs[p] >= x$Sim2.PI.L[p] & obs[p] <= x$Sim2.PI.U[p]),
      sigma = attr(x, "sigma"))
  }
  tsv_write(do.call(rbind, sims), file.path(RES, "models", paste0("sim_", code, ".txt")))
}
summ <- do.call(rbind, summ)
tsv_write(summ, file.path(RES, "tables", "simulation_summary.txt"))
print(summ[, c("stock", "ID", "role", "RMSD_log", "cor_obs_pred", "coverage_CI", "coverage_PI")], row.names = FALSE, digits = 3)
