suppressMessages(library(deSolve)); source("scripts/01_model.R")
fit <- readRDS("output/fit_point.rds")
sim <- run_seir_seeded(fit$beta0, fit$phase, fit$amp, fit$cfr, days=50*7, dt=1, seed_days_before=90, E0_seed=5)
Cs <- sim$Cs[91:nrow(sim)]; e <- seq(7,350,by=7)+1; s <- e-7
pred <- fit$rho*(Cs[e]-Cs[s])
# weeks 31-50 read from NCDC week-50 sitrep Figure 1 (approximate, +/-1); sums to 294 = 1294-1000 reported cumulative
obs <- c(18,4,14,21,18,14,17,16,13,13,10,7,9,13,18,22,20,20,16,12)
cat("sum obs 31-50:", sum(obs), " (cumulative difference 1294-1000 = 294)\n")
p <- pred[31:50]; cat("pred weeks 31-50:", round(p), "\nsum pred:", round(sum(p)), "\n")
cat("pred wk50:", round(pred[50]),"obs 12\n")
true_cum <- N_pop - sim$S[nrow(sim)]
cat("model cumulative reported cases by wk50:", round(fit$rho*Cs[length(Cs)]), " observed 1294\n")
cat("model cum deaths wk50:", round(sim$D[nrow(sim)]), " observed 288\n")
write.csv(data.frame(epi_week=31:50, observed_approx=obs, predicted=round(p,1)),"output/oos_weeks31_50.csv",row.names=FALSE)
