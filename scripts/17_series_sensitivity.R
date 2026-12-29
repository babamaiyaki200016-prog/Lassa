suppressMessages({library(deSolve); library(parallel)})
src <- readLines("scripts/15_spillover_model.R"); i <- grep("^## 1. validation", src); eval(parse(text=src[1:(i-1)]))
dat <- read.csv("data/ncdc_weekly_2026_wk1_50.csv")
series <- list(weekly_reports = dat$new_confirmed,
               chart_revised = c(dat$new_confirmed[1:30], dat$chart_read_wk50_report[31:50]),
               cumulative_difference = c(dat$new_confirmed[1:30], dat$cum_difference[31:50]))
res <- do.call(rbind, lapply(names(series), function(n) { obs <<- as.numeric(series[[n]])
  f30 <- fit_model(30); f50 <- fit_model(50); P <- f50$par
  prof <- sapply(c(0.9,1.0), function(R) fit_model(50, starts=list(P), fixRhh=R)$value) 
  data.frame(series=n, obs_sum_31_50=sum(obs[31:50]), Rhh=P[1], phase=P[2], amp=P[3], z0=exp(P[4]), k=P[5], NLL=f50$value, LR_Rhh_0.9=2*(prof[1]-f50$value), LR_Rhh_1.0=2*(prof[2]-f50$value), Rhh_fit30=f30$par[1]) }))
print(res); write.csv(res, "output50/series_sensitivity.csv", row.names=FALSE)
