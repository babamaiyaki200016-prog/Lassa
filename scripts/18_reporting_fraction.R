#!/usr/bin/env Rscript
# Reporting-fraction analysis: can changes in testing effort (suspected cases tested) explain
# the gap between the week 1-30 forecast and the NCDC confirmed counts for weeks 31-50?
# The reporting fraction is made time-varying, rho_t = rho * (s_t / mean(s))^theta, where s_t is the weekly
# number of suspected cases reported by NCDC. theta = 0 is the constant-rho model used earlier;
# theta = 1 makes the reporting fraction proportional to the suspected-case count.
suppressMessages({library(deSolve); library(parallel)})
source("scripts/01_model.R")
sus <- read.csv("data/ncdc_suspected_weekly_2026.csv")
obs <- read.csv("data/ncdc_weekly_2026_wk1_50.csv")$new_confirmed
stopifnot(all(sus$confirmed == obs))
s <- sus$suspected; cfr <- 288/1294; NCORES <- 9; ngm <- 0.6/0.1
OUT <- "output50/"
## ---------- 1. descriptive: testing effort and positivity ----------
per <- function(i) c(weeks=length(i), suspected_mean=mean(s[i]), confirmed_mean=mean(obs[i]), suspected_total=sum(s[i]),
                     confirmed_total=sum(obs[i]), positivity=sum(obs[i])/sum(s[i]))
desc <- rbind(wk1_30=per(1:30), wk31_50=per(31:50), wk1_50=per(1:50), wk6_12=per(6:12))
print(round(desc,3)); write.csv(round(desc,4), paste0(OUT,"reporting_descriptive.csv"))
pt <- prop.test(c(sum(obs[1:30]), sum(obs[31:50])), c(sum(s[1:30]), sum(s[31:50])))
cat(sprintf("Positivity wk1-30 %.3f vs wk31-50 %.3f; prop.test P = %.4f\n", sum(obs[1:30])/sum(s[1:30]), sum(obs[31:50])/sum(s[31:50]), pt$p.value))
ct <- cor.test(s, obs, method="spearman", exact=FALSE); cat(sprintf("Spearman suspected vs confirmed: rho = %.2f, P = %.2g\n", ct$estimate, ct$p.value))
cat(sprintf("Ratio mean suspected wk31-50 / wk1-30 = %.2f\n", mean(s[31:50])/mean(s[1:30])))
write.csv(data.frame(spearman_rho=unname(ct$estimate), spearman_P=ct$p.value, positivity_1_30=sum(obs[1:30])/sum(s[1:30]), positivity_31_50=sum(obs[31:50])/sum(s[31:50]), prop_test_P=pt$p.value, ratio_suspected_mean=mean(s[31:50])/mean(s[1:30]), ratio_confirmed_mean=mean(obs[31:50])/mean(obs[1:30])), paste0(OUT,"reporting_tests.csv"), row.names=FALSE)
## ---------- model A (human-to-human only, seeded, as in the main analysis) ----------
simA <- function(b, ph, am, days) {
  f <- function(t, st, p) with(as.list(st), { bt <- b*(1+am*cos(2*pi*(t-ph)/365)); foi <- bt*(Is+rel_inf_asymp*Ia)/N_pop
    list(c(-foi*S, foi*S-0.1*E, 0.1*(1-asymp_frac)*E-0.1*Is, 0.1*asymp_frac*E-0.1*Ia, 0, 0, 0.1*(1-asymp_frac)*E)) })
  as.data.frame(ode(c(S=N_pop-5,E=5,Is=0,Ia=0,R=0,D=0,Cs=0), seq(-90, days, by=1), f, NULL, method="lsoda"))[91:(90+days+1),]
}
wk <- function(o, a, b) { Cs <- o$Cs; e <- seq(a,b)*7+1; Cs[e]-Cs[e-7] }
nll <- function(mu, k, y) { mu[!is.finite(mu)|mu<1e-6] <- 1e-6; -sum(dnbinom(y, mu=mu, size=k, log=TRUE)) }
wts <- function(nfit, theta) (s/mean(s[1:nfit]))^theta
## Fit A: params b, phase, amp, rho, k [, theta]; weeks 1..nw
fitA <- function(nw, theta=0, free_theta=FALSE) {
  y <- obs[1:nw]; lo <- c(0.3/ngm,0,0.05,0.05,0.3); up <- c(2.5/ngm,365,0.95,0.80,60)
  if (free_theta) { lo <- c(lo,0); up <- c(up,2) }
  fn <- function(p) { th <- if (free_theta) p[6] else theta
    m <- tryCatch(wk(simA(p[1],p[2],p[3],nw*7),1,nw), error=function(e) NULL); if (is.null(m)) return(1e10)
    nll(p[4]*(s[1:nw]/mean(s[1:nw]))^th*m, p[5], y) }
  st <- list(c(.10,0,.3,.3,5),c(.15,30,.3,.2,3),c(.2,45,.4,.15,2),c(.08,10,.2,.5,10),c(.25,340,.5,.1,3),c(.12,355,.45,.08,5),
             c(.265,292,.6,.57,15),c(.17,100,.1,.5,10),c(.17,200,.1,.4,10),c(.05,60,.5,.3,5))
  if (free_theta) st <- lapply(st, function(q) c(q, 1))
  res <- mclapply(st, function(q0) { r <- tryCatch(optim(q0, fn, method="L-BFGS-B", lower=lo, upper=up, control=list(maxit=1500,factr=1e7)), error=function(e) NULL)
    if (is.null(r)) return(NULL); tryCatch(optim(r$par, fn, method="L-BFGS-B", lower=lo, upper=up, control=list(maxit=1500,factr=1e5)), error=function(e) r) }, mc.cores=NCORES)
  res <- Filter(Negate(is.null), res); res[[which.min(sapply(res, `[[`, "value"))]]
}
## ---------- 2. validation: fit weeks 1-30, forecast 31-50 with the realised suspected counts ----------
valid <- list()
for (cfg in list(list(n="constant rho (theta=0)", th=0, fr=FALSE), list(n="rho proportional to suspected (theta=1)", th=1, fr=FALSE),
                 list(n="theta estimated", th=NA, fr=TRUE))) {
  f <- fitA(30, cfg$th, cfg$fr); p <- f$par; th <- if (cfg$fr) p[6] else cfg$th
  m <- wk(simA(p[1],p[2],p[3],350),1,50); mu <- p[4]*(s/mean(s[1:30]))^th*m
  lo95 <- qnbinom(.025, mu=mu, size=p[5]); hi95 <- qnbinom(.975, mu=mu, size=p[5]); inpi <- obs[31:50]>=lo95[31:50] & obs[31:50]<=hi95[31:50]
  cat(sprintf("%-42s R0=%.2f amp=%.2f phase=%.0f rho=%.2f k=%.1f theta=%.2f NLL30=%.1f | wk31-50 predicted %.0f obs %d | in 95%% PI: %d/20\n",
      cfg$n, p[1]/0.1*0.6, p[3], p[2], p[4], p[5], th, f$value, sum(mu[31:50]), sum(obs[31:50]), sum(inpi)))
  valid[[cfg$n]] <- data.frame(model=cfg$n, R0=p[1]/0.1*0.6, amp=p[3], phase=p[2], rho=p[4], k=p[5], theta=th, NLL30=f$value,
      AIC30=2*(5+cfg$fr)+2*f$value, pred_31_50=sum(mu[31:50]), obs_31_50=sum(obs[31:50]), ratio_obs_to_pred=sum(obs[31:50])/sum(mu[31:50]),
      pred_wk50=mu[50], obs_wk50=obs[50], in_PI=sum(inpi))
  if (cfg$th %in% 1 && !cfg$fr) write.csv(data.frame(epi_week=1:50, suspected=s, observed=obs, predicted=round(mu,1), lo95=lo95, hi95=hi95), paste0(OUT,"reporting_validation_theta1.csv"), row.names=FALSE)
}
valid <- do.call(rbind, valid); rownames(valid) <- NULL; write.csv(valid, paste0(OUT,"reporting_validation30.csv"), row.names=FALSE)
## required fall in the reporting fraction: observed / predicted under constant rho
v0 <- valid[1,]; cat(sprintf("Required drop in reporting vs constant-rho forecast: x%.1f (obs/pred = %.4f); observed fall in suspected cases x%.2f\n",
    1/v0$ratio_obs_to_pred, v0$ratio_obs_to_pred, mean(s[31:50])/mean(s[1:30])))
## ---------- 3. Model B (spillover + subcritical human transmission), weeks 1-50, weighted by suspected counts ----------
simB <- function(Rhh, ph, am, lz, days, seed_days=90) {
  b <- Rhh/ngm; z0 <- exp(lz)
  f <- function(t, st, p) with(as.list(st), { sf <- 1+am*cos(2*pi*(t-ph)/365); foi <- b*sf*(Is+rel_inf_asymp*Ia)/N_pop; zt <- z0*sf
    list(c(-foi*S-zt, foi*S+zt-0.1*E, 0.1*(1-asymp_frac)*E-0.1*Is, 0.1*asymp_frac*E-0.1*Ia, 0, 0, 0.1*(1-asymp_frac)*E)) })
  as.data.frame(ode(c(S=N_pop,E=0,Is=0,Ia=0,R=0,D=0,Cs=0), seq(-seed_days, days, by=1), f, NULL, method="lsoda"))[(seed_days+1):(seed_days+days+1),]
}
loB <- c(0,0,0,log(1e-3),0.3); upB <- c(1.8,365,0.95,log(500),60)
fitB <- function(theta, fixRhh=NULL, free_theta=FALSE) {
  # unified optimiser: q = (Rhh?, phase, amp, logz, k, theta?)
  nR <- is.null(fixRhh)
  lo <- c(if (nR) loB[1], loB[2:5], if (free_theta) 0); up <- c(if (nR) upB[1], upB[2:5], if (free_theta) 2)
  unpack <- function(q) { i <- 0; Rhh <- if (nR) { i <- 1; q[1] } else fixRhh; ph <- q[i+1]; am <- q[i+2]; lz <- q[i+3]; k <- q[i+4]
    th <- if (free_theta) q[i+5] else theta; list(Rhh=Rhh, ph=ph, am=am, lz=lz, k=k, th=th) }
  fn <- function(q) { u <- unpack(q); m <- tryCatch(wk(simB(u$Rhh,u$ph,u$am,u$lz,350),1,50), error=function(e) NULL)
    if (is.null(m)) return(1e10); nll((s/mean(s))^u$th*m, u$k, obs) }
  st <- list(c(.5,30,.3,log(10),6),c(.3,40,.4,log(15),6),c(.8,0,.3,log(3),5),c(.1,60,.5,log(20),5),c(.6,350,.3,log(5),5),c(.9,200,.2,log(2),5),c(.4,100,.1,log(10),8))
  st <- lapply(st, function(q) c(if (nR) q[1], q[2:5], if (free_theta) 1))
  res <- mclapply(st, function(q0) { r <- tryCatch(optim(q0, fn, method="L-BFGS-B", lower=lo, upper=up, control=list(maxit=1500,factr=1e7)), error=function(e) NULL)
    if (is.null(r)) return(NULL); tryCatch(optim(r$par, fn, method="L-BFGS-B", lower=lo, upper=up, control=list(maxit=1500,factr=1e5)), error=function(e) r) }, mc.cores=NCORES)
  res <- Filter(Negate(is.null), res); b <- res[[which.min(sapply(res, `[[`, "value"))]]; c(b, list(u=unpack(b$par))) }
resB <- list()
for (cfg in list(list(n="constant rho (theta=0)", th=0, fr=FALSE), list(n="rho proportional to suspected (theta=1)", th=1, fr=FALSE), list(n="theta estimated", th=NA, fr=TRUE))) {
  f <- fitB(cfg$th, NULL, cfg$fr); u <- f$u; npar <- 5 + cfg$fr
  # profile on Rhh at 0.9 and 1.0 for the subcritical test
  pr <- sapply(c(0.9, 1.0), function(R) fitB(if (cfg$fr) NA else cfg$th, R, cfg$fr)$value)
  cat(sprintf("ModelB %-40s Rhh=%.2f amp=%.2f phase=%.0f k=%.1f theta=%.2f NLL=%.1f AIC=%.1f | LR(Rhh=0.9)=%.1f LR(Rhh=1.0)=%.1f\n",
      cfg$n, u$Rhh, u$am, u$ph, u$k, u$th, f$value, 2*npar+2*f$value, 2*(pr[1]-f$value), 2*(pr[2]-f$value)))
  resB[[cfg$n]] <- data.frame(model=cfg$n, Rhh=u$Rhh, amp=u$am, phase=u$ph, spill_per_day=exp(u$lz), k=u$k, theta=u$th, NLL=f$value,
      AIC=2*npar+2*f$value, LR_Rhh0.9=2*(pr[1]-f$value), LR_Rhh1.0=2*(pr[2]-f$value))
}
resB <- do.call(rbind, resB); rownames(resB) <- NULL; write.csv(resB, paste0(OUT,"reporting_modelB50.csv"), row.names=FALSE)
cat("DONE\n")
