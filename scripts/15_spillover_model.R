#!/usr/bin/env Rscript
# Extended model: seasonally forced spillover (zoonotic) force of infection + human-to-human transmission.
# rho is fixed at 1 (confirmed-equivalent scale): in the near-linear regime rho and the spillover rate enter
# as a product, so R_hh, phase, amplitude and k are unaffected by the choice of rho; true infections = confirmed / rho.
suppressMessages({library(deSolve); library(parallel)})
source("scripts/01_model.R")
dat <- read.csv("data/ncdc_weekly_2026_wk1_50.csv"); obs <- dat$new_confirmed
cfr <- 288/1294; NCORES <- 9; ngm <- 0.6/0.1
OUT <- "output50/"
sim_cs <- function(Rhh, ph, am, lz, days, seed_days=90, E0=0, bmult=1, zmult=1, mstart=Inf) {
  b <- Rhh/ngm; z0 <- exp(lz)
  f <- function(t, s, p) with(as.list(s), {
    on <- t >= mstart
    bt <- b*(1+am*cos(2*pi*(t-ph)/365))*(if (on) bmult else 1)
    zt <- z0*(1+am*cos(2*pi*(t-ph)/365))*(if (on) zmult else 1)
    foi <- bt*(Is+rel_inf_asymp*Ia)/N_pop
    dE <- foi*S + zt - 0.1*E                      # spillover as exposures/day (S ~ N)
    list(c(-foi*S - zt, dE, 0.1*(1-asymp_frac)*E - 0.1*Is, 0.1*asymp_frac*E - 0.1*Ia, 0, 0, 0.1*(1-asymp_frac)*E)) })
  st <- c(S=N_pop-E0,E=E0,Is=0,Ia=0,R=0,D=0,Cs=0)
  as.data.frame(ode(st, seq(-seed_days, days, by=1), f, NULL, method="lsoda"))[(seed_days+1):(seed_days+days+1),]
}
wk <- function(o, a, b) { Cs <- o$Cs; e <- (seq(a,b)*7)+1; Cs[e]-Cs[e-7] }
nll <- function(mu, k, y) { mu[!is.finite(mu)|mu<1e-6] <- 1e-6; -sum(dnbinom(y, mu=mu, size=k, log=TRUE)) }
lo <- c(0,0,0.0,log(1e-3),0.3); up <- c(1.8,365,0.95,log(500),60)
fit_model <- function(nw, starts=NULL, fixRhh=NULL) {
  y <- obs[1:nw]; days <- nw*7
  full <- function(q) if (is.null(fixRhh)) q else c(fixRhh, q)
  fn <- function(q) { p <- full(q)
    w <- tryCatch(wk(sim_cs(p[1],p[2],p[3],p[4],days),1,nw), error=function(e) NULL); if (is.null(w)) return(1e10); nll(w,p[5],y) }
  if (is.null(starts)) starts <- list(c(.5,30,.3,log(10),6),c(.3,40,.4,log(15),6),c(.8,0,.3,log(3),5),c(.1,60,.5,log(20),5),c(.6,350,.3,log(5),5),c(.9,200,.2,log(2),5),c(.4,100,.1,log(10),8))
  l <- lo; u <- up; idx <- if (is.null(fixRhh)) 1:5 else 2:5
  best <- NULL
  for (s in starts) { q0 <- unname(s[idx])
    r <- tryCatch(optim(q0, fn, method="L-BFGS-B", lower=l[idx], upper=u[idx], control=list(maxit=1500,factr=1e7)), error=function(e) NULL)
    if (!is.null(r)) { r2 <- tryCatch(optim(r$par,fn,method="L-BFGS-B",lower=l[idx],upper=u[idx],control=list(maxit=1500,factr=1e5)),error=function(e) r)
      if (is.null(best)||r2$value<best$value) best <- r2 } }
  best$par <- full(best$par); names(best$par) <- c("Rhh","phase","amp","logz","k"); best
}
## 1. validation: fit weeks 1-30, forecast 31-50
f30 <- fit_model(30); p <- f30$par; cat("FIT30:", round(p,3), "NLL", f30$value, "\n")
o <- sim_cs(p[1],p[2],p[3],p[4],350); mu <- wk(o,1,50)
pi_lo <- qnbinom(.025, mu=mu, size=p[5]); pi_hi <- qnbinom(.975, mu=mu, size=p[5])
val <- data.frame(epi_week=1:50, observed=obs, predicted=round(mu,1), lo95=pi_lo, hi95=pi_hi)
write.csv(val, paste0(OUT,"spill_validation30.csv"), row.names=FALSE)
cat(sprintf("VALID spill: pred sum wk31-50 = %.0f vs obs %d; coverage of 95%% PI wk31-50 = %.2f; pred NLL wk31-50 = %.1f\n", sum(mu[31:50]), sum(obs[31:50]), mean(obs[31:50]>=pi_lo[31:50]&obs[31:50]<=pi_hi[31:50]), nll(mu[31:50],p[5],obs[31:50])))
## 1b. 30-week profile over R_hh, and out-of-sample forecast from each constrained fit
g30 <- c(0.1,0.3,0.5,0.7,0.9,1.1,1.3,1.58)
p30 <- do.call(rbind, mclapply(g30, function(R) { r <- fit_model(30, starts=list(c(R,30,.3,log(10),6),c(R,40,.4,log(15),6),c(R,300,.3,log(3),6),c(R,100,.2,log(8),6)), fixRhh=R)
  q <- r$par; o <- sim_cs(q[1],q[2],q[3],q[4],350); m <- wk(o,1,50)
  data.frame(R_hh=R, NLL30=r$value, pred_sum_31_50=sum(m[31:50]), pred_wk50=m[50], predNLL_31_50=nll(m[31:50],q[5],obs[31:50]), amp=q[3], phase=q[2], k=q[5]) }, mc.cores=NCORES))
p30$LR30 <- 2*(p30$NLL30-min(p30$NLL30)); print(p30); write.csv(p30, paste0(OUT,"spill_profile_Rhh30_forecast.csv"), row.names=FALSE)
## 2. fit weeks 1-50
f50 <- fit_model(50); P <- f50$par; cat("FIT50:", round(P,3), "NLL", f50$value, "\n")
o50 <- sim_cs(P[1],P[2],P[3],P[4],350); fitted <- wk(o50,1,50)
write.csv(data.frame(epi_week=1:50, observed=obs, fitted=round(fitted,2), pearson=round((obs-fitted)/sqrt(fitted+fitted^2/P[5]),2)), paste0(OUT,"spill_fit50.csv"), row.names=FALSE)
cat("Pearson SS:", sum((obs-fitted)^2/(fitted+fitted^2/P[5])), " within +-2:", sum(abs((obs-fitted)/sqrt(fitted+fitted^2/P[5]))<=2), "/50\n")
cat("AIC", 2*5+2*f50$value, "BIC", 5*log(50)+2*f50$value, "\n")
saveRDS(list(par=P,nll=f50$value), paste0(OUT,"spill_fit50.rds"))
## 3. profile likelihood over R_hh (weeks 1-50)
grid <- c(0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0,1.1,1.2,1.4,1.6)
prof <- do.call(rbind, mclapply(grid, function(R) { r <- fit_model(50, starts=list(P,c(.5,30,.3,log(10),6),c(.3,40,.4,log(15),6)), fixRhh=R)
  data.frame(R_hh=R, NLL=r$value, phase=r$par[2], amp=r$par[3], spill_per_day=exp(r$par[4]), k=r$par[5]) }, mc.cores=NCORES))
prof$LR <- 2*(prof$NLL-min(prof$NLL)); print(prof); write.csv(prof, paste0(OUT,"spill_profile_Rhh50.csv"), row.names=FALSE)
## 4. human-to-human-only comparator at best E0 (free) for reference
## 5. bootstrap
set.seed(77)
boot_one <- function(i) { y <- rnbinom(50, mu=fitted, size=P[5])
  fn <- function(q) { w <- tryCatch(wk(sim_cs(q[1],q[2],q[3],q[4],350),1,50), error=function(e) NULL); if (is.null(w)) return(1e10); nll(w,q[5],y) }
  r <- tryCatch(optim(P, fn, method="L-BFGS-B", lower=lo, upper=up, control=list(maxit=800,factr=1e7)), error=function(e) NULL)
  if (is.null(r)) rep(NA,6) else c(r$par, r$value) }
bt <- as.data.frame(do.call(rbind, mclapply(1:512, boot_one, mc.cores=NCORES, mc.set.seed=TRUE))); names(bt) <- c("Rhh","phase","amp","logz","k","nll"); bt <- bt[complete.cases(bt),]
write.csv(bt, paste0(OUT,"spill_bootstrap50.csv"), row.names=FALSE)
cat("boot n", nrow(bt), "\n"); print(apply(bt[,1:5],2,quantile,c(.025,.5,.975)))
cat("pinned Rhh upper:", mean(bt$Rhh>=1.8-1e-6), " Rhh lower:", mean(bt$Rhh<=1e-6), " amp upper:", mean(bt$amp>=.95-1e-6), " amp lower:", mean(bt$amp<=1e-6), "\n")
## 6. projections weeks 51-102
proj <- function(q, bm, zm) { o <- sim_cs(q[1],q[2],q[3],q[4],728, bmult=bm, zmult=zm, mstart=350); w <- wk(o,51,102)
  c(conf=sum(w), deaths=cfr*sum(w), peak=max(w), peakwk=50+which.max(w), last=w[52]) }
sc <- list(baseline=c(1,1), beta_red40=c(.6,1), beta_red80=c(.2,1), spill_red40=c(1,.6), spill_red80=c(1,.2), both80=c(.2,.2))
pt <- sapply(sc, function(s) proj(P, s[1], s[2])); print(round(pt,1)); write.csv(round(t(pt),1), paste0(OUT,"spill_projection_point.csv"))
res <- do.call(rbind, lapply(names(sc), function(n) { s <- sc[[n]]
  m <- do.call(rbind, mclapply(1:nrow(bt), function(i) proj(unlist(bt[i,1:5]), s[1], s[2]), mc.cores=NCORES))
  do.call(rbind, lapply(c("conf","deaths","peak"), function(cn) data.frame(scenario=n, metric=cn, lo=quantile(m[,cn],.025), med=quantile(m[,cn],.5), hi=quantile(m[,cn],.975)))) }))
print(res); write.csv(res, paste0(OUT,"spill_projection_boot.csv"), row.names=FALSE)
curve <- sapply(sc, function(s) { o <- sim_cs(P[1],P[2],P[3],P[4],728,bmult=s[1],zmult=s[2],mstart=350); wk(o,1,104) })
write.csv(data.frame(epi_week=1:104, curve), paste0(OUT,"spill_projection_weekly.csv"), row.names=FALSE)
Rt <- P[1]*(1+P[3]*cos(2*pi*(0:364-P[2])/365)); cat("R_hh(t) range:", range(Rt), " days R_hh>=1:", sum(Rt>=1), "\n")
cat("2026 weekly mean implied spillover share: see output\n")
cat("DONE\n")
