#!/usr/bin/env Rscript
# Revision analyses: (A) alternative explanations for the mid-2026 decline,
# (B) sigma/gamma and seed-date sensitivity, (C) spillover (zoonotic) forcing profile over R_hh,
# (D) rho upper-bound sensitivity.  Uses the same data, NB likelihood and optimizer as 02_fit.R.
suppressMessages(library(deSolve))
source("scripts/01_model.R")
dat <- read.csv("data/ncdc_weekly_2026.csv"); dat <- dat[order(dat$epi_week),]
obs <- dat$new_confirmed; nW <- length(obs)
cfr <- tail(dat$cum_deaths,1)/tail(dat$cum_confirmed,1)
G <- new.env()

wk_idx_end <- seq(7, nW*7, by=7)+1; wk_idx_start <- wk_idx_end-7

# generic simulator: returns weekly symptomatic incidence (flow into Is) over weeks 1..nW
sim_weekly <- function(beta_fun, seed_days=90, E0=5, sig=1/10, gam=1/10, z_fun=NULL) {
  f <- function(t, s, p) {
    with(as.list(s), {
      foi <- beta_fun(t) * (Is + 0.5*Ia)/N_pop
      zz <- if (is.null(z_fun)) 0 else z_fun(t)
      dS <- -foi*S - zz*S/N_pop
      dE <- foi*S + zz*S/N_pop - sig*E
      dIs <- sig*(1-asymp_frac)*E - gam*Is
      dIa <- sig*asymp_frac*E - gam*Ia
      dR <- gam*Ia + (1-cfr)*gam*Is; dD <- cfr*gam*Is
      dCs <- sig*(1-asymp_frac)*E
      list(c(dS,dE,dIs,dIa,dR,dD,dCs))
    })
  }
  st <- c(S=N_pop-E0,E=E0,Is=0,Ia=0,R=0,D=0,Cs=0)
  o <- as.data.frame(ode(st, seq(-seed_days, nW*7, by=1), f, NULL, method="lsoda"))
  Cs <- o$Cs[(seed_days+1):nrow(o)]
  Cs[wk_idx_end]-Cs[wk_idx_start]
}
nll_from <- function(expected, k) {
  expected[!is.finite(expected) | expected<1e-6] <- 1e-6
  -sum(dnbinom(obs, mu=expected, size=k, log=TRUE))
}
multistart <- function(fn, starts, lower, upper) {
  best <- NULL
  for (s in starts) {
    r <- tryCatch(optim(s, fn, method="L-BFGS-B", lower=lower, upper=upper, control=list(maxit=1500, factr=1e7)), error=function(e) NULL)
    if (!is.null(r)) { r2 <- tryCatch(optim(r$par, fn, method="L-BFGS-B", lower=lower, upper=upper, control=list(maxit=1500, factr=1e5)), error=function(e) r)
      if (is.null(best) || r2$value < best$value) best <- r2 }
  }
  best
}
AIC_ <- function(nll,p) 2*p+2*nll; BIC_ <- function(nll,p) p*log(nW)+2*nll
ngm <- 0.6/gamma   # (1-p)+p*q = 0.6 ; times 1/gamma
R0f <- function(b, gam=1/10) b/gam*0.6

# ---------- (A) alternative models ----------
res <- list()
# seasonal (reference)
fn_seas <- function(p) { b<-p[1];ph<-p[2];am<-p[3];rho<-p[4];k<-p[5]
  w <- tryCatch(sim_weekly(function(t) b*(1+am*cos(2*pi*(t-ph)/365))), error=function(e) NULL); if(is.null(w)) return(1e10); nll_from(rho*w,k)}
lo <- c(0.3/ngm,0,0.05,0.05,0.3); up <- c(2.5/ngm,365,0.75,0.80,50)
st <- list(c(.10,0,.3,.3,5),c(.15,30,.3,.2,3),c(.2,45,.4,.15,2),c(.08,10,.2,.5,10),c(.25,340,.5,.1,3),c(.12,355,.45,.08,5),c(.18,300,.55,.25,8),c(.265,292,.6,.57,15))
b0 <- multistart(fn_seas, st, lo, up); res$seasonal <- list(nll=b0$value,k=5,par=b0$par,R0=R0f(b0$par[1]))
cat("seasonal", b0$value, b0$par, "\n")
# no seasonality
fn_ns <- function(p) { w <- tryCatch(sim_weekly(function(t) p[1]), error=function(e) NULL); if(is.null(w)) return(1e10); nll_from(p[2]*w,p[3])}
b1 <- multistart(fn_ns, list(c(.15,.3,5),c(.25,.2,5),c(.1,.5,3)), c(0.3/ngm,0.05,0.3), c(2.5/ngm,0.8,50)); res$noseason <- list(nll=b1$value,k=3,par=b1$par,R0=R0f(b1$par[1]))
cat("no season", b1$value, b1$par,"\n")
# change point in transmission (step at tc, grid weeks 4..24), constant otherwise
cp <- NULL
for (tcw in seq(4,26,by=1)) { tc <- tcw*7
  fn <- function(p) { w <- tryCatch(sim_weekly(function(t) if (t<tc) p[1] else p[1]*p[2]), error=function(e) NULL); if(is.null(w)) return(1e10); nll_from(p[3]*w,p[4]) }
  r <- multistart(fn, list(c(.3,.4,.3,10),c(.4,.3,.2,10),c(.25,.6,.5,5)), c(0.3/ngm,0.02,0.05,0.3), c(2.5/ngm,2,0.8,50))
  if (is.null(cp) || r$value < cp$nll) cp <- list(nll=r$value, par=r$par, tc_week=tcw) }
res$changepoint <- list(nll=cp$nll,k=5,par=c(cp$par,tc_week=cp$tc_week),R0=R0f(cp$par[1]))   # beta0,m,rho,k + tc
cat("changepoint", cp$nll, cp$par, "tc week", cp$tc_week, "\n")
# declining reporting fraction with constant transmission: rho(t)=rho0*exp(-delta*t/7)
fn_dr <- function(p) { w <- tryCatch(sim_weekly(function(t) p[1]), error=function(e) NULL); if(is.null(w)) return(1e10)
  wk <- 1:nW; nll_from(p[2]*exp(-p[3]*(wk-1))*w, p[4]) }
b2 <- multistart(fn_dr, list(c(.25,.5,.05,10),c(.3,.6,.1,10),c(.2,.8,.02,5)), c(0.3/ngm,0.05,0,0.3), c(2.5/ngm,0.8,0.5,50)); res$decliningrho <- list(nll=b2$value,k=4,par=b2$par,R0=R0f(b2$par[1]))
cat("declining rho", b2$value, b2$par,"\n")
# changepoint + declining? skip. Seasonal with spillover handled below.
altA <- do.call(rbind, lapply(names(res), function(n) { r <- res[[n]]
  data.frame(model=n, n_par=r$k, NLL=r$nll, AIC=AIC_(r$nll,r$k), BIC=BIC_(r$nll,r$k), R0_mean=r$R0, pars=paste(round(r$par,4),collapse="; ")) }))
altA$dAIC <- altA$AIC - min(altA$AIC); altA$dBIC <- altA$BIC-min(altA$BIC)
print(altA); write.csv(altA,"output/alt_models.csv",row.names=FALSE)

# ---------- (B) sigma/gamma and seed-date sensitivity ----------
fitgrid <- function(sig,gam,seed_days,rho_up=0.8,E0=5, r0max=6) {
  ngm_l <- 0.6/gam
  fn <- function(p) { b<-p[1];ph<-p[2];am<-p[3];rho<-p[4];k<-p[5]
    w <- tryCatch(sim_weekly(function(t) b*(1+am*cos(2*pi*(t-ph)/365)), seed_days=seed_days, E0=E0, sig=sig, gam=gam), error=function(e) NULL)
    if(is.null(w)) return(1e10); nll_from(rho*w,k)}
  lo <- c(0.3/ngm_l,0,0.05,0.05,0.3); up <- c(r0max/ngm_l,365,0.75,rho_up,50)
  st2 <- lapply(st, function(s){ s[1] <- s[1]*gam/0.1; s })
  b <- multistart(fn, st2, lo, up)
  data.frame(sigma_inv=1/sig, gamma_inv=1/gam, seed_days=seed_days, rho_upper=rho_up, NLL=b$value, beta0=b$par[1], phase=b$par[2], amp=b$par[3], rho=b$par[4], k=b$par[5],
             R0_mean=R0f(b$par[1],gam), R0_peak=R0f(b$par[1],gam)*(1+b$par[3]), R0_trough=R0f(b$par[1],gam)*(1-b$par[3]),
             at_R0_bound=b$par[1]>=up[1]-1e-6, rho_at_upper=b$par[4]>=rho_up-1e-6)
}
rows <- list()
for (cfg in list(c(10,10),c(5,10),c(21,10),c(10,5),c(10,21),c(5,5),c(21,21))) {
  rows[[length(rows)+1]] <- fitgrid(1/cfg[1],1/cfg[2],90); cat("sg",cfg,"\n") }
sg <- do.call(rbind, rows); print(sg[,c("sigma_inv","gamma_inv","NLL","amp","phase","rho","R0_mean","R0_peak","R0_trough","at_R0_bound")])
write.csv(sg,"output/sensitivity_sigma_gamma.csv",row.names=FALSE)
rows <- list()
for (sd in c(30,60,90,120,180,270)) { rows[[length(rows)+1]] <- fitgrid(1/10,1/10,sd); cat("seed",sd,"\n") }
sdf <- do.call(rbind, rows); print(sdf[,c("seed_days","NLL","amp","phase","rho","R0_mean","R0_peak","R0_trough")])
write.csv(sdf,"output/sensitivity_seed_date.csv",row.names=FALSE)
# rho upper-bound 1.0
ru <- fitgrid(1/10,1/10,90,rho_up=1.0); print(ru); write.csv(ru,"output/sensitivity_rho_upper.csv",row.names=FALSE)

# ---------- (C) spillover forcing: profile over human-to-human R_hh ----------
rows <- list()
for (Rhh in c(0.1,0.3,0.5,0.7,0.9,1.1,1.3,1.59)) {
  b <- Rhh/ngm
  fn <- function(p) { ph<-p[1]; am<-p[2]; lz<-p[3]; k<-p[4]; rho<-0.57
    w <- tryCatch(sim_weekly(function(t) b*(1+am*cos(2*pi*(t-ph)/365)), z_fun=function(t) exp(lz)*(1+am*cos(2*pi*(t-ph)/365))), error=function(e) NULL)
    if(is.null(w)) return(1e10); nll_from(rho*w,k)}
  r <- multistart(fn, list(c(292,.6,log(1),15),c(300,.5,log(5),10),c(0,.4,log(20),10),c(330,.6,log(0.5),10),c(200,.3,log(50),5)), c(0,0.05,log(1e-4),0.3), c(365,0.75,log(2000),50))
  rows[[length(rows)+1]] <- data.frame(R_hh=Rhh, NLL=r$value, phase=r$par[1], amp=r$par[2], spillover_per_day=exp(r$par[3]), k=r$par[4]); cat("Rhh",Rhh,r$value,"\n") }
sp <- do.call(rbind, rows); sp$dNLL2 <- 2*(sp$NLL - min(sp$NLL)); print(sp); write.csv(sp,"output/profile_Rhh_spillover.csv",row.names=FALSE)
