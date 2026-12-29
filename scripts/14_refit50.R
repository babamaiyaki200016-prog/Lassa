#!/usr/bin/env Rscript
# Revision: refit to NCDC weeks 1-50 (2026), out-of-sample validation of the week-1-30 fit,
# alternative explanations, sensitivity analyses, spillover profile, bootstrap, and projections.
suppressMessages({library(deSolve); library(parallel)})
source("scripts/01_model.R")      # gives sigma,gamma,asymp_frac,rel_inf_asymp,N_pop
dat <- read.csv("data/ncdc_weekly_2026_wk1_50.csv"); obs <- dat$new_confirmed; nW <- length(obs)
CUM_CONF50 <- 1294; DEATHS50 <- 288; cfr <- DEATHS50/CUM_CONF50
NCORES <- 9
sim_cs <- function(beta_fun, days, seed_days=90, E0=5, sig=1/10, gam=1/10, z_fun=NULL) {
  f <- function(t, s, p) with(as.list(s), {
    foi <- beta_fun(t)*(Is+rel_inf_asymp*Ia)/N_pop
    zz <- if (is.null(z_fun)) 0 else z_fun(t)
    dS <- -foi*S - zz*S/N_pop; dE <- foi*S + zz*S/N_pop - sig*E
    dIs <- sig*(1-asymp_frac)*E - gam*Is; dIa <- sig*asymp_frac*E - gam*Ia
    list(c(dS,dE,dIs,dIa,0,0,sig*(1-asymp_frac)*E)) })
  st <- c(S=N_pop-E0,E=E0,Is=0,Ia=0,R=0,D=0,Cs=0)
  o <- ode(st, seq(-seed_days, days, by=1), f, NULL, method="lsoda")
  as.data.frame(o[(seed_days+1):nrow(o),])   # day 0..days
}
weekly <- function(o, n) { Cs <- o$Cs; e <- seq(7,n*7,by=7)+1; Cs[e]-Cs[e-7] }
nllf <- function(mu, k, y=obs) { mu[!is.finite(mu)|mu<1e-6] <- 1e-6; -sum(dnbinom(y, mu=mu, size=k, log=TRUE)) }
bseas <- function(b,ph,am,mult=1,mstart=Inf) function(t) b*(1+am*cos(2*pi*(t-ph)/365))*(if (t>=mstart) mult else 1)
ngm <- 0.6/0.1
multistart <- function(fn, starts, lo, up, maxit=1500) {
  best <- NULL
  for (s in starts) { r <- tryCatch(optim(s, fn, method="L-BFGS-B", lower=lo, upper=up, control=list(maxit=maxit, factr=1e7)), error=function(e) NULL)
    if (!is.null(r)) { r2 <- tryCatch(optim(r$par, fn, method="L-BFGS-B", lower=lo, upper=up, control=list(maxit=maxit, factr=1e5)), error=function(e) r)
      if (is.null(best) || r2$value<best$value) best <- r2 } }
  best }
AICf <- function(n,p) 2*p+2*n; BICf <- function(n,p) p*log(nW)+2*n
R0f <- function(b,gam=1/10) b/gam*0.6
OUT <- "output50/"; dir.create(OUT, showWarnings=FALSE)

## ---- S1: out-of-sample validation of the 30-week fit ----
fit30 <- readRDS("output/fit_point.rds")
o <- sim_cs(bseas(fit30$beta0,fit30$phase,fit30$amp), 350)
pred <- fit30$rho*weekly(o,50)
val <- data.frame(epi_week=1:50, observed=obs, predicted_30wk_fit=round(pred,1))
write.csv(val, paste0(OUT,"validation_30wk_forecast.csv"), row.names=FALSE)
cat(sprintf("VALIDATION: predicted weeks 31-50 sum = %.0f vs observed %d; predicted cum 1-50 = %.0f (obs 1294 reported); week50 pred %.0f obs %d\n",
    sum(pred[31:50]), sum(obs[31:50]), fit30$rho*o$Cs[351], pred[50], obs[50]))
## ---- S2: refit seasonal model to weeks 1-50 ----
fn_seas <- function(p) { w <- tryCatch(weekly(sim_cs(bseas(p[1],p[2],p[3]),350),50), error=function(e) NULL); if(is.null(w)) return(1e10); nllf(p[4]*w,p[5]) }
lo <- c(0.3/ngm,0,0.05,0.05,0.3); up <- c(2.5/ngm,365,0.75,0.80,50)
st <- list(c(.10,0,.3,.3,5),c(.15,30,.3,.2,3),c(.2,45,.4,.15,2),c(.08,10,.2,.5,10),c(.25,340,.5,.1,3),c(.12,355,.45,.08,5),c(.18,300,.55,.25,8),c(.265,292,.6,.57,15),c(.17,100,.1,.5,10),c(.17,200,.1,.4,10))
f50 <- multistart(fn_seas, st, lo, up)
names(f50$par) <- c("beta0","phase","amp","rho","k"); P <- f50$par
cat("SEASONAL50: NLL",f50$value, "\n"); print(P); cat("R0 mean",R0f(P[1]),"peak",R0f(P[1])*(1+P[3]),"trough",R0f(P[1])*(1-P[3]),"\n")
cat("at bounds:", paste(names(P)[abs(P-lo)<1e-6 | abs(P-up)<1e-6], collapse=","), "\n")
saveRDS(list(par=P,nll=f50$value,lo=lo,up=up), paste0(OUT,"fit50.rds"))
## fitted weekly
o50 <- sim_cs(bseas(P[1],P[2],P[3]),350); fitted <- P[4]*weekly(o50,50)
write.csv(data.frame(epi_week=1:50, observed=obs, fitted=round(fitted,2), pearson=round((obs-fitted)/sqrt(fitted+fitted^2/P[5]),2)), paste0(OUT,"fit50_check.csv"), row.names=FALSE)
## ---- S2b: alternative models ----
alts <- list()
alts$seasonal <- list(nll=f50$value,p=5,R0=R0f(P[1]),par=P)
fn_ns <- function(p) { w <- tryCatch(weekly(sim_cs(function(t) p[1],350),50), error=function(e) NULL); if(is.null(w)) return(1e10); nllf(p[2]*w,p[3]) }
r <- multistart(fn_ns, list(c(.15,.3,5),c(.25,.2,5),c(.1,.5,3),c(.17,.4,10)), c(0.3/ngm,0.05,0.3), c(2.5/ngm,0.8,50)); alts$noseasonality <- list(nll=r$value,p=3,R0=R0f(r$par[1]),par=r$par)
cpbest <- NULL
for (tcw in seq(4,44,by=2)) { tc <- tcw*7
  fn <- function(p) { w <- tryCatch(weekly(sim_cs(function(t) if (t<tc) p[1] else p[1]*p[2],350),50), error=function(e) NULL); if(is.null(w)) return(1e10); nllf(p[3]*w,p[4]) }
  r <- multistart(fn, list(c(.3,.4,.3,10),c(.25,.6,.5,5)), c(0.3/ngm,0.02,0.05,0.3), c(2.5/ngm,2,0.8,50), maxit=800)
  if (is.null(cpbest) || r$value<cpbest$nll) cpbest <- list(nll=r$value,par=c(r$par,tc_week=tcw)) }
alts$changepoint <- list(nll=cpbest$nll,p=5,R0=R0f(cpbest$par[1]),par=cpbest$par)
fn_dr <- function(p) { w <- tryCatch(weekly(sim_cs(function(t) p[1],350),50), error=function(e) NULL); if(is.null(w)) return(1e10); nllf(p[2]*exp(-p[3]*(0:49))*w,p[4]) }
r <- multistart(fn_dr, list(c(.25,.5,.05,10),c(.3,.6,.1,10),c(.2,.8,.02,5)), c(0.3/ngm,0.05,0,0.3), c(2.5/ngm,0.8,0.5,50)); alts$declining_reporting <- list(nll=r$value,p=4,R0=R0f(r$par[1]),par=r$par)
altdf <- do.call(rbind, lapply(names(alts), function(n){a<-alts[[n]]; data.frame(model=n,n_par=a$p,NLL=a$nll,AIC=AICf(a$nll,a$p),BIC=BICf(a$nll,a$p),R0_mean=a$R0,pars=paste(names(a$par),round(a$par,4),sep="=",collapse="; "))}))
altdf$dAIC <- altdf$AIC-min(altdf$AIC); altdf$dBIC <- altdf$BIC-min(altdf$BIC); print(altdf[,-7]); write.csv(altdf,paste0(OUT,"alt_models50.csv"),row.names=FALSE)
## ---- S3: profile over E0 ----
prof <- do.call(rbind, mclapply(c(1,2,5,10,20,50,100,200,500,1000,2000,5000,20000), function(E0) {
  fn <- function(p) { w <- tryCatch(weekly(sim_cs(bseas(p[1],p[2],p[3]),350,E0=E0),50), error=function(e) NULL); if(is.null(w)) return(1e10); nllf(p[4]*w,p[5]) }
  r <- multistart(fn, list(P, c(.2,200,.2,.3,10), c(.15,100,.1,.1,10)), lo, up, maxit=1000)
  data.frame(E0=E0,NLL=r$value,beta0=r$par[1],phase=r$par[2],amp=r$par[3],rho=r$par[4],k=r$par[5],R0=R0f(r$par[1])) }, mc.cores=NCORES))
prof$LR <- 2*(prof$NLL-min(prof$NLL)); print(prof); write.csv(prof,paste0(OUT,"profile_e0_50.csv"),row.names=FALSE)
## ---- S4: sigma/gamma, seed-date, rho upper-bound sensitivity ----
fitgrid <- function(sig,gam,seed_days,rho_up=0.8,E0=5) {
  ng <- 0.6/gam
  fn <- function(p) { w <- tryCatch(weekly(sim_cs(bseas(p[1],p[2],p[3]),350,seed_days=seed_days,E0=E0,sig=sig,gam=gam),50), error=function(e) NULL); if(is.null(w)) return(1e10); nllf(p[4]*w,p[5]) }
  l <- c(0.3/ng,0,0.05,0.05,0.3); u <- c(6/ng,365,0.75,rho_up,50)
  s2 <- lapply(st, function(s){s[1]<-s[1]*gam/0.1; s}); s2[[length(s2)+1]] <- P*c(gam/0.1,1,1,1,1)
  r <- multistart(fn, s2, l, u, maxit=1000)
  data.frame(incubation_d=1/sig, infectious_d=1/gam, seed_days=seed_days, rho_upper=rho_up, NLL=r$value, beta0=r$par[1], phase=r$par[2], amp=r$par[3], rho=r$par[4], k=r$par[5],
    R0_mean=R0f(r$par[1],gam), R0_peak=R0f(r$par[1],gam)*(1+r$par[3]), R0_trough=R0f(r$par[1],gam)*(1-r$par[3]), R0_at_bound=r$par[1]>=u[1]-1e-6, rho_at_upper=r$par[4]>=rho_up-1e-6) }
cfgs <- c(list(list(10,10,90,0.8)), list(list(5,10,90,0.8)), list(list(21,10,90,0.8)), list(list(10,5,90,0.8)), list(list(10,21,90,0.8)), list(list(5,5,90,0.8)), list(list(21,21,90,0.8)),
          lapply(c(30,60,120,180,270), function(s) list(10,10,s,0.8)), list(list(10,10,90,1.0)))
sens <- do.call(rbind, mclapply(cfgs, function(c) fitgrid(1/c[[1]],1/c[[2]],c[[3]],c[[4]]), mc.cores=NCORES))
print(sens[,c("incubation_d","infectious_d","seed_days","rho_upper","NLL","amp","phase","rho","R0_mean","R0_peak","R0_trough")]); write.csv(sens,paste0(OUT,"sensitivity50.csv"),row.names=FALSE)
## ---- S5: spillover profile over human-to-human R ----
rho_fix <- unname(P[4])
sp <- do.call(rbind, mclapply(c(0.1,0.3,0.5,0.7,0.9,1.1,1.3,1.59), function(Rhh) {
  b <- Rhh/ngm
  fn <- function(p) { w <- tryCatch(weekly(sim_cs(bseas(b,p[1],p[2]),350,z_fun=function(t) exp(p[3])*(1+p[2]*cos(2*pi*(t-p[1])/365))),50), error=function(e) NULL); if(is.null(w)) return(1e10); nllf(rho_fix*w,p[4]) }
  r <- multistart(fn, list(c(292,.3,log(1),15),c(300,.3,log(5),10),c(0,.2,log(20),10),c(330,.4,log(.5),10),c(200,.2,log(50),5),c(100,.1,log(3),10)), c(0,0.05,log(1e-4),0.3), c(365,0.75,log(3000),50), maxit=1000)
  data.frame(R_hh=Rhh,NLL=r$value,phase=r$par[1],amp=r$par[2],spillover_per_day=exp(r$par[3]),k=r$par[4]) }, mc.cores=NCORES))
sp$LR <- 2*(sp$NLL-min(sp$NLL)); print(sp); write.csv(sp,paste0(OUT,"profile_Rhh_spillover50.csv"),row.names=FALSE)
cat("DONE14 (bootstrap and projections of this script are not used; see 15_spillover_model.R)\n"); quit(save="no")
## ---- S6: parametric bootstrap (512) ----
set.seed(2026)
boot_one <- function(i) {
  y <- rnbinom(nW, mu=fitted, size=P[5])
  fn <- function(p) { w <- tryCatch(weekly(sim_cs(bseas(p[1],p[2],p[3]),350),50), error=function(e) NULL); if(is.null(w)) return(1e10); nllf(p[4]*w,p[5],y=y) }
  r <- tryCatch(optim(P, fn, method="L-BFGS-B", lower=lo, upper=up, control=list(maxit=800,factr=1e7)), error=function(e) NULL)
  if (is.null(r)) return(rep(NA,6)); c(r$par, r$value) }
bt <- do.call(rbind, mclapply(1:512, boot_one, mc.cores=NCORES, mc.set.seed=TRUE))
bt <- as.data.frame(bt); names(bt) <- c("beta0","phase","amp","rho","k","nll"); bt <- bt[complete.cases(bt),]
bt$R0_mean <- R0f(bt$beta0); bt$R0_peak <- bt$R0_mean*(1+bt$amp); bt$R0_trough <- bt$R0_mean*(1-bt$amp)
write.csv(bt,paste0(OUT,"bootstrap50.csv"),row.names=FALSE); cat("bootstrap n=",nrow(bt),"\n")
print(apply(bt[,c("beta0","phase","amp","rho","k","R0_mean","R0_peak","R0_trough")],2,quantile,c(.025,.5,.975)))
cat("pinned: rho upper",mean(bt$rho>=0.8-1e-6)," rho lower",mean(bt$rho<=0.05+1e-6)," amp upper",mean(bt$amp>=.75-1e-6), " amp lower",mean(bt$amp<=.05+1e-6)," R0 upper",mean(bt$beta0>=2.5/ngm-1e-6), "\n")
## ---- S7: projections weeks 51-102 (52 weeks) under baseline / 40% / 80% from week 51 ----
proj_one <- function(par, mult) {
  o <- sim_cs(bseas(par[1],par[2],par[3],mult=mult,mstart=350), 728)
  Cs <- o$Cs; wk <- Cs[seq(7,728,by=7)+1]-Cs[seq(0,721,by=7)+1]  # weeks 1..104
  w <- wk[51:102]*par[4]
  true_inf <- (N_pop-o$S[729])-(N_pop-o$S[351])
  c(conf=sum(w), deaths=cfr*sum(w), true_inf=true_inf, peak_week=max(w), peak_idx=50+which.max(w), wk102=w[52])
}
scen <- c(baseline=1,tracing40=0.6,strong80=0.2)
pt <- sapply(scen, function(m) proj_one(P,m)); print(round(pt,1)); write.csv(round(t(pt),1),paste0(OUT,"projection_point.csv"))
bres <- lapply(scen, function(m) t(do.call(cbind, mclapply(1:nrow(bt), function(i) proj_one(unlist(bt[i,c("beta0","phase","amp","rho","k")]), m), mc.cores=NCORES))))
qs <- do.call(rbind, lapply(names(scen), function(n) { m <- bres[[n]]; do.call(rbind, lapply(colnames(m), function(cn) data.frame(scenario=n, metric=cn, lo=quantile(m[,cn],.025,na.rm=T), med=quantile(m[,cn],.5,na.rm=T), hi=quantile(m[,cn],.975,na.rm=T)))) }))
print(qs[qs$metric %in% c("conf","deaths","true_inf","peak_week"),]); write.csv(qs,paste0(OUT,"projection_boot.csv"),row.names=FALSE)
## fraction of year R<1 and R(t) curve
tt <- 0:364; Rt <- R0f(P[1])*(1+P[3]*cos(2*pi*(tt-P[2])/365)); cat("fraction of year R<1:", mean(Rt<1), " days:", sum(Rt<1), "\n")
## projected weekly curve for figures
curve <- sapply(scen, function(m) { o <- sim_cs(bseas(P[1],P[2],P[3],mult=m,mstart=350),728); Cs<-o$Cs; (Cs[seq(7,728,by=7)+1]-Cs[seq(0,721,by=7)+1])*P[4] })
write.csv(data.frame(epi_week=1:104, curve), paste0(OUT,"projection_weekly_point.csv"), row.names=FALSE)
cat("DONE\n")
