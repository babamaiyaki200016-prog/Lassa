suppressMessages({library(ggplot2); library(patchwork)})
O <- "output50/"; FIG <- "figures50/"
blue <- "#257de0"; orange <- "#f47230"; grey <- "#8a8a8a"; ink <- "#191919"; ink2 <- "#666666"
th <- theme_minimal(base_size=11, base_family="Helvetica") + theme(panel.grid.minor=element_blank(), panel.grid.major.x=element_blank(),
  panel.grid.major.y=element_line(colour="#e6e6e6",linewidth=.3), axis.text=element_text(colour=ink2), axis.title=element_text(colour=ink2), plot.title=element_text(face="bold",size=10.5,colour=ink), legend.position="top", legend.title=element_blank(), plot.margin=margin(6,10,6,6))
# Figure 1: validation
v1 <- read.csv(paste0(O,"validation_30wk_forecast.csv")); v2 <- read.csv(paste0(O,"spill_validation30.csv")); fit50 <- read.csv(paste0(O,"spill_fit50.csv"))
A <- ggplot(v1, aes(epi_week)) + geom_col(aes(y=observed), fill=grey, width=.8) +
  geom_line(aes(y=predicted_30wk_fit), colour=blue, linewidth=.9) + geom_vline(xintercept=30.5, linetype="dashed", colour=ink2, linewidth=.4) +
  scale_y_log10(breaks=c(1,10,100,1000,10000,100000), labels=scales::comma) + coord_cartesian(ylim=c(1,1e5)) +
  annotate("text", x=3, y=3e4, label="Weeks 1\u201330: fitted", hjust=0, size=3, colour=ink2) + annotate("text", x=31.2, y=3e4, label="Forecast beyond week 30", hjust=0, size=3, colour=ink2) +
  annotate("text", x=44, y=900, label="Week 50: forecast 44,618,\nobserved 12", hjust=1, size=3, colour=blue) +
  labs(title="A. SEIR model fitted to weeks 1\u201330 (log scale)", x="Epidemiological week, 2026", y="Weekly confirmed cases") + th
B <- ggplot(fit50, aes(epi_week)) + geom_col(aes(y=observed), fill=grey, width=.8) +
  geom_line(aes(y=fitted, colour="Model with spillover, fitted to weeks 1\u201350"), linewidth=.9) +
  geom_line(data=v2[v2$epi_week>30,], aes(y=predicted, colour="Same model, fitted to weeks 1\u201330 only"), linewidth=.9, linetype="22") + 
  coord_cartesian(ylim=c(0,100)) + scale_colour_manual(values=c(blue, orange)) + guides(colour=guide_legend(nrow=2)) + annotate("text", x=34.5, y=97, label="Forecast leaves the scale\n(week 50: 67 expected cases)", hjust=0, size=3, colour=orange) +
  labs(title="B. Model with seasonal spillover (linear scale)", x="Epidemiological week, 2026", y="Weekly confirmed cases") + th
ggsave(paste0(FIG,"figure1.png"), A/B, width=7, height=7.6, dpi=300, bg="white")
# Figure 2: profile likelihoods
pe <- read.csv(paste0(O,"profile_e0_50.csv")); pr <- read.csv(paste0(O,"spill_profile_Rhh50.csv")); p30 <- read.csv(paste0(O,"spill_profile_Rhh30_forecast.csv"))
C <- ggplot(pe, aes(E0, LR)) + geom_hline(yintercept=3.84, linetype="dashed", colour=ink2, linewidth=.4) + geom_line(colour=blue, linewidth=.9) + geom_point(colour=blue, size=2) +
  scale_x_log10(labels=scales::comma) + annotate("text", x=1.2, y=8, label="95% threshold (3.84)", hjust=0, size=3, colour=ink2) +
  labs(title="A. Initial exposed seed, E0 (weeks 1\u201350, human-to-human model)", x="E0 (fixed)", y="Profile LR statistic") + th
D <- ggplot() + geom_hline(yintercept=3.84, linetype="dashed", colour=ink2, linewidth=.4) +
  geom_line(data=pr, aes(R_hh, pmin(LR,40), colour="Weeks 1\u201350"), linewidth=.9) + geom_point(data=pr, aes(R_hh, pmin(LR,40), colour="Weeks 1\u201350"), size=2) +
  geom_line(data=p30, aes(R_hh, LR30, colour="Weeks 1\u201330"), linewidth=.9, linetype="22") + geom_point(data=p30, aes(R_hh, LR30, colour="Weeks 1\u201330"), size=2, shape=1) +
  scale_colour_manual(values=c("Weeks 1\u201350"=blue, "Weeks 1\u201330"=orange)) + coord_cartesian(ylim=c(0,40)) +
  labs(title="B. Human-to-human reproduction number, R_hh (model with spillover)", x="R_hh (fixed)", y="Profile LR statistic (capped at 40)") + th
ggsave(paste0(FIG,"figure2.png"), C/D, width=7, height=7, dpi=300, bg="white")
# Figure 3: projections
pw <- read.csv(paste0(O,"spill_projection_weekly.csv")); obs <- fit50[,c("epi_week","observed")]
long <- reshape(pw[,c("epi_week","baseline","beta_red80","spill_red80")], direction="long", varying=c("baseline","beta_red80","spill_red80"), v.names="cases", timevar="sc", times=c("Baseline","80% less human-to-human transmission","80% less spillover"), idvar="epi_week"); long$sc <- factor(long$sc, levels=c("Baseline","80% less human-to-human transmission","80% less spillover"))
long <- long[long$epi_week>=45,]
E <- ggplot() + geom_col(data=obs[obs$epi_week>=45,], aes(epi_week, observed), fill=grey, width=.8) +
  geom_line(data=long, aes(epi_week, cases, colour=sc, linetype=sc), linewidth=.9) + geom_vline(xintercept=50.5, linetype="dashed", colour=ink2, linewidth=.4) +
  scale_colour_manual(values=c(orange, ink, blue)) + scale_linetype_manual(values=c("solid","solid","22")) +
  scale_x_continuous(breaks=seq(45,105,by=10)) + guides(colour=guide_legend(nrow=1), linetype=guide_legend(nrow=1)) +
  labs(x="Epidemiological week (weeks after 52 continue into 2027)", y="Weekly confirmed cases", title="Projected weekly confirmed cases, weeks 51\u2013102 (point estimates)") + th
ggsave(paste0(FIG,"figure3.png"), E, width=7, height=4.6, dpi=300, bg="white")
cat("figures done\n")
