## =============================================================================
## 05_figure1.R — Fig 1: realised growth response (A) and dynamics (B)
## =============================================================================
## Replaces 19_dynamic.R. Self-contained: does not need steps 01-04.
## Three species, cost c = 0.22 on both switcher states, pulse size 8, interval 72.
##
## Usage (from final_script/):  Rscript 05_figure1.R
## Output: output/figures/Fig1.pdf

source("R/00_load.R")
library(ggpubr)
theme_set(theme_cowplot())

pulsefreq <- 72
pulsesize <- 8
cost      <- 0.22
t_show    <- 999000   # start of the plotted window (a pulse time: 999000 = 13875 x 72)

pars <- parameters
pars["mu1_y"] <- (1 - cost) * pars["mu2"]
pars["Ks1_y"] <- (1 - cost) * pars["Ks2"]
pars["mu1_g"] <- (1 - cost) * pars["mu3"]
pars["Ks1_g"] <- (1 - cost) * pars["Ks3"]
pars["pulsesize"] <- pulsesize

state <- c(INITIAL_STATES$SFR, R = pulsesize)
out <- simulate_pulsed(pars, state, pulsefreq, t_end = T_END, dt = DT,
                       keep_window = T_END - t_show)

## ---- (B) population dynamics over three pulse cycles -----------------------------
dyn <- out %>%
  filter(time <= t_show + 3 * pulsefreq) %>%
  mutate(Rinflate = R * 10, Ntot = N1_g + N1_y) %>%   # resource x10 for display
  select(time, N2, N3, Ntot, Rinflate) %>%
  pivot_longer(-time, names_to = "state_vars", values_to = "abund")

p_dyn <- ggplot(dyn, aes(x = time, y = abund)) +
  geom_line(aes(colour = state_vars), linewidth = 2) +
  coord_cartesian(expand = FALSE) +
  scale_colour_manual(values = c(N3 = "#4A90E2", Ntot = "#5CBF7A",
                                 N2 = "#E07A3F", Rinflate = "grey")) +
  labs(x = "Time", y = "Abundance") +
  theme(axis.text = element_text(size = 15), axis.title = element_text(size = 22),
        legend.position = "none")

## ---- (A) per capita growth responses over one pulse cycle -----------------------
cyc <- out %>% filter(time > t_show, time < t_show + pulsefreq)
Ntot <- cyc$N1_g + cyc$N1_y
R_t  <- cyc$R[-1]

percap <- data.frame(
  resconc = R_t,
  # realised response of the switcher: log change of total density per unit time
  percap_switch_integrated = diff(log(Ntot)) / DT,
  percap_reg = monod(pars[["mu2"]],   pars[["Ks2"]],   R_t) - pars[["m"]],  # respirer
  percap_opp = monod(pars[["mu3"]],   pars[["Ks3"]],   R_t) - pars[["m"]],  # fermenter
  percap_g   = monod(pars[["mu1_g"]], pars[["Ks1_g"]], R_t) - pars[["m"]],  # switcher g-state
  percap_y   = monod(pars[["mu1_y"]], pars[["Ks1_y"]], R_t) - pars[["m"]]   # switcher y-state
) %>%
  pivot_longer(-resconc)

p_resp <- ggplot(percap, aes(x = resconc, y = value)) +
  geom_hline(yintercept = 0, colour = "grey") +
  geom_line(aes(colour = name, alpha = name, linetype = name), linewidth = 2) +
  scale_colour_manual(values = c(percap_opp = "#4A90E2",
                                 percap_switch_integrated = "#5CBF7A",
                                 percap_reg = "#E07A3F",
                                 percap_y = "#C88A63",
                                 percap_g = "#7FA7B8")) +
  scale_alpha_manual(values = c(percap_g = 0.5, percap_opp = 1, percap_reg = 1,
                                percap_switch_integrated = 1, percap_y = 0.5)) +
  scale_linetype_manual(values = c(percap_opp = "solid",
                                   percap_switch_integrated = "solid",
                                   percap_reg = "solid",
                                   percap_y = "dashed", percap_g = "dashed")) +
  xlim(0, 8) +
  labs(x = "Resource", y = "per capita growth rate") +
  theme(axis.text = element_text(size = 15), axis.title = element_text(size = 22),
        legend.position = "none")

fig1 <- ggarrange(p_resp, p_dyn, labels = c("(A)", "(B)"), ncol = 2, nrow = 1,
                  font.label = list(size = 24))
ggsave(file.path(FIG_DIR, "Fig1.pdf"), fig1, width = 14, height = 8, units = "in", dpi = 300)
message("Saved: ", file.path(FIG_DIR, "Fig1.pdf"))
