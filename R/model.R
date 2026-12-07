## =============================================================================
## Consumer-resource model with a metabolic switcher (Eqs. 1-6 in the manuscript)
## =============================================================================

switch_ode <- function(Time, State, Pars) {
  with(as.list(c(State, Pars)), {

    # Logistic switching rates (Eq. 5)
    S_gy <- switch_max / (1 + exp( switch_gy * (R - switch_mid)))  # growth -> yield
    S_yg <- switch_max / (1 + exp(-switch_yg * (R - switch_mid)))  # yield  -> growth

    # Switcher (Eq. 4); mu1_*/Ks1_* already include the (1 - c) cost scaling
    dN1_g <- N1_g * ((mu1_g * R) / (Ks1_g + R) - d - m) + (S_yg * N1_y - S_gy * N1_g)
    dN1_y <- N1_y * ((mu1_y * R) / (Ks1_y + R) - d - m) + (S_gy * N1_g - S_yg * N1_y)

    # Specialists (Eq. 1)
    dN2 <- N2 * ((mu2 * R) / (Ks2 + R) - d - m)
    dN3 <- N3 * ((mu3 * R) / (Ks3 + R) - d - m)

    # Resource (Eq. 2); with d = 0 supply comes only from pulses (Eq. 6)
    dR <- d * (R0 - R) -
      N1_g * (mu1_g * R * Qs1_g) / (Ks1_g + R) -
      N1_y * (mu1_y * R * Qs1_y) / (Ks1_y + R) -
      N2   * (mu2   * R * Qs2)   / (Ks2   + R) -
      N3   * (mu3   * R * Qs3)   / (Ks3   + R)

    list(c(dN1_g, dN1_y, dN2, dN3, dR))
  })
}

## Resource pulse event (Eq. 6): R(t+) = R(t-) + pulsesize
respulse <- function(Time, State, Pars) {
  with(as.list(c(State, Pars)), {
    c(N1_g = N1_g, N1_y = N1_y, N2 = N2, N3 = N3, R = R + pulsesize)
  })
}
