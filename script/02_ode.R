switch_ode <- function(Time, State, Pars) {
  with(as.list(c(State, Pars)), {
    
    S_gy <- switch_max / (1 + exp(switch_gy * (R - switch_mid)))
    S_yg <- switch_max / (1 + exp(-switch_yg * (R - switch_mid)))
    
    dN1_g <- N1_g * ((mu1_g * R) / (Ks1_g + R) - d - m) +
       (S_yg * N1_y - S_gy * N1_g)
    
    dN1_y <- N1_y * ((mu1_y * R) / (Ks1_y + R) - d - m) +
       (S_gy * N1_g - S_yg * N1_y)
    
    dN2 <- N2 * ((mu2 * R) / (Ks2 + R) - d - m)
    dN3 <- N3 * ((mu3 * R) / (Ks3 + R) - d - m)
    
    dR <- d * (R0 - R) -
      N1_g * (mu1_g * R * Qs1_g) / (Ks1_g + R) -
      N1_y * (mu1_y * R * Qs1_y) / (Ks1_y + R) -
      N2    * (mu2   * R * Qs2)   / (Ks2   + R) -
      N3    * (mu3   * R * Qs3)   / (Ks3   + R)
    
    return(list(c(dN1_g, dN1_y, dN2, dN3, dR)))
  })
}

#Event function
# respulse <- function(Time, State, Pars) {
#   with(as.list(c(State, Pars)), {
#     
#     
#     R <- R + pulsesize
#     N1_g <- N1_g
#     N1_y <- N1_y
#     N2 <- N2
#     N3 <- N3
#     return(c(N1_g, N1_y, N2, N3, R))
#   })
# }

respulse <- function(Time, State, Pars) {
  with(as.list(c(State, Pars)), {
    
    R <- R + pulsesize
    
    return(c(
      N1_g = N1_g,
      N1_y = N1_y,
      N2   = N2,
      N3   = N3,
      R    = R
    ))
  })
}
