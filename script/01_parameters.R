### Prepare parameters ----
# Find the intersection of gleaner and opportunist----
# Define resource range
R <- seq(0.01, 20, length.out = 500)

# Define Gleaner (Species 2)
mu2_max <- 0.07
Ks2 <- 0.1
mu2 <- mu2_max * R / (Ks2 + R)

# Define Opportunist (Species 3)
mu3_max <- 0.3
Ks3 <- 14
mu3 <- mu3_max * R / (Ks3 + R)

# Approximate intersection point
diff <- abs(mu2 - mu3)
intersection_index <- which.min(diff)
R_intersect <- R[intersection_index] #4.14
mu_intersect <- mu2[intersection_index] #0.068


### Parameters ----
parameters <- c(mu1_y = 0.07, # switcher max growth rate of yield-optimized state
                Ks1_y = 0.1, # switcher half saturation constant of yield-optimized state
                mu1_g = 0.3, # switcher max growth rate of growth-optimized state
                Ks1_g = 14, # switcher half saturation constant of growth-optimized state
                mu2 = 0.07, # gleaner max growth rate
                Ks2 = 0.1, # gleaner half saturation constant
                mu3 = 0.3, # opportunist max growth rate
                Ks3 = 14, # opportunist half saturation constant
                d = 0, # dilution (resources and cells) rate (only relevant for chemostat dynamics) 
                m = 0.025, #mortality rate
                Qs1_y = 0.01, # resource quotas
                Qs1_g = 0.01, # resource quotas
                Qs2 = 0.01, # resource quotas
                Qs3 = 0.01, # resource quotas
                switch_max = 1, # max switching rate for the switching function
                switch_gy = 1.4, # switching function slope for growth-optimized state to yield-optimized state
                switch_yg = 1.4, # switching function slope for yield-optimized state to growth-optimized state
                switch_mid = R_intersect, # midpoint for switching functions
                R0 = 10) # resource supply concentration under chemostat dynamics (ignored when `d` = 0)
