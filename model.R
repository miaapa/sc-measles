library(odin2)
library(dust2)
library(tidyverse)
library(readxl)

#parameters
sigma <- 1/10#rate of becoming infectious (latent period 10 days)
theta <- 1/4#I1, rash onset, infectious 4 days before rash
gamma <- 1/4#I2, infectious 4 days after rash
R0<- 15
beta<- R0/(1/theta+1/gamma)#R0=beta*days infectious

#school days lost by uninfected quarantined = Dq * k * cases found outside quarantine
k <- 3.5

#interventions coded as parameter switches on the same model for simplicity
scenarios <- list(
  baseline = list(phi = 0, q = 0, release = 0, D_q = 21),
  isolation = list(phi = 1, q = 0,release = 0, D_q = 21),
  status_quo = list(phi = 1, q = 0.5, release = 0, D_q = 21),
  short_q = list(phi = 1, q = 0.5, release = 1, D_q = 14)
)

g <- 0.9#share of each student's contacts in their own school
gamma_d <- 2#gravity distance exponent
d_min<- 1#km;distance floor for schools on a shared campus (suggested by claude)

#schools data
xlsx <- "data/sc_45day_immunization_2025-26.xlsx"
sp <- read_excel(xlsx, sheet = "Spartanburg") |>
  transmute(school = `School Name`, N = `Total Students (numeric)`,
            cov = `% Required Immunizations (numeric)`, lat = Latitude, lon = Longitude)
n_sch <- nrow(sp)

seed <- ifelse(sp$school %in% c("Global Academy of SC", "Fairforest Elementary"), 1, 0)

q_target <- ifelse(sp$cov < 0.90, 0.5, 0)

#schools where DPH reported an exposure (28 of 93), only used to compare with modeled spread
exposed <- sp$school %in% read_excel(xlsx, sheet = "Affected Schools")$`Name in 45-day report`

# Great-circle (haversine) distances in km, with a floor of d_min
haversine_km <- function(lat, lon, R = 6371) {
  lat <- lat * pi / 180
  lon <- lon * pi / 180
  a <- sin(outer(lat, lat, "-") / 2)^2 +
    outer(cos(lat), cos(lat)) * sin(outer(lon, lon, "-") / 2)^2
  2 * R * asin(sqrt(pmin(a, 1)))
}
d <- round(haversine_km(sp$lat, sp$lon), 3)
d[d < d_min & row(d) != col(d)] <- d_min

#gravity mixing matrix
mixing_gravity <- function(g) {
  Tm <- outer(sp$N, rep(1, n_sch)) / d^gamma_d
  diag(Tm) <- 0
  g * diag(n_sch) + (1 - g) * sweep(Tm, 2, colSums(Tm), "/")
}
p_main <- mixing_gravity(g)

#metapopulation model
# lambda[k] = beta * sum_j p[j, k] * prev[j], prev = (I1 + I2) / N
#vaccinated students start in R
meta <- odin({
  n <- parameter(type = "integer", constant = TRUE)
  dim(N, cov, seed, q, prev, lambda) <- n
  dim(S, I1, I2, Q2, Is, R, cases, cases_q, found, days_out, released) <- n
  dim(into_q, into_q_lag, out1, Q1_tot) <- n
  dim(p, pp) <- c(n, n)
  dim(E, Q1) <- c(n, n_E)
  dim(w_rel) <- n_E
  s_E <- n_E * sigma

  prev[] <- (I1[i] + I2[i]) / N[i]
  pp[, ] <- p[i, j] * prev[i]
  lambda[] <- beta * sum(pp[, i])

  #Dq days after entering quarantine, students still
  #latent (Q1, no symptoms) go back to school into E
  #w_rel[j] = share of the group that entered Dq days ago that is still in latent stage j
  into_q[] <- q[i] * lambda[i] * S[i]
  into_q_lag <- delay(into_q, D_q)
  out1[] <- if (time >= D_q) release * into_q_lag[i] else 0

  deriv(S[]) <- -lambda[i] * S[i]
  deriv(E[, 1]) <-(1 - q[i]) * lambda[i] * S[i] - s_E * E[i, 1] + out1[i] * w_rel[1]
  deriv(E[, 2:n_E]) <- s_E * E[i, j - 1] - s_E * E[i, j] + out1[i] * w_rel[j]
  deriv(I1[]) <- s_E * E[i, n_E] - theta * I1[i]
  deriv(I2[]) <- theta * I1[i] - phi * I2[i] - gamma * I2[i]
  deriv(Q1[, 1]) <- into_q[i] - s_E * Q1[i, 1] - out1[i] * w_rel[1]
  deriv(Q1[, 2:n_E]) <- s_E * Q1[i, j - 1] - s_E * Q1[i, j] - out1[i] * w_rel[j]
  deriv(Q2[]) <- s_E * Q1[i, n_E] - theta * Q2[i]
  deriv(Is[]) <- phi * I2[i] + theta * Q2[i] - gamma * Is[i]
  deriv(R[]) <- gamma * I2[i] + gamma * Is[i]

  #totals
  Q1_tot[] <- sum(Q1[i, ])
  deriv(cases[])<- lambda[i] * S[i]#cum infections
  deriv(cases_q[]) <- q[i] * lambda[i] * S[i] #infections already in quarantine
  deriv(found[])<- phi * I2[i]# cases found outside quarantine
  deriv(days_out[]) <- Q1_tot[i] + Q2[i] + Is[i]#school days lost, infected students
  deriv(released[]) <- out1[i] * sum(w_rel) #released while still latent

  initial(S[]) <- N[i] * (1 - cov[i]) - seed[i]
  initial(E[, ]) <- 0
  initial(I1[]) <- seed[i]
  initial(I2[]) <- 0
  initial(Q1[, ]) <- 0
  initial(Q2[]) <- 0
  initial(Is[]) <- 0
  initial(R[])<- N[i]*cov[i]
  initial(cases[])<- 0
  initial(cases_q[])<- 0
  initial(found[]) <- 0
  initial(days_out[]) <- 0
  initial(released[]) <- 0

  N <- parameter()
  cov <- parameter()
  seed <- parameter()
  q <- parameter()
  p <- parameter()
  beta <- parameter()
  sigma <- parameter(1/10)
  theta <- parameter(1/4)
  gamma <- parameter(1/4)
  phi <- parameter(0)
  release <- parameter(0)
  D_q <- parameter(21, constant = TRUE)
  n_E <- parameter(1, type = "integer", constant = TRUE)
  w_rel <- parameter()
})

#share of group infected at the same time that is still in each latent stage
release_weights <- function(n_E, latent, D) dpois(0:(n_E - 1), n_E/latent * D)

#simulate one scenario
simulate <- function(scenario, p = p_main, times = 0:300, n_E = 1, latent = 1/sigma,
                     q_vec = NULL){
  if (scenario == "targeted"){scenario <- "status_quo"; q_vec <- q_target}
  sc <- scenarios[[scenario]]
  if (is.null(q_vec)) q_vec <- rep(sc$q, n_sch)
  pars <- list(n = n_sch, N = sp$N, cov = sp$cov, seed = seed, q = q_vec, p = p,
               beta = beta, sigma = 1 / latent, theta = theta, gamma = gamma,
               phi = sc$phi, release = sc$release, D_q = sc$D_q,
               n_E = n_E, w_rel = release_weights(n_E, latent, sc$D_q))
  sys <- dust_system_create(meta, pars)
  dust_system_set_state_initial(sys)
  y <- dust_unpack_state(sys, dust_system_simulate(sys, times))
  y$q <- q_vec; y$D_q <- sc$D_q
  y
}

#totals by school at the end of run
by_school <- function(y) {
  nt <- ncol(y$cases)
  tibble(school = sp$school, exposed = exposed,
         cases = y$cases[, nt], cases_q = y$cases_q[, nt],
         released = y$released[, nt],
         # uninfected contacts are quarantined only at schools with quarantine
         days_lost = y$days_out[, nt] + (y$q > 0) * y$D_q * k * y$found[, nt])
}

summarise_run <- function(y) {
  by_school(y) |>
    summarise(total_cases = sum(cases),
              cases_in_quarantine = sum(cases_q),
              released_before_symptoms = sum(released),
              schools_with_case = sum(cases >= 1),
              # of those, schools where DPH also reported an exposure
              schools_also_dph = sum(cases >= 1 & exposed),
              school_days_lost = sum(days_lost))
}

# Effective reproduction number at the start
R_start <- function(q, phi, p = p_main) {
  days_inf <- (1 - q) * (1 / theta + 1 / (phi + gamma))
  K <- beta * sweep(p, 2, days_inf, "*") * (1 - sp$cov)
  max(Re(eigen(K)$values))
}

# ~~~~~~~~~~~~
# Main results
# ~~~~~~~~~~~~
scenario_names <- c("baseline", "isolation", "status_quo", "targeted", "short_q")
runs <- map(set_names(scenario_names), simulate)

results <- map_dfr(runs, summarise_run, .id = "scenario") |>
  mutate(R_start = c(R_start(0, 0), R_start(0, 1), R_start(0.5, 1),
                     R_start(q_target, 1), NA), 
         .after = scenario)
print(results, width = Inf)

#school days lost split into infected students and uninfected classmates
days_split <- map_dfr(runs, function(y){
  b <- by_school(y)
  nt <- ncol(y$cases)
  tibble(infected = sum(y$days_out[, nt]), uninfected = sum(b$days_lost) - infected)
}, .id = "scenario")
print(days_split)

# ~~~~~~~~~~~~~~~~~~~
# Sensitivity analyses
# ~~~~~~~~~~~~~~~~~~~

#share of contacts in own school g
g_sweep <- crossing(g = c(1, 0.95, 0.9, 0.8), scenario = scenario_names) |>
  pmap_dfr(function(g, scenario) {
    summarise_run(simulate(scenario, p = mixing_gravity(g))) |>
      mutate(g = g, scenario = scenario, .before = 1)
  })
print(g_sweep, n = Inf, width = Inf)

#latent period shape
#share_released = infected quarantined students still latent on day 14
latent_sens <- crossing(n_E = c(1, 2, 10), latent = c(10, 12),
                        scenario = c("status_quo", "short_q")) |>
  pmap_dfr(function(n_E, latent, scenario){
    sc <- scenarios[[scenario]]
    summarise_run(simulate(scenario, n_E = n_E, latent = latent)) |>
      mutate(n_E = n_E, latent = latent, scenario = scenario,
             share_released = sc$release * sum(release_weights(n_E, latent, sc$D_q)),
             .before = 1)
  })
print(latent_sens, n = Inf, width = Inf)
