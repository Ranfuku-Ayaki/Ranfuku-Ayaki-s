#When modifying, you must comply with:
#1, Only the content in parameters <- list(...) can be modified.
parameters <- list(
  mu_PA = 0.3, K_PA = 0.6, delta_PA = 0.005, K_N_PA = 0.1,
  mu_EC = 0.15, K_EC = 0.5, delta_EC = 0.02, K_N_EC = 0.1,
  s_PQS = 0.1, K_PA_PQS = 0.3, n = 2, d_PQS = 0.04,
  s_PYO = 0.15, K_PA_PYO = 0.4, m = 2, d_PYO = 0.03,
  r_Mini_CTX = 0.08, P_max_Mini_CTX = 20,
  r_pBlue = 0.05, P_max_pBlue = 10,
  k_PqsR = 0.1, X_sat_PqsR = 30, d_PqsR = 0.05,
  h = 3, K_pqsA = 0.5,
  k_lacZ = 0.15, X_sat_lacZ = 60, d_lacZ = 0.02,
  k_SoxR = 0.1, X_sat_SoxR = 20, d_SoxR = 0.05,
  g = 2, K_mexG = 0.4,
  k_gus = 0.1, X_sat_gus = 50, d_gus = 0.01,
  k_uptake_oNpG = 0.15, oNpG_ext = 10, oNpG_sat = 10, k_cat_lacZ = 0.2,
  k_uptake_MuG = 0.08, MuG_ext = 10, MuG_sat = 10, k_cat_gus = 0.05,
  eta_P = 0.02, eta_X = 0.005
)
save(parameters, file = "ODE files/parameters.Rdata")
save(parameters, file = "ODE files/original parameters.Rdata")