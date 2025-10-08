#When modifying, you must comply with:
#1, You can only modify your equations within the boundary division area (between the upper and lower boundaries).
#2, It is recommended to run a simulation of your equations by yourself before putting them into the analysis system. If they run completely normally, the analysis system will also run normally.
TBPP_CUBE_model <- function(time, state, parameters, direction = "forward", model_type = "biochemical") {
  with(as.list(c(state, parameters)), {
    sign_factor <- if (model_type == "physical") {
      ifelse(direction == "backward", -1, 1)
    } else 1
    
    # ---- Pseudomonas aeruginosa (PA) Growth Kinetics (Anaerobiosis-Independent) ----
    # Dimensional analysis: [dN_PA/dt] = [X][T]^{-1}
    # RHS: [mu_PA]*[N_PA]*(1)*([N]/[K_N_PA]) = [T]^{-1}*[X]*(1) = [X][T]^{-1} (Consistent)
    dN_PA <- sign_factor * (mu_PA * N_PA * (1 - N_PA / K_PA) * (N / K_N_PA) - delta_PA * N_PA)
    
    # ---- Engineered E. coli (EC) Growth Kinetics (Single Rate) ----
    dN_EC <- sign_factor * (mu_EC * N_EC * (1 - N_EC / K_EC) * (N / K_N_EC) - delta_EC * N_EC)
    
    # ---- PQS Synthesis and Degradation (Anaerobiosis-Independent) ----
    # Dimensional analysis: [dI_PQS/dt] = [C][T]^{-1}
    # RHS: [s_PQS]*(Dimensionless) = [C][T]^{-1} (Consistent)
    dI_PQS <- sign_factor * (s_PQS * (N_PA^n) / (K_PA_PQS + N_PA^n) - d_PQS * I_PQS)
    
    # ---- PYO Synthesis and Degradation (Anaerobiosis-Independent) ----
    dI_PYO <- sign_factor * (s_PYO * (N_PA^m) / (K_PA_PYO + N_PA^m) - d_PYO * I_PYO)
    
    # ---- Plasmid Replication ----
    # Dimensional analysis: [dP/dt] = [P][T]^{-1}
    # RHS: [r]*[P]*(1) = [T]^{-1}*[P] = [P][T]^{-1} (Consistent)
    dP_Mini_CTX <- sign_factor * r_Mini_CTX * P_Mini_CTX * (1 - P_Mini_CTX / P_max_Mini_CTX)
    dP_pBlue  <- sign_factor * r_pBlue  * P_pBlue  * (1 - P_pBlue  / P_max_pBlue)
    
    # ---- PqsR Expression ----
    # Dimensional analysis: [dX_PqsR/dt] = [C][T]^{-1}
    # RHS: [k_PqsR]*[P_pBlue]*(1) = [T]^{-1}*[P] -> Here, it is necessary for [P] and [C] to have consistent dimensions, or for k_PqsR to have dimensions [T]^{-1}[P]^{-1}[C]? It is generally assumed that [P] and [C] have the same dimensions.
    dX_PqsR <- sign_factor * (k_PqsR * P_pBlue * (1 - X_PqsR / X_sat_PqsR) - (mu_EC + d_PqsR) * X_PqsR)
    
    # ---- lacZ Expression ----
    activation_P <- (X_PqsR * I_PQS)^h / (K_pqsA^h + (X_PqsR * I_PQS)^h) # Dimensionless
    dX_lacZ <- sign_factor * (k_lacZ * activation_P * P_Mini_CTX * (1 - X_lacZ / X_sat_lacZ) - (mu_EC + d_lacZ) * X_lacZ)
    
    # ---- SoxR Expression ----
    dX_SoxR <- sign_factor * (k_SoxR * P_pBlue * (1 - X_SoxR / X_sat_SoxR) - (mu_EC + d_SoxR) * X_SoxR)
    
    # ---- gus Expression ----
    activation_M <- (X_SoxR * I_PYO)^g / (K_mexG^g + (X_SoxR * I_PYO)^g) # Dimensionless
    dX_gus <- sign_factor * (k_gus * activation_M * P_Mini_CTX * (1 - X_gus / X_sat_gus) - (mu_EC + d_gus) * X_gus)
    
    # ---- Substrate Metabolism Pathway ----
    # Dimensional analysis: [d_oNpG_int/dt] = [S][T]^{-1}
    # First term of RHS: [k_uptake_oNpG]*[oNpG_ext]*(1) = [T]^{-1}*[S] = [S][T]^{-1} (Consistent)
    # Second term of RHS: [k_cat_lacZ]*[X_lacZ]*[oNpG_int] = ([C]^{-1}[T]^{-1})*[C]*[S] = [S][T]^{-1} (Consistent after correction)
    d_oNpG_int <- sign_factor * (k_uptake_oNpG * oNpG_ext * (1 - oNpG_int / oNpG_sat) - k_cat_lacZ * X_lacZ * oNpG_int)
    
    # Dimensional analysis: [dY_lacZ/dt] = [Y][T]^{-1}
    # RHS: [k_cat_lacZ]*[X_lacZ]*[oNpG_int] = ([C]^{-1}[T]^{-1})*[C]*[S] = [S][T]^{-1}
    # Note: Here, it is assumed that the product Y has the same dimension [S] as the substrate (one substrate molecule produces one product molecule), so they are consistent.
    dY_lacZ <- sign_factor * (k_cat_lacZ * X_lacZ * oNpG_int)
    
    # Dimensional analysis: [d_MuG_int/dt] = [S][T]^{-1}
    # First term of RHS: [k_uptake_MuG]*[MuG_ext]*(1) = [T]^{-1}*[S] = [S][T]^{-1} (Consistent)
    # Second term of RHS: [k_cat_gus]*[X_gus]*[MuG_int] = ([C]^{-1}[T]^{-1})*[C]*[S] = [S][T]^{-1} (Consistent after correction)
    d_MuG_int <- sign_factor * (k_uptake_MuG * MuG_ext * (1 - MuG_int / MuG_sat) - k_cat_gus * X_gus * MuG_int)
    
    # Dimensional analysis: [dY_gus/dt] = [Y][T]^{-1}
    # RHS: [k_cat_gus]*[X_gus]*[MuG_int] = ([C]^{-1}[T]^{-1})*[C]*[S] = [S][T]^{-1} (Consistent, assuming [Y] ≡ [S])
    dY_gus <- sign_factor * (k_cat_gus * X_gus * MuG_int)
    
    # ---- Nutrient Kinetics ----
    # Dimensional analysis: [dN/dt] = [N][T]^{-1}
    # All terms on the RHS are [C][T]^{-1} or [X][T]^{-1}. It is necessary to assume that the nutrient dimension [N] is consistent with the biomass [X] and molecular concentration [C], i.e., all "quantities" use the same dimensional basis.
    # Typically, in such models, all state variables (biomass, molecules, nutrients) use the same dimension (e.g., nM or cells/L), so they are consistent.
    dN <- sign_factor * (-mu_PA * N_PA - mu_EC * N_EC
                         - eta_P * (pmax(0, dP_Mini_CTX) + pmax(0, dP_pBlue))
                         - eta_X * (pmax(0, dX_PqsR) + pmax(0, dX_lacZ) + pmax(0, dX_gus) + pmax(0, dX_SoxR)))
    dN <- max(-N, dN) * sign_factor
    
    # ===== New State Variable: Chromogenic Intensity Efficiency Sensitivity Curve =====
    # Note: The following variables are not "concentrations" or "product amounts", but **normalized chromogenic efficiency per unit biomass**,
    # with dimension [S][T]^{-1}[X]^{-2}, reflecting "chromogenic efficiency per unit coexistence of engineered bacteria and pathogens".
    # Design intention: The more pathogens there are, the stronger the signal, but the "efficiency" may be diluted and needs normalization.
    
    # ---- Active_Y_lacZ: Chromogenic Efficiency per Unit Biomass of lacZ Pathway ----
    # Dimensional analysis: [S][T]^{-1}[X]^{-2} (Product rate divided by N_EC * N_PA)
    # Note: Dividing by (N_EC + 1e-10) * (N_PA + 1e-10) is to avoid division by zero, but it introduces nonlinear singularities.
    # Recommendation: If N_EC or N_PA is close to zero, this variable will tend to infinity, leading to **numerical instability**.
    dActive_Y_lacZ <- sign_factor * (k_cat_lacZ * X_lacZ * oNpG_int) / ((N_EC + 1e-10) * (N_PA + 1e-10))
    
    # ---- Active_Y_gus: Chromogenic Efficiency per Unit Biomass of gus Pathway ----
    # Same as above, consistent dimensions and logic.
    dActive_Y_gus <- sign_factor * (k_cat_gus * X_gus * MuG_int) / ((N_EC + 1e-10) * (N_PA + 1e-10))
    
    # ---- Active_Y_LG: Comprehensive Chromogenic Efficiency (Geometric Mean) ----
    # Dimensional analysis: [S][T]^{-1}[X]^{-2} (Geometric mean maintains consistent dimensions)
    # Geometric mean is used instead of arithmetic mean, with the intention that "only when both systems are effective is it considered efficient".
    # Note: If the efficiency of either pathway is negative or zero, pmax(0, ...) will cause information loss.
    # Recommendation: Consider using log-space averaging or soft threshold functions to avoid hard truncation.
    dActive_Y_LG <- sign_factor * sqrt(pmax(0, dActive_Y_lacZ) * pmax(0, dActive_Y_gus))
    
    
    list(c(
      dP_Mini_CTX, dP_pBlue,
      dX_PqsR, dX_lacZ, dX_gus, dX_SoxR,
      dI_PQS, dI_PYO,
      dN,
      d_oNpG_int, d_MuG_int,
      dY_lacZ, dY_gus,
      dN_PA, dN_EC, dActive_Y_lacZ, dActive_Y_gus, dActive_Y_LG
    ))
  })
}
save(TBPP_CUBE_model, file = "ODE files/TBPP_CUBE_model.Rdata")