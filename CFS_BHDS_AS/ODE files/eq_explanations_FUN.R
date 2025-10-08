#When modifying, you must comply with:
#1, "equation = " stores the character-type data of your equation itself.
#2, The content inside "params = c(...  " should be your explanations in character format.
#3, "explanation = " is the description of your equation, also in character format.
#4, No changes are allowed to other structures.

# Parameter Equation Explanation System
eq_explanations_FUN <- function(){
  eq_explanations <- list(
    # Nutrient Consumption
    dN = list(
      equation = "dN/dt = -mu_PA*N_PA - mu_EC*N_EC - eta_P*(dP_Mini_CTX + dP_pBlue) - eta_X*(dX_PqsR + dX_lacZ + dX_gus + dX_SoxR)",
      params = c(
        "mu_PA: Maximum specific growth rate of Pseudomonas aeruginosa (1/h)",
        "N_PA: Biomass of Pseudomonas aeruginosa (g/L)",
        "mu_EC: Maximum specific growth rate of engineered E. coli (1/h)",
        "N_EC: Biomass of engineered E. coli (g/L)",
        "eta_P: Nutrient consumption coefficient for plasmid replication (dimensionless)",
        "dP_Mini_CTX: Replication rate of Mini-CTX plasmid (copies/cell/h)",
        "dP_pBlue: Replication rate of pBlue plasmid (copies/cell/h)",
        "eta_X: Nutrient consumption coefficient for protein synthesis (dimensionless)",
        "dX_PqsR: Synthesis rate of PqsR protein (ng/mL/h)",
        "dX_lacZ: Synthesis rate of LacZ protein (ng/mL/h)",
        "dX_gus: Synthesis rate of Gus protein (ng/mL/h)",
        "dX_SoxR: Synthesis rate of SoxR protein (ng/mL/h)"
      ),
      explanation = "Dynamics of nutrient consumption by dual-bacteria growth, plasmid replication, and heterologous protein synthesis"
    ),
    
    # Growth of Pseudomonas aeruginosa
    dN_PA = list(
      equation = "dN_PA/dt = mu_PA*N_PA*(1 - N_PA/K_PA)*(N/K_N_PA) - delta_PA*N_PA",
      params = c(
        "mu_PA: Maximum specific growth rate of Pseudomonas aeruginosa (1/h)",
        "N_PA: Biomass of Pseudomonas aeruginosa (g/L)",
        "K_PA: Carrying capacity of Pseudomonas aeruginosa (g/L)",
        "N: Nutrient concentration (mM)",
        "K_N_PA: Half-saturation constant of Pseudomonas aeruginosa for nutrients (mM)",
        "delta_PA: Death rate of Pseudomonas aeruginosa (1/h)"
      ),
      explanation = "Population dynamics of Pseudomonas aeruginosa with Logistic growth coupled to nutrient limitation"
    ),
    
    # Growth of Engineered E. coli
    dN_EC = list(
      equation = "dN_EC/dt = mu_EC*N_EC*(1 - N_EC/K_EC)*(N/K_N_EC) - delta_EC*N_EC",
      params = c(
        "mu_EC: Maximum specific growth rate of engineered E. coli (1/h)",
        "N_EC: Biomass of engineered E. coli (g/L)",
        "K_EC: Carrying capacity of engineered E. coli (g/L)",
        "N: Nutrient concentration (mM)",
        "K_N_EC: Half-saturation constant of engineered E. coli for nutrients (mM)",
        "delta_EC: Death rate of engineered E. coli (1/h)"
      ),
      explanation = "Population dynamics of engineered E. coli with Logistic growth coupled to nutrient limitation"
    ),
    
    # PQS Signaling Molecule
    dI_PQS = list(
      equation = "dI_PQS/dt = s_PQS*(N_PA^n/(K_PA_PQS + N_PA^n)) - d_PQS*I_PQS",
      params = c(
        "s_PQS: PQS synthesis rate constant (nM/h)",
        "N_PA: Biomass of Pseudomonas aeruginosa (g/L)",
        "n: Hill coefficient (dimensionless)",
        "K_PA_PQS: Half-activation constant for PQS synthesis (g/L)",
        "d_PQS: PQS degradation rate (1/h)",
        "I_PQS: Extracellular PQS concentration (nM)"
      ),
      explanation = "Density-dependent synthesis and degradation of PQS signaling molecule by Pseudomonas aeruginosa"
    ),
    
    # PYO Signaling Molecule
    dI_PYO = list(
      equation = "dI_PYO/dt = s_PYO*(N_PA^m/(K_PA_PYO + N_PA^m)) - d_PYO*I_PYO",
      params = c(
        "s_PYO: PYO synthesis rate constant (nM/h)",
        "N_PA: Biomass of Pseudomonas aeruginosa (g/L)",
        "m: Hill coefficient (dimensionless)",
        "K_PA_PYO: Half-activation constant for PYO synthesis (g/L)",
        "d_PYO: PYO degradation rate (1/h)",
        "I_PYO: Extracellular PYO concentration (nM)"
      ),
      explanation = "Density-dependent synthesis and degradation of PYO signaling molecule by Pseudomonas aeruginosa"
    ),
    
    # Mini-CTX Plasmid Replication
    dP_Mini_CTX = list(
      equation = "dP_Mini_CTX/dt = r_Mini_CTX*P_Mini_CTX*(1 - P_Mini_CTX/P_max_Mini_CTX)",
      params = c(
        "r_Mini_CTX: Replication rate of Mini-CTX plasmid (1/h)",
        "P_Mini_CTX: Copy number of Mini-CTX plasmid (copies/cell)",
        "P_max_Mini_CTX: Maximum copy number of Mini-CTX plasmid (copies/cell)"
      ),
      explanation = "Logistic replication kinetics of Mini-CTX plasmid"
    ),
    
    # pBlue Plasmid Replication
    dP_pBlue = list(
      equation = "dP_pBlue/dt = r_pBlue*P_pBlue*(1 - P_pBlue/P_max_pBlue)",
      params = c(
        "r_pBlue: Replication rate of pBlue plasmid (1/h)",
        "P_pBlue: Copy number of pBlue plasmid (copies/cell)",
        "P_max_pBlue: Maximum copy number of pBlue plasmid (copies/cell)"
      ),
      explanation = "Logistic replication kinetics of pBlue plasmid"
    ),
    
    # PqsR Protein Expression
    dX_PqsR = list(
      equation = "dX_PqsR/dt = k_PqsR*P_pBlue*(1 - X_PqsR/X_sat_PqsR) - (mu_EC + d_PqsR)*X_PqsR",
      params = c(
        "k_PqsR: Translation efficiency of PqsR (ng/mL/h / copies/cell)",
        "P_pBlue: Copy number of pBlue plasmid (copies/cell)",
        "X_sat_PqsR: Saturation concentration of PqsR (ng/mL)",
        "mu_EC: Specific growth rate of engineered E. coli (1/h)",
        "d_PqsR: Degradation rate of PqsR (1/h)",
        "X_PqsR: Concentration of PqsR (ng/mL)"
      ),
      explanation = "PqsR expression driven by pBlue plasmid, affected by growth dilution and degradation"
    ),
    
    # LacZ Protein Expression
    dX_lacZ = list(
      equation = "dX_lacZ/dt = k_lacZ*activation_P*P_Mini_CTX*(1 - X_lacZ/X_sat_lacZ) - (mu_EC + d_lacZ)*X_lacZ",
      params = c(
        "k_lacZ: Translation efficiency of LacZ (ng/mL/h / copies/cell)",
        "activation_P: Activation level of PpqsA promoter (dimensionless)",
        "P_Mini_CTX: Copy number of Mini-CTX plasmid (copies/cell)",
        "X_sat_lacZ: Saturation concentration of LacZ (ng/mL)",
        "mu_EC: Specific growth rate of engineered E. coli (1/h)",
        "d_lacZ: Degradation rate of LacZ (1/h)",
        "X_lacZ: Concentration of LacZ (ng/mL)"
      ),
      explanation = "LacZ expression regulated by PpqsA promoter, requiring co-activation by PqsR and PQS"
    ),
    
    # SoxR Protein Expression
    dX_SoxR = list(
      equation = "dX_SoxR/dt = k_SoxR*P_pBlue*(1 - X_SoxR/X_sat_SoxR) - (mu_EC + d_SoxR)*X_SoxR",
      params = c(
        "k_SoxR: Translation efficiency of SoxR (ng/mL/h / copies/cell)",
        "P_pBlue: Copy number of pBlue plasmid (copies/cell)",
        "X_sat_SoxR: Saturation concentration of SoxR (ng/mL)",
        "mu_EC: Specific growth rate of engineered E. coli (1/h)",
        "d_SoxR: Degradation rate of SoxR (1/h)",
        "X_SoxR: Concentration of SoxR (ng/mL)"
      ),
      explanation = "SoxR expression driven by pBlue plasmid, affected by growth dilution and degradation"
    ),
    
    # Gus Protein Expression
    dX_gus = list(
      equation = "dX_gus/dt = k_gus*activation_M*P_Mini_CTX*(1 - X_gus/X_sat_gus) - (mu_EC + d_gus)*X_gus",
      params = c(
        "k_gus: Translation efficiency of Gus (ng/mL/h / copies/cell)",
        "activation_M: Activation level of PmexG promoter (dimensionless)",
        "P_Mini_CTX: Copy number of Mini-CTX plasmid (copies/cell)",
        "X_sat_gus: Saturation concentration of Gus (ng/mL)",
        "mu_EC: Specific growth rate of engineered E. coli (1/h)",
        "d_gus: Degradation rate of Gus (1/h)",
        "X_gus: Concentration of Gus (ng/mL)"
      ),
      explanation = "Gus expression regulated by PmexG promoter, requiring co-activation by SoxR and PYO"
    ),
    
    # Intracellular Substrate oNpG
    d_oNpG_int = list(
      equation = "d_oNpG_int/dt = k_uptake_oNpG*oNpG_ext*(1 - oNpG_int/oNpG_sat) - k_cat_lacZ*X_lacZ*oNpG_int",
      params = c(
        "k_uptake_oNpG: Uptake rate of oNpG (1/h)",
        "oNpG_ext: Extracellular oNpG concentration (mM)",
        "oNpG_sat: Intracellular saturation concentration of oNpG (mM)",
        "k_cat_lacZ: Catalytic efficiency of LacZ (1/h)",
        "X_lacZ: Concentration of LacZ (ng/mL)",
        "oNpG_int: Intracellular oNpG concentration (mM)"
      ),
      explanation = "Transmembrane uptake of oNpG substrate and catalytic consumption by LacZ enzyme"
    ),
    
    # Intracellular Substrate MuG
    d_MuG_int = list(
      equation = "d_MuG_int/dt = k_uptake_MuG*MuG_ext*(1 - MuG_int/MuG_sat) - k_cat_gus*X_gus*MuG_int",
      params = c(
        "k_uptake_MuG: Uptake rate of MuG (1/h)",
        "MuG_ext: Extracellular MuG concentration (mM)",
        "MuG_sat: Intracellular saturation concentration of MuG (mM)",
        "k_cat_gus: Catalytic efficiency of Gus (1/h)",
        "X_gus: Concentration of Gus (ng/mL)",
        "MuG_int: Intracellular MuG concentration (mM)"
      ),
      explanation = "Transmembrane uptake of MuG substrate and catalytic consumption by Gus enzyme"
    ),
    
    # Chromogenic Product Y_lacZ
    dY_lacZ = list(
      equation = "dY_lacZ/dt = k_cat_lacZ*X_lacZ*oNpG_int",
      params = c(
        "k_cat_lacZ: Catalytic efficiency of LacZ (1/h)",
        "X_lacZ: Concentration of LacZ (ng/mL)",
        "oNpG_int: Intracellular oNpG concentration (mM)",
        "Y_lacZ: Concentration of chromogenic product (mM)"
      ),
      explanation = "Zero-order reaction rate of chromogenic product formation from oNpG catalyzed by LacZ"
    ),
    
    # Chromogenic Product Y_gus
    dY_gus = list(
      equation = "dY_gus/dt = k_cat_gus*X_gus*MuG_int",
      params = c(
        "k_cat_gus: Catalytic efficiency of Gus (1/h)",
        "X_gus: Concentration of Gus (ng/mL)",
        "MuG_int: Intracellular MuG concentration (mM)",
        "Y_gus: Concentration of chromogenic product (mM)"
      ),
      explanation = "Zero-order reaction rate of chromogenic product formation from MuG catalyzed by Gus"
    ),
    
    # lacZ Chromogenic Efficiency per Unit Biomass
    dActive_Y_lacZ = list(
      equation = "dActive_Y_lacZ/dt = (k_cat_lacZ*X_lacZ*oNpG_int)/((N_EC + 1e-10)*(N_PA + 1e-10))",
      params = c(
        "k_cat_lacZ: Catalytic efficiency of LacZ (1/h)",
        "X_lacZ: Concentration of LacZ (ng/mL)",
        "oNpG_int: Intracellular oNpG concentration (mM)",
        "N_EC: Biomass of engineered E. coli (g/L)",
        "N_PA: Biomass of Pseudomonas aeruginosa (g/L)"
      ),
      explanation = "lacZ pathway chromogenic efficiency normalized to dual-bacteria biomass, used for sensitivity evaluation"
    ),
    
    # gus Chromogenic Efficiency per Unit Biomass
    dActive_Y_gus = list(
      equation = "dActive_Y_gus/dt = (k_cat_gus*X_gus*MuG_int)/((N_EC + 1e-10)*(N_PA + 1e-10))",
      params = c(
        "k_cat_gus: Catalytic efficiency of Gus (1/h)",
        "X_gus: Concentration of Gus (ng/mL)",
        "MuG_int: Intracellular MuG concentration (mM)",
        "N_EC: Biomass of engineered E. coli (g/L)",
        "N_PA: Biomass of Pseudomonas aeruginosa (g/L)"
      ),
      explanation = "gus pathway chromogenic efficiency normalized to dual-bacteria biomass, used for sensitivity evaluation"
    ),
    
    # Comprehensive Chromogenic Efficiency (Geometric Mean)
    dActive_Y_LG = list(
      equation = "dActive_Y_LG/dt = sqrt(pmax(0, dActive_Y_lacZ)*pmax(0, dActive_Y_gus))",
      params = c(
        "dActive_Y_lacZ: lacZ pathway chromogenic rate per unit biomass (mM/h/(g/L)^2)",
        "dActive_Y_gus: gus pathway chromogenic rate per unit biomass (mM/h/(g/L)^2)"
      ),
      explanation = "Comprehensive chromogenic efficiency of dual pathways, using geometric mean to reflect collaborative detection requirements"
    )
  )
  
  # Interactive Menu (No changes)
  cat("\n=== Parameter Equation Explanation System ===\n")
  eq_names <- names(eq_explanations)
  print(data.frame(ID = seq_along(eq_names), Equation = eq_names))
  repeat {
    eq_choice <- as.integer(readline("Please enter equation ID (0 to return to main menu): "))
    if (eq_choice == 0) break
    if (eq_choice %in% seq_along(eq_names)) {
      selected_eq <- eq_explanations[[eq_names[eq_choice]]]
      cat("\n=== Equation Analysis ===\n")
      cat("Mathematical Expression:\n"); cat(selected_eq$equation, "\n\n")
      cat("Relevant Parameters:\n"); cat(paste("•", selected_eq$params), sep = "\n")
      cat("\nBiological Significance:\n"); cat(selected_eq$explanation, "\n")
      cat("\n------------------------------\n")
    }
  }
}
save(eq_explanations_FUN, file = "ODE files/eq_explanations_FUN.RData")