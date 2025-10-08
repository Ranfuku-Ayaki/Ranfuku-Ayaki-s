# 修改时必须符合：
# 1，只能在界限划分区域内部（上界限与下界限之间）修改你的方程。
# 2，建议投入分析系统前先自行模拟运行你的方程，若完全正常运行则分析系统也能正常运行。
TBPP_CUBE_model <- function(time, state, parameters, direction = "forward", model_type = "biochemical") {
  with(as.list(c(state, parameters)), {
    sign_factor <- if (model_type == "physical") {
      ifelse(direction == "backward", -1, 1)
    } else 1
    
    # ---- 铜绿假单胞菌（PA）生长动力学（无氧无关） ----
    # 量纲: [dN_PA/dt] = [X][T]^{-1}
    # RHS: [mu_PA]*[N_PA]*(1)*([N]/[K_N_PA]) = [T]^{-1}*[X]*(1) = [X][T]^{-1} (一致)
    dN_PA <- sign_factor * (mu_PA * N_PA * (1 - N_PA / K_PA) * (N / K_N_PA) - delta_PA * N_PA)
    
    # ---- 工程菌（EC）生长动力学（单一速率） ----
    dN_EC <- sign_factor * (mu_EC * N_EC * (1 - N_EC / K_EC) * (N / K_N_EC) - delta_EC * N_EC)
    
    # ---- PQS 合成与降解（无氧无关） ----
    # 量纲: [dI_PQS/dt] = [C][T]^{-1}
    # RHS: [s_PQS]*(无量纲) = [C][T]^{-1} (一致)
    dI_PQS <- sign_factor * (s_PQS * (N_PA^n) / (K_PA_PQS + N_PA^n) - d_PQS * I_PQS)
    
    # ---- PYO 合成与降解（无氧无关） ----
    dI_PYO <- sign_factor * (s_PYO * (N_PA^m) / (K_PA_PYO + N_PA^m) - d_PYO * I_PYO)
    
    # ---- 质粒复制 ----
    # 量纲: [dP/dt] = [P][T]^{-1}
    # RHS: [r]*[P]*(1) = [T]^{-1}*[P] = [P][T]^{-1} (一致)
    dP_Mini_CTX <- sign_factor * r_Mini_CTX * P_Mini_CTX * (1 - P_Mini_CTX / P_max_Mini_CTX)
    dP_pBlue  <- sign_factor * r_pBlue  * P_pBlue  * (1 - P_pBlue  / P_max_pBlue)
    
    # ---- PqsR 表达 ----
    # 量纲: [dX_PqsR/dt] = [C][T]^{-1}
    # RHS: [k_PqsR]*[P_pBlue]*(1) = [T]^{-1}*[P] -> 这里需要[P]与[C]量纲一致，或者k_PqsR量纲为[T]^{-1}[P]^{-1}[C]？通常假设[P]与[C]量纲相同。
    dX_PqsR <- sign_factor * (k_PqsR * P_pBlue * (1 - X_PqsR / X_sat_PqsR) - (mu_EC + d_PqsR) * X_PqsR)
    
    # ---- lacZ 表达 ----
    activation_P <- (X_PqsR * I_PQS)^h / (K_pqsA^h + (X_PqsR * I_PQS)^h) # 无量纲
    dX_lacZ <- sign_factor * (k_lacZ * activation_P * P_Mini_CTX * (1 - X_lacZ / X_sat_lacZ) - (mu_EC + d_lacZ) * X_lacZ)
    
    # ---- SoxR 表达 ----
    dX_SoxR <- sign_factor * (k_SoxR * P_pBlue * (1 - X_SoxR / X_sat_SoxR) - (mu_EC + d_SoxR) * X_SoxR)
    
    # ---- gus 表达 ----
    activation_M <- (X_SoxR * I_PYO)^g / (K_mexG^g + (X_SoxR * I_PYO)^g) # 无量纲
    dX_gus <- sign_factor * (k_gus * activation_M * P_Mini_CTX * (1 - X_gus / X_sat_gus) - (mu_EC + d_gus) * X_gus)
    
    # ---- 底物代谢通路 ----
    # 量纲: [d_oNpG_int/dt] = [S][T]^{-1}
    # RHS第一项: [k_uptake_oNpG]*[oNpG_ext]*(1) = [T]^{-1}*[S] = [S][T]^{-1} (一致)
    # RHS第二项: [k_cat_lacZ]*[X_lacZ]*[oNpG_int] = ([C]^{-1}[T]^{-1})*[C]*[S] = [S][T]^{-1} (修正后一致)
    d_oNpG_int <- sign_factor * (k_uptake_oNpG * oNpG_ext * (1 - oNpG_int / oNpG_sat) - k_cat_lacZ * X_lacZ * oNpG_int)
    
    # 量纲: [dY_lacZ/dt] = [Y][T]^{-1}
    # RHS: [k_cat_lacZ]*[X_lacZ]*[oNpG_int] = ([C]^{-1}[T]^{-1})*[C]*[S] = [S][T]^{-1}
    # 注意: 这里假设产物Y的量纲[S]与底物相同（一个底物分子生成一个产物分子），所以一致。
    dY_lacZ <- sign_factor * (k_cat_lacZ * X_lacZ * oNpG_int)
    
    # 量纲: [d_MuG_int/dt] = [S][T]^{-1}
    # RHS第一项: [k_uptake_MuG]*[MuG_ext]*(1) = [T]^{-1}*[S] = [S][T]^{-1} (一致)
    # RHS第二项: [k_cat_gus]*[X_gus]*[MuG_int] = ([C]^{-1}[T]^{-1})*[C]*[S] = [S][T]^{-1} (修正后一致)
    d_MuG_int <- sign_factor * (k_uptake_MuG * MuG_ext * (1 - MuG_int / MuG_sat) - k_cat_gus * X_gus * MuG_int)
    
    # 量纲: [dY_gus/dt] = [Y][T]^{-1}
    # RHS: [k_cat_gus]*[X_gus]*[MuG_int] = ([C]^{-1}[T]^{-1})*[C]*[S] = [S][T]^{-1} (一致，假设[Y]≡[S])
    dY_gus <- sign_factor * (k_cat_gus * X_gus * MuG_int)
    
    # ---- 营养动力学 ----
    # 量纲: [dN/dt] = [N][T]^{-1}
    # RHS各项均为[C][T]^{-1}或[X][T]^{-1}。需要假设营养物量纲[N]与生物量[X]、分子浓度[C]一致，即所有“数量”使用同一量纲基础。
    # 通常在此类模型中，所有状态变量（生物量、分子、营养物）使用相同的量纲（如nM或细胞数/升），因此一致。
    dN <- sign_factor * (-mu_PA * N_PA - mu_EC * N_EC
                         - eta_P * (pmax(0, dP_Mini_CTX) + pmax(0, dP_pBlue))
                         - eta_X * (pmax(0, dX_PqsR) + pmax(0, dX_lacZ) + pmax(0, dX_gus) + pmax(0, dX_SoxR)))
    dN <- max(-N, dN) * sign_factor
    
    # ===== 新增状态变量：显色强度效益敏感性曲线 =====
    # 注意：以下变量并非“浓度”或“产物量”，而是**归一化后的单位生物量显色效率**，
    # 其量纲为 [S][T]^{-1}[X]^{-2}，反映“每单位工程菌与病原菌共存下的显色效率”。
    # 此设计意图是：病原菌越多，信号越强，但“效益”可能被稀释，需归一化。
    
    # ---- Active_Y_lacZ: lacZ路径的单位生物量显色效益 ----
    # 量纲: [S][T]^{-1}[X]^{-2}（产物速率除以 N_EC * N_PA）
    # 注意：除以 (N_EC + 1e-10) * (N_PA + 1e-10) 是为了避免除零，但引入非线性奇点。
    # 建议：若 N_EC 或 N_PA 接近零，此变量将趋于无穷，**数值不稳定**。
    dActive_Y_lacZ <- sign_factor * (k_cat_lacZ * X_lacZ * oNpG_int) / ((N_EC + 1e-10) * (N_PA + 1e-10))
    
    # ---- Active_Y_gus: gus路径的单位生物量显色效益 ----
    # 同上，量纲一致，逻辑一致。
    dActive_Y_gus <- sign_factor * (k_cat_gus * X_gus * MuG_int) / ((N_EC + 1e-10) * (N_PA + 1e-10))
    
    # ---- Active_Y_LG: 综合显色效益（几何平均） ----
    # 量纲: [S][T]^{-1}[X]^{-2}（几何平均保持量纲一致）
    # 使用几何平均而非算术平均，意图是“两种系统同时有效才计为高效”。
    # 注意：若任一路径效率为负或零，pmax(0, ...) 会导致信息丢失。
    # 建议：考虑使用 log-space 平均或软阈值函数，避免硬截断。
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
save(TBPP_CUBE_model,file = "ODE files/TBPP_CUBE_model.Rdata")