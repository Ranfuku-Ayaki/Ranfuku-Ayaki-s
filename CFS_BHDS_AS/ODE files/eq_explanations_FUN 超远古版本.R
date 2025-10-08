  #修改时必须符合：
  #1，“ equation = ”是你的方程本身的字符型数据。
  #2，“params = c(...)  ”内部是字符形式的你的解释。
  #3，“ explanation = ”是你对的方程的描述，同样是字符形式。
  #4，其余结构禁止改变。
  # 参数方程解释系统
eq_explanations_FUN <- function(){
  # 参数方程解释系统（氧气-无氧代谢已去除版）
  eq_explanations <- list(
    # 背景环境：营养-生长（氧气相关项已删）
    dN = list(
      equation = "dN/dt = -mu_PA * N_PA - mu_EC * N_EC - eta_P * (dP_Mini_CTX + dP_pBlue) - eta_X * (dX_pqsR + dX_lacZ + dX_gus + dX_brlR)",
      params = c(
        "mu_PA: 铜绿假单胞菌比生长速率 (1/h)",
        "N_PA: 铜绿假单胞菌浓度 (g/L)",
        "mu_EC: 工程菌生长速率 (1/h)",
        "N_EC: 工程菌浓度 (g/L)",
        "eta_P: 质粒复制消耗系数 (无量纲)",
        "dP_Mini_CTX 和 dP_pBlue: 质粒复制速率 (拷贝数/cell/h)",
        "eta_X: 蛋白合成消耗系数 (无量纲)",
        "dX_pqsR、dX_lacZ、dX_gus、dX_brlR: 蛋白合成速率 (ng/mL/h)"
      ),
      explanation = "描述营养物质因微生物生长、质粒复制和蛋白表达而减少的动态，体现资源竞争"
    ),
    dN_PA = list(
      equation = "dN_PA/dt = mu_PA * N_PA * (1 - N_PA/K_PA) * (N/K_N_PA) - delta_PA * N_PA",
      params = c(
        "mu_PA: 铜绿假单胞菌最大比生长速率 (1/h)",
        "N_PA: 铜绿假单胞菌浓度 (g/L)",
        "K_PA: 铜绿假单胞菌环境承载能力 (g/L)",
        "N: 营养物质浓度 (mM)",
        "K_N_PA: 铜绿假单胞菌营养限制半饱和常数 (mM)",
        "delta_PA: 铜绿假单胞菌死亡速率 (1/h)"
      ),
      explanation = "描述铜绿假单胞菌的 Logistic 生长，仅由营养限制和密度制约决定"
    ),
    dN_EC = list(
      equation = "dN_EC/dt = mu_EC * N_EC * (1 - N_EC/K_EC) * (N/K_N_EC) - delta_EC * N_EC",
      params = c(
        "mu_EC: 工程菌比生长速率 (1/h)",
        "N_EC: 工程菌浓度 (g/L)",
        "K_EC: 工程菌环境承载能力 (g/L)",
        "N: 营养物质浓度 (mM)",
        "K_N_EC: 工程菌营养限制半饱和常数 (mM)",
        "delta_EC: 工程菌死亡速率 (1/h)"
      ),
      explanation = "描述工程菌的 Logistic 生长，仅由营养限制和密度制约决定"
    ),
    
    # 检测通路I：[PQS-pqsR]=>PpqsA-lacZ调控链（去氧）
    dI_PQS = list(
      equation = "dI_PQS/dt = s_PQS * (N_PA^n/(K_PA_PQS + N_PA^n)) - d_PQS * I_PQS",
      params = c(
        "s_PQS: PQS合成速率常数 (1/h)",
        "N_PA: 铜绿假单胞菌浓度 (g/L)",
        "n: PQS合成Hill系数 (无量纲)",
        "K_PA_PQS: PQS合成PA密度半激活常数 (g/L)",
        "d_PQS: PQS降解速率 (1/h)",
        "I_PQS: PQS浓度 (nM)"
      ),
      explanation = "描述 PQS 信号分子的合成与降解，仅受铜绿假单胞菌密度调控"
    ),
    dX_pqsR = list(
      equation = "dX_pqsR/dt = k_pqsR * P_pBlue * (1 - X_pqsR/X_sat_pqsR) - (mu_EC + d_pqsR) * X_pqsR",
      params = c(
        "k_pqsR: pqsR蛋白合成速率 (1/h)",
        "P_pBlue: pBlue质粒拷贝数 (拷贝数/cell)",
        "X_sat_pqsR: pqsR蛋白饱和浓度 (ng/mL)",
        "mu_EC: 工程菌生长速率 (1/h)",
        "d_pqsR: pqsR蛋白降解速率 (1/h)",
        "X_pqsR: pqsR蛋白浓度 (ng/mL)"
      ),
      explanation = "描述 pqsR 蛋白的表达，受 pBlue 质粒拷贝数和工程菌生长稀释影响"
    ),
    dX_lacZ = list(
      equation = "dX_lacZ/dt = k_lacZ * activation_P * P_Mini_CTX * (1 - X_lacZ/X_sat_lacZ) - (mu_EC + d_lacZ) * X_lacZ",
      params = c(
        "k_lacZ: lacZ酶合成速率 (1/h)",
        "activation_P: PpqsA启动子激活程度 (无量纲)",
        "P_Mini_CTX: Mini-CTX质粒拷贝数 (拷贝数/cell)",
        "X_sat_lacZ: lacZ酶饱和浓度 (ng/mL)",
        "mu_EC: 工程菌生长速率 (1/h)",
        "d_lacZ: lacZ酶降解速率 (1/h)",
        "X_lacZ: lacZ酶浓度 (ng/mL)"
      ),
      explanation = "描述 lacZ 酶的表达，受 PpqsA 启动子激活、质粒拷贝数和生长稀释调控"
    ),
    dP_pBlue = list(
      equation = "dP_pBlue/dt = r_pBlue * P_pBlue * (1 - P_pBlue/P_max_pBlue)",
      params = c(
        "r_pBlue: pBlue质粒复制速率 (1/h)",
        "P_pBlue: pBlue质粒拷贝数 (拷贝数/cell)",
        "P_max_pBlue: pBlue质粒最大拷贝数 (拷贝数/cell)"
      ),
      explanation = "描述 pBlue 质粒的 Logistic 复制动力学"
    ),
    doNpG_int = list(
      equation = "doNpG_int/dt = k_uptake_oNpG * oNpG_ext * (1 - oNpG_int/oNpG_sat) - k_cat_lacZ * X_lacZ * oNpG_int",
      params = c(
        "k_uptake_oNpG: oNpG摄取速率 (1/h)",
        "oNpG_ext: 外部oNpG浓度 (mM)",
        "oNpG_sat: oNpG饱和浓度 (mM)",
        "k_cat_lacZ: lacZ酶催化效率 (1/h)",
        "X_lacZ: lacZ酶浓度 (ng/mL)",
        "oNpG_int: 胞内oNpG浓度 (mM)"
      ),
      explanation = "描述 oNpG 底物的摄取与 lacZ 酶催化代谢"
    ),
    dY_lacZ = list(
      equation = "dY_lacZ/dt = k_cat_lacZ * X_lacZ * oNpG_int",
      params = c(
        "k_cat_lacZ: lacZ酶催化效率 (1/h)",
        "X_lacZ: lacZ酶浓度 (ng/mL)",
        "oNpG_int: 胞内oNpG浓度 (mM)",
        "Y_lacZ: lacZ酶催化产物浓度 (mM)"
      ),
      explanation = "描述 lacZ 酶催化产物的生成速率"
    ),
    
    # 检测通路II：[PYO-brlR]=>PmexG-gus调控链（去氧）
    dI_PYO = list(
      equation = "dI_PYO/dt = s_PYO * (N_PA^m/(K_PA_PYO + N_PA^m)) - d_PYO * I_PYO",
      params = c(
        "s_PYO: PYO合成速率常数 (1/h)",
        "N_PA: 铜绿假单胞菌浓度 (g/L)",
        "m: PYO合成Hill系数 (无量纲)",
        "K_PA_PYO: PYO合成PA密度半激活常数 (g/L)",
        "d_PYO: PYO降解速率 (1/h)",
        "I_PYO: PYO浓度 (nM)"
      ),
      explanation = "描述 PYO 信号分子的合成与降解，仅受铜绿假单胞菌密度调控"
    ),
    dX_brlR = list(
      equation = "dX_brlR/dt = k_brlR * P_pBlue * (1 - X_brlR/X_sat_brlR) - (mu_EC + d_brlR) * X_brlR",
      params = c(
        "k_brlR: brlR蛋白合成速率 (1/h)",
        "P_pBlue: pBlue质粒拷贝数 (拷贝数/cell)",
        "X_sat_brlR: brlR蛋白饱和浓度 (ng/mL)",
        "mu_EC: 工程菌生长速率 (1/h)",
        "d_brlR: brlR蛋白降解速率 (1/h)",
        "X_brlR: brlR蛋白浓度 (ng/mL)"
      ),
      explanation = "描述 brlR 蛋白的表达，受 pBlue 质粒拷贝数和工程菌生长稀释影响"
    ),
    dX_gus = list(
      equation = "dX_gus/dt = k_gus * activation_M * P_Mini_CTX * (1 - X_gus/X_sat_gus) - (mu_EC + d_gus) * X_gus",
      params = c(
        "k_gus: gus酶合成速率 (1/h)",
        "activation_M: PmexG启动子激活程度 (无量纲)",
        "P_Mini_CTX: Mini-CTX质粒拷贝数 (拷贝数/cell)",
        "X_sat_gus: gus酶饱和浓度 (ng/mL)",
        "mu_EC: 工程菌生长速率 (1/h)",
        "d_gus: gus酶降解速率 (1/h)",
        "X_gus: gus酶浓度 (ng/mL)"
      ),
      explanation = "描述 gus 酶的表达，受 PmexG 启动子激活、质粒拷贝数和生长稀释调控"
    ),
    dP_Mini_CTX = list(
      equation = "dP_Mini_CTX/dt = r_Mini_CTX * P_Mini_CTX * (1 - P_Mini_CTX/P_max_Mini_CTX)",
      params = c(
        "r_Mini_CTX: Mini-CTX质粒复制速率 (1/h)",
        "P_Mini_CTX: Mini-CTX质粒拷贝数 (拷贝数/cell)",
        "P_max_Mini_CTX: Mini-CTX质粒最大拷贝数 (拷贝数/cell)"
      ),
      explanation = "描述 Mini-CTX 质粒的 Logistic 复制动力学"
    ),
    dMuG_int = list(
      equation = "dMuG_int/dt = k_uptake_MuG * MuG_ext * (1 - MuG_int/MuG_sat) - k_cat_gus * X_gus * MuG_int",
      params = c(
        "k_uptake_MuG: MuG摄取速率 (1/h)",
        "MuG_ext: 外部MuG浓度 (mM)",
        "MuG_sat: MuG饱和浓度 (mM)",
        "k_cat_gus: gus酶催化效率 (1/h)",
        "X_gus: gus酶浓度 (ng/mL)",
        "MuG_int: 胞内MuG浓度 (mM)"
      ),
      explanation = "描述 MuG 底物的摄取与 gus 酶催化代谢"
    ),
    dY_gus = list(
      equation = "dY_gus/dt = k_cat_gus * X_gus * MuG_int",
      params = c(
        "k_cat_gus: gus酶催化效率 (1/h)",
        "X_gus: gus酶浓度 (ng/mL)",
        "MuG_int: 胞内MuG浓度 (mM)",
        "Y_gus: gus酶催化产物浓度 (mM)"
      ),
      explanation = "描述 gus 酶催化产物的生成速率"
    )
  )
  
  # 交互菜单（无改动）
  cat("\n=== 参数方程解释系统 ===\n")
  eq_names <- names(eq_explanations)
  print(data.frame(ID = seq_along(eq_names), Equation = eq_names))
  repeat {
    eq_choice <- as.integer(readline("请输入方程编号 (0返回主菜单): "))
    if (eq_choice == 0) break
    if (eq_choice %in% seq_along(eq_names)) {
      selected_eq <- eq_explanations[[eq_names[eq_choice]]]
      cat("\n=== 方程解析 ===\n")
      cat("数学表达式:\n"); cat(selected_eq$equation, "\n\n")
      cat("相关参数:\n"); cat(paste("•", selected_eq$params), sep = "\n")
      cat("\n生物学意义:\n"); cat(selected_eq$explanation, "\n")
      cat("\n------------------------------\n")
    }
  }
}
save(eq_explanations_FUN, file = "ODE files/eq_explanations_FUN.Rdata")
