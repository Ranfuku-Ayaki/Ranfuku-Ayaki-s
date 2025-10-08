rm(list = ls())
CFS_BHDS_AS <- function() {
  #Curve Fitting Software Based on High-Dimensional Search and Azimuth Statistics. Made by RanFuKu. My E-mail:shixiu_yakuchi0324@qq,com , 20251001
  #------------------------ 核心模型函数 ------------------------#
  rm(list = ls())
  model_type <- "biochemical"  # 默认生化模型
  
  # 检测并加载必要的R包
  load_atomic_packages <- function() { 
    # 定义三层依赖结构
    core_packages <- c("tidyverse","randomForest","ggrepel", "viridis","purrr","stringr","jsonlite","lubridate","memoise","pracma","scales","dplyr","tidyr","tensorflow","deSolve", "lhs", "foreach", "doParallel","gridExtra", "ggplot2", "data.table")
    analysis_packages <- c("openxlsx","WGCNA", "infotheo", "minet", "entropy", "circlize", "pheatmap", "plotly", "truncnorm")
    ml_packages <- c("keras", "tensorflow", "caret", "R6", "zoo")
    
    # 逐层安装验证
    install_layer <- function(pkgs, layer_name) {
      cat("Loading", layer_name, "layer dependencies...\n")  
      sapply(pkgs, function(pkg) {
        if (!requireNamespace(pkg, quietly = TRUE)) {
          install.packages(pkg, repos = "https://cloud.r-project.org/", dependencies = TRUE)
        }
        suppressPackageStartupMessages(library(pkg, character.only = TRUE))
        # 版本校验
        if (pkg == "tensorflow" && packageVersion("tensorflow") < "2.4.0") {
          tensorflow::install_tensorflow(version = "2.7.0")
        }
      })
    }
    
    install_layer(core_packages, "Core Computing")
    install_layer(analysis_packages, "Analysis and Visualization")
    install_layer(ml_packages, "Machine Learning")
    if (!requireNamespace("BiocParallel", quietly = TRUE)) {
      BiocManager::install("BiocParallel")
    }
    library(BiocParallel)
    # 只需要设置一次stringsAsFactors
    options(stringsAsFactors = FALSE)
    
    # 计算可用核心数（留一个核心给系统）
    num_cores <- max(1, parallel::detectCores() - 1)  # 确保至少有1个核心可用
    
    closeAllConnections()
    # 设置全局多核心参数
    options(mc.cores = num_cores)
    enableWGCNAThreads()
    # 注册BiocParallel后端（与WGCNA使用相同的核心数，避免冲突）
    if (requireNamespace("BiocParallel", quietly = TRUE)) {
      BiocParallel::register(BiocParallel::SnowParam(
        workers = num_cores,
        type = "SOCK"  # 可选：明确指定集群类型（通常默认即可）
      ))
    }
  }
  load_atomic_packages()  
  #--------------------- 参数承接与初始化 ---------------------#
  #调用最近一次优化的参数并覆盖原始参数，如果是初次运行则使用原始的parameters。
  if(file.exists("PBPP_RESULT/new_parameters.xlsx")){
    Next_Parameters_DF <- openxlsx::read.xlsx("PBPP_RESULT/new_parameters.xlsx")
    Next_Parameters <- as.list(Next_Parameters_DF)
    message("ℹ️The most recently optimized parameters have been used as the parameters to be optimized for this prediction system.")  } else {
    Next_Parameters <- NULL
    message("ℹ️The most recently optimized parameter file does not exist in the specified location, and the original parameters have been used as the parameters to be optimized for this prediction system.")
    }
  #--------------------- 初始状态承接与初始化 ---------------------#
  #调用最近一次优化的初始状态并覆盖初始状态，如果是初次运行则使用原始的initial_state。
  if(file.exists("PBPP_RESULT/new_initial_state.xlsx")){
    Next_Initial_State_DF <- openxlsx::read.xlsx("PBPP_RESULT/new_initial_state.xlsx")
    Next_Initial_State <- as.vector(unlist(t(Next_Initial_State_DF)))
    names(Next_Initial_State) <- colnames(Next_Initial_State_DF)
    message("ℹ️The most recently optimized initial state has been used as the initial state to be optimized for this prediction system.")
    } else {
    Next_Initial_State <- NULL
    message("ℹ️The most recently optimized initial state file does not exist in the specified location, and the original initial state has been used as the initial state to be optimized for this prediction system.")
    }
  #--------------------- 文件命名辅助函数 ---------------------#
  # 新增文件命名函数，确保所有输出文件符合规范
  generate_filename <- function(t_point, selected_var, new_value, description, ext) {
    # 格式化时间点(保留1位小数，并替换小数点为下划线)
    formatted_time <- gsub("\\.", "_", sprintf("%.1s", t_point))
    
    # 格式化数值(保留3位小数)
    formatted_value <- sprintf("%.3s", new_value)
    
    # 替换参数名中的特殊字符
    safe_var <- gsub("[^[:alnum:]_]", "_", selected_var)
    
    # 组合文件名
    unique(paste0(
      "Time_at_", formatted_time, "_",
      safe_var, "_", formatted_value, "_",
      description, ".", ext
    ))
  }
  #--------------------- 列表格式化函数 ---------------------#
  format_list <- function(lst) {
    # 遍历列表中的每个元素
    lapply(lst, function(element) {
      # 如果是列表，递归处理
      if (is.list(element)) {
        format_list(element)
      } else {
        # 检查是否为0，是则保持0
        if (identical(element, 0)) {
          0
        } else {
          # 生成与原元素结构相同的0-1随机数
          if (length(element) > 1) {
            runif(length(element))  # 处理向量
          } else {
            runif(1)  # 处理单个元素
          }
        }
      }
    })
  }
  #--------------------- 核心动力学模型 ---------------------#
  load("ODE files/TBPP_CUBE_model.Rdata")
  load("ODE files/parameters.Rdata")
  load("ODE files/initial_state.Rdata")
  while(TRUE) {
    # 提示用户输入
    cat("If you are not sure whether the model parameters and initial state of the ODE file are acceptable, please format the imported model parameters and initial state: (y/n, press Enter for default no): ")
    user_input <- readLines(n = 1)  # 读取用户输入
    
    # 判断输入是否有效
    if (user_input %in% c("y", "Y")) {
      cat("Performing formatting...\n")
      parameters <- format_list(parameters)
      initial_state <- unlist(as.data.frame(format_list(as.list(initial_state))))
      cat("Formatting completed!\n")
      message("Formatted model parameters:")
      print(unlist(parameters))
      message("Formatted initial state:")
      print(initial_state)
      break  # Exit loop
    } else if (user_input %in% c("n", "N","")) {
      cat("Formatting operation cancelled. Note the display during the optimization phase, error messages may continue to appear. If stuck in an error loop, please use the Esc key.\n")
      break  # Exit loop
    } else {
      cat("Invalid input, please re-enter (y/n).\n")  # Continue loop
    }
  }
  TBPP_Chain_List <- list(
    TBPP_CUBE_model = TBPP_CUBE_model,
    parameters = parameters,
    initial_state = initial_state
  )
  TBPP_CUBE_model <- TBPP_Chain_List[[1]]
  #parameters
  parameters <- TBPP_Chain_List[[2]]
  initial_state <- TBPP_Chain_List[[3]]
  
  times <- seq(0, 48, by = 0.1)
  
  #--------------------- 双向积分主函数 ---------------------#
  TBPP_CUBE <- function(initial_state, parameters, times, model_type, Next_Parameters = NULL, Next_Initial_State = NULL) {
    # --------------------- 前向积分 ---------------------
    if(!is.null(Next_Parameters) && !is.null(Next_Initial_State)){
      forward_solution <- ode(
        y = Next_Initial_State,
        times = times,
        func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
        parms = Next_Parameters,
        method = "vode"
      )
    } else {
      forward_solution <- ode(
        y = initial_state,
        times = times,
        func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
        parms = parameters,
        method = "vode"
      )
    }
    
    # --------------------- 反向积分 ---------------------
    if(!is.null(Next_Parameters) && !is.null(Next_Initial_State)){
      if(model_type == "biochemical"){
        backward_solution <- ode(
          y = Next_Initial_State,
          times = times,
          func = function(t, y, p) TBPP_CUBE_model(t, y, p, direction = "backward", model_type = model_type),
          parms = Next_Parameters,
          method = "vode"
        )
      } else {
        backward_solution <- ode(
          y = Next_Initial_State,
          times = rev(times),
          func = function(t, y, p) TBPP_CUBE_model(t, y, p, direction = "backward", model_type = model_type),
          parms = Next_Parameters,
          method = "vode"
        )
      }
    } else {
      if(model_type == "biochemical"){
        backward_solution <- ode(
          y = initial_state,
          times = times,
          func = function(t, y, p) TBPP_CUBE_model(t, y, p, direction = "backward", model_type = model_type),
          parms = parameters,
          method = "vode"
        )
      } else {
        backward_solution <- ode(
          y = initial_state,
          times = rev(times),
          func = function(t, y, p) TBPP_CUBE_model(t, y, p, direction = "backward", model_type = model_type),
          parms = parameters,
          method = "vode"
        )
      }
    }
    
    # --------------------- 构建双向插值器 ---------------------
    interp_funs <- lapply(colnames(forward_solution)[-1], function(var) {
      list(
        forward = approxfun(forward_solution[, "time"], forward_solution[, var], rule = 2),
        backward = approxfun(backward_solution[, "time"], backward_solution[, var], rule = 2)
      )
    })
    names(interp_funs) <- colnames(forward_solution)[-1]  # 保留变量名
    
    # --------------------- 返回完整结果对象 ---------------------
    if(!is.null(Next_Parameters) && !is.null(Next_Initial_State)){
      return(list(
        solution = forward_solution,        # 前向预测结果矩阵
        backward_solution = backward_solution,  # 反向预测结果矩阵
        interp_funs = interp_funs,          # 双向插值函数列表
        initial_state = Next_Initial_State,      # 初始状态向量（原始初始状态位置被优化初始状态覆盖）
        parameters = Next_Parameters        # 参数列表（原始参数位置被优化参数覆盖）
      ))
    } else {
      return(list(
        solution = forward_solution,        # 前向预测结果矩阵
        backward_solution = backward_solution,  # 反向预测结果矩阵
        interp_funs = interp_funs,          # 双向插值函数列表
        initial_state = initial_state,      # 初始状态向量
        parameters = parameters             # 参数列表（保留原始参数）
      ))
    }
  }
  
  #--------------------- 衔接验证系统 ---------------------#
  validate_continuity <- function(full_solution, new_parameters, t_point, Auto = NULL) {
    t_idx <- which.min(abs(full_solution[, "time"] - t_point))
    left_deriv <- TBPP_CUBE_model(t_point, full_solution[t_idx, -1], new_parameters, model_type = "forward")
    right_deriv <- TBPP_CUBE_model(t_point, full_solution[t_idx, -1], new_parameters, model_type = "backward")
    if(!is.null(Auto)){
      if (any(abs(left_deriv[[1]] - right_deriv[[1]]) > 0.05*abs(left_deriv[[1]]))) {
        warning("Discontinuity in dynamics at the junction point! It is recommended to reduce the unit time step")
      } else {
        cat("ℹ️Dynamics at the junction point are continuous.                                                                                               ")
      }
    } else {
      if (any(abs(left_deriv[[1]] - right_deriv[[1]]) > 0.05*abs(left_deriv[[1]]))) {
        warning("Discontinuity in dynamics at the junction point! It is recommended to reduce the unit time step")
      } else {
        message("ℹ️Dynamics at the junction point are continuous.")
      }
    }
  }
  
  #--------------------- 增强型预测函数 ---------------------#
  enhanced_predict <- function(tbpp_result, t_point, selected_var, new_value, output_dir = "PBPP_RESULT", Next_Parameters = NULL, Next_Initial_State = NULL, Auto = NULL, Exp_DF = NULL, ASD, new_PI_LIST_TRUE, Exp_RPI) {
    user_time <- t_point
    user_var <- selected_var 
    user_value <- new_value 
    
    user_dir <- output_dir 
    
    if(is.null(Next_Parameters) && is.null(Next_Initial_State)){
      Next_Parameters <- tbpp_result$parameters
      Next_Initial_State <- tbpp_result$initial_state
    }
    if(ASD == "A" || ASD == "a"){
      # 计算new_parameters与new_initial_state，
      if(!is.null(Auto)){
        NEW_PI <- compute_new_PI(
          predicted_solution_cut = NULL,
          TBPP_CUBE_model = TBPP_CUBE_model,
          parameters = Next_Parameters,
          initial_state = Next_Initial_State,
          model_type = model_type,
          user_time = user_time,
          tbpp_result = tbpp_result,
          Auto = Auto,
          Type = "ALL",
          times = times,
          user_value = user_value,
          selected_var = selected_var
        )
        new_PI_LIST <- NEW_PI$new_PI_LIST
      } else {
        NEW_PI <- compute_new_PI(
          predicted_solution_cut = NULL,
          TBPP_CUBE_model = TBPP_CUBE_model,
          parameters = Next_Parameters,
          initial_state = Next_Initial_State,
          model_type = model_type,
          user_time = user_time,
          tbpp_result = tbpp_result,
          Auto = NULL,
          Type = "ALL",
          times = times,
          user_value = user_value,
          selected_var = selected_var
        )
        new_PI_LIST <- NEW_PI$new_PI_LIST
      }
      
      parameters <- as.list(NEW_PI$Last_parameters)
      initial_state <- unlist(NEW_PI$Last_initial_state)
      
      new_parameters <- NEW_PI$new_parameters
      new_initial_state_list <- NEW_PI$new_initial_state
      if(is.null(Auto)){
        message("✅The parameters obtained from this optimization have been generated.")
      }
      new_initial_state <- unlist(new_initial_state_list)
      if(is.null(Auto)){
        message("✅The initial state obtained from this optimization has been generated.")
      }
    } else {
      if(!is.null(Next_Parameters) && !is.null(Next_Initial_State)){
        new_parameters <- as.list(Next_Parameters)
        new_initial_state <- unlist(Next_Initial_State)
      } else {
        new_parameters <- as.list(parameters)
        new_initial_state <- unlist(initial_state)
      }
    }
    
    save_TRUE_new_parameters <- function() {
      write.table(
        data.frame(
          Parameter = names(new_parameters),
          Value = unlist(new_parameters)
        ),
        file.path("PBPP_RESULT", "True_last_parameter_config.txt"),
        sep = "=",
        row.names = FALSE
      )
    }
    save_TRUE_new_parameters()  # 保存最新参数
    save_TRUE_new_initial_state <- function() {
      write.table(
        data.frame(
          Initial_state = names(new_initial_state),
          Value = new_initial_state
        ),
        file.path("PBPP_RESULT", "True_last_initial_state_config.txt"),
        sep = "=",
        row.names = FALSE
      )
    }
    save_TRUE_new_initial_state()  # 保存最新初始状态
    
    full_solution <- ode(
      y = new_initial_state,
      times = times,
      func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
      parms = new_parameters,
      method = "vode"
    ) 
    
    if(is.null(Auto)){
      message("✅The simulation of the ordinary differential equation system based on the parameters obtained from this optimization has been completed.")
      }
    if(!is.null(Auto)){
      validate_continuity(full_solution, new_parameters, t_point = 24, Auto = Auto)
    } else {
      validate_continuity(full_solution, new_parameters, t_point = 24, Auto = NULL)
    }
    TPT <- NULL
    while(TRUE) {
      #TPT <- readline(prompt = "输入你想查看的时间刻：")
      TPT <- 0
      # 检查是否为空输入
      if(TPT == "") {
        cat("Input cannot be empty, please re-enter.\n")
        next
      }
      
      # 尝试转换为数值型
      TPT <- as.numeric(TPT)
      
      # 检查转换是否成功（是否为数值且不是NA）
      if(is.numeric(TPT) && !is.na(TPT)) {
        #cat("你输入的时间刻是：", TPT, "\n")
        TPT <- 0
        break  # 输入有效，退出循环
      } else {
        cat("Invalid input, please enter a numeric time point.\n")
        }
    }
    TIME_VEC <- seq(0.1, 48, by = 0.1)
    Exp_DFA <- data.frame(
      time_index = 1:480,
      VALUE = 1:480
    )
    rownames(Exp_DFA) <- 1:nrow(Exp_DFA)
    picked_time <- TIME_VEC[round(seq(1, length(TIME_VEC), length.out = nrow(Exp_DFA)))]
    rownames(Exp_DFA) <- picked_time
    
    TPTT <- as.numeric(rownames(Exp_DFA[Exp_DFA$time_index %in% TPT,]))
    user_time <- TPTT
    if(ASD == "A" || ASD == "a"){
      if(is.null(Auto)){
        # User selects the type of graph to save
        cat("\nPlease select the type of graph to save (enter the number, separate multiple with commas):\n",
            "1. Model parameter optimization history curve\n",
            "2. Initial state optimization history curve\n",
            "3. Prediction-measurement relative error iteration curve\n",
            "4. Save all\n",
            "5. Save none, skip this step")
        while (TRUE) {
          plot_choices <- readline(prompt = "> ")
          if (grepl("^[1-5,]+$", plot_choices)) break
          cat("Error: Please enter numbers 1-5, separate multiple choices with commas\n")
        }
        plot_choices <- unlist(strsplit(plot_choices, ","))
        if("5" %in% plot_choices){
          message("Skipped.")
        } else {
          # Call plotting functions based on selection and pass additional parameters
          if ("1" %in% plot_choices || "4" %in% plot_choices) {
            CHANGE_PP_Plot_FUN(new_PI_LIST$CHANGE_PP,user_dir,user_var)
          }
          if ("2" %in% plot_choices || "4" %in% plot_choices) {
            CHANGE_IS_Plot_FUN(new_PI_LIST$CHANGE_IS,user_dir,user_var)
          }
          if ("3" %in% plot_choices || "4" %in% plot_choices) {
            RGCCEV_plot(new_PI_LIST$VALUE_POINTS,user_dir,user_var)
          }
        }
      }
    }
    # 计算评估指标
    metrics <- calculate_metrics(
      orig_sol = tbpp_result$solution, 
      pred_sol = full_solution, 
      new_parameters = parameters,
      Next_Parameters = new_parameters,
      new_initial_state = initial_state,
      Next_Initial_State = new_initial_state)
    if(ASD == "A" || ASD == "a"){
      # 构建最终结果对象
      PBPP_RESULTS <- list(
        original_solution = tbpp_result$solution,
        predicted_solution = full_solution,
        metrics = metrics,
        new_parameters = new_parameters,
        new_initial_state = new_initial_state,
        new_PI_LIST = new_PI_LIST
      )
    } else {
      if(new_PI_LIST_TRUE){
        new_PI_LIST <-  Exp_RPI$new_PI_LIST
        PBPP_RESULTS <- list(
          original_solution = tbpp_result$solution,
          predicted_solution = full_solution,
          metrics = metrics,
          new_parameters = new_parameters,
          new_initial_state = new_initial_state,
          new_PI_LIST = new_PI_LIST
        )
      } else {
        PBPP_RESULTS <- list(
          original_solution = tbpp_result$solution,
          predicted_solution = full_solution,
          metrics = metrics,
          new_parameters = new_parameters,
          new_initial_state = new_initial_state,
          new_PI_LIST = NULL
        )
        
      }
      
    }
    return(PBPP_RESULTS)
  }
  importance_Parameters_Plot <- function(Exp_Result){
    SOLT_LIST <- Exp_Result$SOLT_LIST #SOLT_LIST是一个列表，其中储存着若干数据框。这些数据框行数列数均相同。它们拥有同样的行列名，第一列是时间time，其他列都是状态变量。这意味着每一列都是一个曲线。
    PARA_LIST <- Exp_Result$PARA_LIST
    IS_LIST <- Exp_Result$IS_LIST
    COD_SWCD <- function(x1, x2) {  #这个是曲线形态差异的比较器，兼顾了高度，水平对称，形状的差异比较器。
      align_first_point <- function(value, baseline) {
        # 处理输入格式
        if (is.data.frame(value)) value <- unlist(value)
        if (is.data.frame(baseline)) baseline <- unlist(baseline)
        
        # 检查输入有效性
        if (length(value) == 0 || length(baseline) == 0) {
          stop("The input value and baseline cannot be empty")
          }
        
        # 生成原始x坐标
        x_value_original <- seq_along(value)
        x_baseline_original <- seq_along(baseline)
        
        # 确定统一的x坐标范围和点数
        min_x <- min(min(x_value_original), min(x_baseline_original))
        max_x <- max(max(x_value_original), max(x_baseline_original))
        num_points <- max(length(value), length(baseline))
        aligned_x <- seq(from = min_x, to = max_x, length.out = num_points)
        
        # 插值得到x对齐后的y值（保持原始形状）
        value_interpolated <- approx(
          x = x_value_original, 
          y = value, 
          xout = aligned_x, 
          method = "linear", 
          rule = 2
        )$y
        
        baseline_interpolated <- approx(
          x = x_baseline_original, 
          y = baseline, 
          xout = aligned_x, 
          method = "linear", 
          rule = 2
        )$y
        
        # 计算平移量：使baseline的第一个点与value的第一个点y值相同
        translation <- value_interpolated[1] - baseline_interpolated[1]
        baseline_translated <- baseline_interpolated + translation
        
        # 仅返回对齐后的两种曲线
        list(
          value = data.frame(x = aligned_x, y = value_interpolated),
          baseline = data.frame(x = aligned_x, y = baseline_translated)
        )
      }
      NuToAc <- function(x){
        if(any(x<=0)){
          M <- abs(min(x)) + 1
          x <- M + x
        } else {
          x <- x
        }
      }
      MaxMseGet <- function(v1, v2){
        v1 <- NuToAc((v1))
        v2 <- NuToAc((v2))
        wv <- 1:length(v1)
        vw1 <- v1 * wv
        vw2 <- v2 * wv
        D1 <- outer(vw1, vw1, "-")
        D2 <- outer(vw2, vw2, "-")
        MSE <- mean((D1 - D2) ^ 2)
        return(MSE)
      }
      HA_MSE <- function(x1,x2){
        #数据框转向量
        v1 <- unlist(x1)
        v2 <- unlist(x2)
        vec1 <- c(v1[1],v1)
        vec2 <- c(v2[1],v2)
        vec3 <- c(0,v2)
        vec4 <- c(0,v1)
        
        MseO <- MaxMseGet(vec1, vec2) #无视高度的mse
        MseH <- MaxMseGet(vec3, vec4) #考虑高度的mse
        return(max(MseO,MseH))
      }
      return(HA_MSE(x1,x2))
    }
    
    #我们期望使用COD_SWCD比较器将SOLT_LIST的数据框的第一个数据框与第i个数据框中对应状态变量一一比较，除过时间列。
    #这意味着最终我们可以得到一个行数等于length(SOLT_LIST)，行数等于数据框列数-1的数据框COD_SWCD_DF。
    
    library(purrr)
    library(dplyr)
    library(ggplot2) # 确保加载ggplot2（避免主题函数报错）
    library(tidyr)   # 确保加载tidyr（pivot_longer依赖）
    
    # 修复后的实现
    if (length(SOLT_LIST) == 0) stop("SOLT_LIST cannot be empty!")
    
    # 检查列名一致性
    all_colnames <- map(SOLT_LIST, colnames)
    if (!all(map_lgl(all_colnames, ~identical(.x, all_colnames[[1]])))) {
      stop("The column names of all data frames in SOLT_LIST must be consistent!")
      }
    
    # 提取基准数据
    baseline_df <- SOLT_LIST[[1]]
    time_col <- "time"
    state_vars <- setdiff(colnames(baseline_df), time_col)
    baseline_state_data <- baseline_df[state_vars]
    
    # 改进的计算函数 - 确保返回标准数值向量
    calc_cod_single_df <- function(current_df) {
      # 为每个变量计算COD值，并确保结果是数值
      results <- map(
        .x = state_vars,
        .f = function(var) {
          baseline_vec <- as.numeric(baseline_state_data[[var]])
          current_vec <- as.numeric(current_df[[var]])
          # 确保计算结果是单个数值
          as.numeric(COD_SWCD(x1 = baseline_vec, x2 = current_vec))
        }
      )
      
      # 转换为命名向量，确保bind_rows能正确处理
      results <- unlist(results)
      names(results) <- state_vars
      results
    }
    
    # 批量处理并显式转换为数据框
    COD_SWCD_DF <- SOLT_LIST %>%
      map(.f = calc_cod_single_df) %>%  # 先得到列表
      bind_rows() %>%                   # 再组合为数据框
      mutate(DF_ID = paste0("DF_", seq_along(SOLT_LIST)), .before = 1)
    
    COD_SWCD_EXPR <- COD_SWCD_DF
    
    LDF <- function(PARA_LIST){
      flatten1 <- function(x) {
        if (is.matrix(x) || is.data.frame(x)) as.vector(as.matrix(x)) else
          if (is.list(x))  unlist(x, recursive = TRUE, use.names = FALSE) else
            as.vector(x)
      }
      
      # 2. 对每个子列表压平 → 补齐长度 -------------------------
      maxLen   <- max(lengths(PARA_LIST))
      PPL      <- lapply(PARA_LIST, function(x) {
        vec <- flatten1(x)
        length(vec) <- maxLen        # 不足补 NA
        vec
      })
      PPL <- as.data.frame(t(as.data.frame(PPL, stringsAsFactors = FALSE)))
      
      return(PPL)
    }
    PPL <- LDF(PARA_LIST)
    ISL <- LDF(IS_LIST)
    # 3. 转 data.frame，列名即子列表名 -----------------------
    if (!exists("parameters") || is.null(names(parameters))) {
      stop("The global variable 'parameters' does not exist or has no names. Please ensure it is a named parameter list!")
    }
    if (!exists("initial_state") || is.null(names(initial_state))) {
      stop("The global variable 'initial_state' does not exist or has no names. Please ensure it is a named initial state list!")
    }
    colnames(PPL) <- names(parameters)
    rownames(PPL) <- 1:nrow(PPL)
    colnames(ISL) <- names(initial_state)
    rownames(ISL) <- 1:nrow(ISL)
    PPIS <- cbind(PPL,ISL)
    colnames(COD_SWCD_EXPR)[1] <- "time"
    COD_SWCD_EXPR[,1] <- 1
    COD_SWCD_EXPR <- COD_SWCD_EXPR %>%
      mutate(across(everything(), ~ .x - last(.x))) #注意，我们考虑了正负。最末行为最优，其余行相对其有正差异值和负差异值，
    
    #现在COD_SWCD_EXPR（迭代差异），PPIS(迭代参数)是行数均相同的数据框。
    X <- PPIS %>% as.matrix()
    Y <- COD_SWCD_EXPR %>% select(-time) %>% as.matrix()
    
    # 加载randomForest包（避免函数调用报错）
    if (!requireNamespace("randomForest", quietly = TRUE)) {
      stop("Please install the randomForest package: install.packages('randomForest')")
      }
    library(randomForest)
    
    # 1. 先随便跑一列，拿到参数名（行名）
    param_names <- rownames(randomForest(X, Y[, 1], ntree = 1)$importance)
    
    # 2. 逐列跑 RF，空 importance 补 0
    imp_raw <- map(colnames(Y), function(col) {
      rf_tmp <- randomForest(X, Y[, col], ntree = 2000, importance = TRUE)
      imp <- rf_tmp$importance[, "IncNodePurity"]
      if (length(imp) == 0) imp <- setNames(rep(0, length(param_names)), param_names)
      imp
    }) %>% set_names(colnames(Y))
    
    # 3. 组装成 tibble，行名变列
    imp_df <- bind_cols(
      parameter = param_names,
      map_dfc(imp_raw, as.numeric)
    )
    
    # 确保 imp_df 行=参数，列=状态变量（含 parameter 列）
    imp_long <- imp_df %>%
      pivot_longer(-parameter, names_to = "state", values_to = "imp")
    plot_state_imp <- function(st, dat = imp_long, top_n = 15) {
      dat %>%
        filter(state == st) %>%
        slice_max(imp, n = top_n) %>%
        ggplot(aes(reorder(parameter, imp), imp)) +
        geom_col(fill = "#00BFC4", width = .6) +
        coord_flip() +
        theme_minimal(base_size = 14) +
        labs(title = paste("Top drivers for", st),
             x = NULL, y = "IncNodePurity")
    }
    ## 一次性把前 6 个状态变量拼成一张多面板图
    imp_long_norm <- imp_long %>%
      group_by(state) %>%
      mutate(
        imp_01   = imp / max(imp),      # 0-1
        imp_pct  = imp_01 * 100         # 百分制
      )
    plt <- imp_long_norm %>%
      group_by(state) %>%
      slice_max(imp_01, n = 10) %>%
      ggplot(aes(reorder(parameter, imp_01), imp_01)) +
      geom_col(fill = "#F8766D", width = .6) +
      coord_flip() +
      facet_wrap(~state, ncol = 3, scales = "free_y") +
      theme_minimal(base_size = 14) +
      theme(
        plot.background = element_rect(fill = "#F0F8F0", color = NA),  # 淡绿色背景
        panel.background = element_rect(fill = "#F0F8F0", color = NA),
        # ---------------------- 关键修改：缩小y标签 ----------------------
        axis.text.y = element_text(size = 5),  # y轴数值文本（参数名），默认14→缩小到8
        axis.title.y = element_text(size = 10) # y轴标题（Relative importance...），默认14→缩小到10
        # ------------------------------------------------------------------
      ) +
      labs(
        x = NULL,
        y = "Relative importance (0-1 within state)",
        title = "Top 10 Parameters Driving Each State Variable",
        subtitle = "Importance normalized within-state to remove scale effects"
      )
    return(plt)
  }
  plot_pca_loadings <- function(Exp_Result,
                                npc       = 2,
                                png_name  = "exquisite_loadings_allParams.png",
                                width     = 10,  # 宽度设置为与高度相同
                                height    = 10, # 高度与宽度保持一致
                                dpi       = 320,
                                seed      = 123) {
    
    ## 0. 依赖检查 ----------------------------------------------------------
    req_pkgs <- c("tidyr", "dplyr", "ggplot2", "ggrepel", "viridis")
    miss_pkgs <- req_pkgs[!req_pkgs %in% installed.packages()[, "Package"]]
    if (length(miss_pkgs)) stop("Please install the missing packages first: ", paste(miss_pkgs, collapse = ", "))
    
    ## 1. 组装完整数据 -------------------------------------------------------
    Expr <- unique(dplyr::bind_rows(Exp_Result$Training_Data,
                                    Exp_Result$PIV_df))
    
    ## 2. 备份列名 & 零列索引 -------------------------------------------------
    zero_idx  <- colSums(Expr != 0) == 0          # 全零列逻辑索引
    col_names <- names(Expr)
    
    ## 3. 仅保留参数列 -------------------------------------------------------
    param_only <- Expr %>% dplyr::select(-best_gap, -best_RMD)
    
    ## 4. 给全零列注入极小方差 ------------------------------------------------
    set.seed(seed)
    eps <- 1e-12
    param_only[, zero_idx] <- rnorm(sum(zero_idx) * nrow(param_only),
                                    mean = 0, sd = sqrt(eps))
    
    ## 5. 标准化 & PCA --------------------------------------------------------
    param_scaled <- scale(param_only)             # 均值 0，方差 1（零列方差 ≈ eps）
    pca          <- prcomp(param_scaled, scale. = FALSE)
    
    ## 6. 构造载荷数据框 ------------------------------------------------------
    loadings <- as.data.frame(pca$rotation[, 1:npc])
    loadings$param <- rownames(loadings)
    loadings$len   <- sqrt(rowSums(loadings[,1:2]^2))   # 欧氏长度
    loadings$isZero <- zero_idx[colnames(param_only)]  # 与参数列对齐
    
    ## 7. 颜色/字体映射 -------------------------------------------------------
    loadings <- loadings %>%
      dplyr::mutate(
        col  = ifelse(isZero, "grey60",
                      viridis::viridis(1, begin = 0.15, end = 0.85)),
        font = ifelse(isZero, "italic", "plain")
      )
    ## 8. 绘图 ----------------------------------------------------------------
    ## 8.0 放大坐标范围（expand 越大越分散）
    expand <- 1
    xlim <- c(-1, 1) * max(abs(loadings$PC1)) * expand
    ylim <- c(-1, 1) * max(abs(loadings$PC2)) * expand
    
    plt <- ggplot(loadings, aes(x = .data[["PC1"]], y = .data[["PC2"]])) +
      
      # 8.1 箭头主体
      geom_segment(aes(xend = .data[["PC1"]], yend = .data[["PC2"]],
                       colour = col,
                       linewidth = ifelse(isZero, 0.15, len)),
                   lineend = "round",
                   arrow   = arrow(length = unit(0.15, "cm"))) +
      scale_colour_identity() +
      scale_linewidth_continuous(range = c(0.1, 0.1), guide = "none") +
      
      # 8.2 根部小点
      geom_point(aes(size = len), shape = 16, alpha = 0.5, colour = "grey20") +
      
      # 8.3 参数标签
      ggrepel::geom_text_repel(
        aes(label = param, fontface = font, colour = col),
        size = ifelse(loadings$isZero, 2.5, 3.5),
        box.padding   = 0.35,
        point.padding = 0.3,
        segment.color = "grey50",
        segment.alpha = 0.4,
        max.overlaps  = 30) +
      
      # 8.4 固定 1:1 比例 + 放大坐标轴
      coord_fixed(ratio = 0.3, xlim = xlim, ylim = ylim) +
      
      labs(title = sprintf("PCA loading plot — top %d PCs (all params retained)", npc),
           subtitle = "Grey italic = originally all-zero columns (negligible loadings)",
           x = sprintf("PC1 (%.1f %%)", summary(pca)$importance[2, 1] * 100),
           y = sprintf("PC2 (%.1f %%)", summary(pca)$importance[2, 2] * 100)) +
      
      theme_minimal()  +
      theme(legend.position = "none",
            panel.grid.minor = element_blank(),
            plot.title       = element_text(size = 14, face = "bold"),
            panel.background = element_rect(fill = "#FFF9E6", color = NA),
            plot.background  = element_rect(fill = "#FFF9E6", color = NA))
    
    return(plt) 
  }
  #--------------------- 迭代优化变量MSE变化图 ---------------------#
  plot_solution_MSE <- function(new_solution_group, Exp_DF) {
    # 检查输入是否有效
    if (length(new_solution_group) < 1) {
      stop("new_solution_group must contain at least 1 element to calculate MSE")
      }
    
    ExpColName2 <- colnames(Exp_DF)[2]
    ExpRowNum <- nrow(Exp_DF)
    x_name <- paste0("Iteration solution index (total: ", ExpRowNum, ")")
    
    mse_results_DF <- data.frame()
    
    # 循环计算所有相邻解决方案的MSE（避免索引越界）
    for (i in 2:length(new_solution_group)) {  # 从第2个元素开始
      solution <- new_solution_group[[i]]
      j <- i - 1  # 只与前一个方案比较（避免j=0）
      sol1 <- new_solution_group[[j]]
      
      # 合并数据并检查是否为空
      merged_sol <- merge(sol1, solution, by = "time", suffixes = c("_1", "_2"))
      if (nrow(merged_sol) == 0) {
        warning(paste0("Combined solution ", j, " and ", i, " is empty, skipping calculation"))
        next
      }
      
      variables <- setdiff(colnames(sol1), "time")  # 更安全的变量提取方式
      if (length(variables) == 0) {
        warning("No valid variable columns found (empty after excluding time column)")
        next
      }
      
      # 计算MSE
      mse_results <- sapply(variables, function(var) {
        col1 <- paste0(var, "_1")
        col2 <- paste0(var, "_2")
        if (!all(c(col1, col2) %in% colnames(merged_sol))) {
          warning(paste0("Variable ", var, " does not exist in the merged data"))
          return(NA)
        }
        mean((merged_sol[[col1]] - merged_sol[[col2]])^2, na.rm = TRUE)
      })
      
      # 整理结果并添加到数据框
      mse_results_Per <- as.data.frame(t(mse_results))
      rownames(mse_results_Per) <- paste0(j, "~", i)
      mse_results_DF <- rbind(mse_results_DF, mse_results_Per)
    }
    
    # 检查是否有有效结果
    if (nrow(mse_results_DF) == 0) {
      stop("No valid MSE results were calculated, please check the input data")
      }
    
    # 转换为长格式
    mse_long <- mse_results_DF %>%
      mutate(pair = rownames(.)) %>%
      separate(pair, into = c("sol1", "solution"), sep = "~") %>%
      tidyr::pivot_longer(cols = -c(sol1, solution),
                          names_to = "var",
                          values_to = "mse") %>%
      mutate(across(c(sol1, solution), as.numeric))  # 确保索引为数值型
    
    # 处理MSE为0的情况（避免log10(0)错误）
    mse_long$mse <- ifelse(mse_long$mse == 0, 1e-10, mse_long$mse)
    
    # 计算坐标轴范围
    min_mse <- min(mse_long$mse, na.rm = TRUE)
    max_mse <- max(mse_long$mse, na.rm = TRUE)
    min_exp <- floor(log10(min_mse))
    max_exp <- ceiling(log10(max_mse))
    breaks <- 10^(min_exp:max_exp)
    
    # 绘图
    p <- ggplot(mse_long, aes(solution, mse, colour = var)) +
      geom_line(linewidth = 0.6) +
      geom_smooth(se = FALSE, span = 0.3, linetype = 2) +
      scale_y_log10(breaks = breaks, labels = scales::label_scientific()) +
      labs(
        title = paste0("MSE trend of ", ExpColName2, " (log10 scale)"),
        x = x_name,
        y = paste0("MSE (log10) of ", ExpColName2)
      ) +
      theme_minimal()
    
    return(p)
  }
  #--------------------- 全变量时间序列绘图 ---------------------#
  plot_all_trajectories <- function(Type, solution, filename, user_input, output_dir) {
    cuRrent_TimE <- format(Sys.time(), "%Y%m%d_%H%M%S")
    if(Type == "Squared_Error"){
      # 提取变量名（排除时间列）
      vars <- colnames(solution)[-1]  
      
      # 创建存储图形的列表
      plot_list <- list()
      
      # 为每个变量生成ggplot2图形
      for (var in vars) {
        p <- ggplot(data = as.data.frame(solution), aes(x = time, y = .data[[var]])) +
          geom_line(color = "steelblue", linewidth = 0.8) +
          labs(title = paste("Squared_Error of ", var),
               x = "Time (index)", y = var) +
          theme_minimal(base_size = 12) +
          theme(
            panel.grid.major = element_line(color = "grey90"),
            panel.grid.minor = element_blank(),
            plot.title = element_text(face = "bold", hjust = 0.5)
          ) +
          scale_x_continuous(limits = c(0, 48), breaks = seq(0, 48, by = 6))
        plot_list[[var]] <- p
      }
      
      # 组合图形并保存
      pdf(file.path(output_dir, paste0(filename, "_trajectories_",cuRrent_TimE,".pdf")), 
          width = 12, height = 8)
      print(grid.arrange(grobs = plot_list, ncol = 3))
      dev.off()
      
      return(plot_list)
    }
    if(Type == "Last"){
      # 提取变量名（排除时间列）
      vars <- colnames(solution)[-1]  
      
      # 创建存储图形的列表
      plot_list <- list()
      
      # 为每个变量生成ggplot2图形
      for (var in vars) {
        p <- ggplot(data = as.data.frame(solution), aes(x = time, y = .data[[var]])) +
          geom_line(color = "steelblue", linewidth = 0.8) +
          labs(title = paste("Last ", var),
               x = "Time (index)", y = var) +
          theme_minimal(base_size = 12) +
          theme(
            panel.grid.major = element_line(color = "grey90"),
            panel.grid.minor = element_blank(),
            plot.title = element_text(face = "bold", hjust = 0.5)
          ) +
          scale_x_continuous(limits = c(0, 48), breaks = seq(0, 48, by = 6))
        plot_list[[var]] <- p
      }
      
      # 组合图形并保存
      pdf(file.path(output_dir, paste0(filename, "_trajectories_",cuRrent_TimE,".pdf")), 
          width = 12, height = 8)
      print(grid.arrange(grobs = plot_list, ncol = 3))
      dev.off()
      
      return(plot_list)
    }
    if(Type == "Predicted"){
      # 提取变量名（排除时间列）
      vars <- colnames(solution)[-1]  
      
      # 创建存储图形的列表
      plot_list <- list()
      
      # 为每个变量生成ggplot2图形
      for (var in vars) {
        p <- ggplot(data = as.data.frame(solution), aes(x = time, y = .data[[var]])) +
          geom_line(color = "steelblue", linewidth = 0.8) +
          labs(title = paste("Predicted ", var),
               x = "Time (index)", y = var) +
          theme_minimal(base_size = 12) +
          theme(
            panel.grid.major = element_line(color = "grey90"),
            panel.grid.minor = element_blank(),
            plot.title = element_text(face = "bold", hjust = 0.5)
          ) +
          scale_x_continuous(limits = c(0, 48), breaks = seq(0, 48, by = 6))
        plot_list[[var]] <- p
      }
      
      # 组合图形并保存
      pdf(file.path(output_dir, paste0(filename, "_trajectories_",cuRrent_TimE,".pdf")), 
          width = 12, height = 8)
      print(grid.arrange(grobs = plot_list, ncol = 3))
      dev.off()
      
      return(plot_list)
    }
    
  }
  
  #--------------------- 模型参数优化历史曲线图 -----------------------#
  CHANGE_PP_Plot_FUN <- function(df, file_name, user_var, base_width = 5, base_height = 4) {
    
    # Data transformation: wide format -> long format, and remove missing values
    long_df <- df %>%
      dplyr::mutate(iteration = dplyr::row_number()) %>%  # Add x-axis coordinates (row numbers)
      tidyr::pivot_longer(
        cols = -iteration,
        names_to = "curve_name",
        values_to = "y_value"
      ) %>%
      tidyr::drop_na() %>%
      dplyr::mutate(curve_name = paste0(curve_name, " Variation"))  # Subplot title with "Variation" suffix
    
    # Calculate number of columns to determine canvas size
    n_curves <- length(unique(long_df$curve_name))
    
    # Calculate number of plots per row for reasonable layout (square root based)
    plots_per_row <- max(1, floor(sqrt(n_curves)))
    num_rows <- ceiling(n_curves / plots_per_row)
    
    # Calculate total width and height based on number of subplots
    total_width <- plots_per_row * base_width
    total_height <- num_rows * base_height
    
    # Create plot (each curve in a separate subplot)
    p <- ggplot2::ggplot(long_df, ggplot2::aes(x = iteration, y = y_value)) +
      ggplot2::geom_line(color = "#3498db", linewidth = 0.7) +  # Curve style
      # Each curve in a separate subplot, using curve name as subplot title
      ggplot2::facet_wrap(~ curve_name, scales = "free_y", ncol = plots_per_row) +
      ggplot2::labs(
        x = "Iteration Number",  # X-axis label in English
        y = "Dimensionless Value",  # Y-axis label
        title = "Parameter Exploration History Curves"  # Main title
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5, size = 14, face = "bold"),
        strip.text.x = ggplot2::element_text(size = 10, face = "bold"),  # Subplot title style
        axis.title = ggplot2::element_text(size = 11),
        panel.spacing = ggplot2::unit(1.2, "lines")  # Adjust panel spacing
      )
    cuRrent_TimE <- format(Sys.time(), "%Y%m%d_%H%M%S")
    
    # Save as PDF
    ggplot2::ggsave(
      filename = paste0(file_name,"/", user_var, "：","Parameter Exploration History Curves ",cuRrent_TimE,".pdf"),
      plot = p,
      device = "pdf",
      width = total_width,
      height = total_height,
      units = "in"
    )
    
    message(paste("Plot saved as:", paste0(file_name,"/", user_var, "：","Parameter Exploration History Curves ",cuRrent_TimE,".pdf")))
  }
  #----------------------- 初始状态优化历史曲线图 -----------------------#
  CHANGE_IS_Plot_FUN <- function(df, file_name, user_var, base_width = 5, base_height = 4) {
    # Data transformation: wide format -> long format, and remove missing values
    long_df <- df %>%
      dplyr::mutate(iteration = dplyr::row_number()) %>%  # Add x-axis coordinates (row numbers)
      tidyr::pivot_longer(
        cols = -iteration,
        names_to = "curve_name",
        values_to = "y_value"
      ) %>%
      tidyr::drop_na() %>%
      dplyr::mutate(curve_name = paste0(curve_name, " Variation"))  # Subplot title with "Variation" suffix
    
    # Calculate number of columns to determine canvas size
    n_curves <- length(unique(long_df$curve_name))
    
    # Calculate number of plots per row for reasonable layout (square root based)
    plots_per_row <- max(1, floor(sqrt(n_curves)))
    num_rows <- ceiling(n_curves / plots_per_row)
    
    # Calculate total width and height based on number of subplots
    total_width <- plots_per_row * base_width
    total_height <- num_rows * base_height
    
    # Create plot (each curve in a separate subplot)
    p <- ggplot2::ggplot(long_df, ggplot2::aes(x = iteration, y = y_value)) +
      ggplot2::geom_line(color = "#3498db", linewidth = 0.7) +  # Curve style
      # Each curve in a separate subplot, using curve name as subplot title
      ggplot2::facet_wrap(~ curve_name, scales = "free_y", ncol = plots_per_row) +
      ggplot2::labs(
        x = "Iteration Number",  # X-axis label in English
        y = "Dimensionless Value",  # Y-axis label
        title = "Initial State Exploration History Curves"  # Main title
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5, size = 14, face = "bold"),
        strip.text.x = ggplot2::element_text(size = 10, face = "bold"),  # Subplot title style
        axis.title = ggplot2::element_text(size = 11),
        panel.spacing = ggplot2::unit(1.2, "lines")  # Adjust panel spacing
      )
    cuRrent_TimE <- format(Sys.time(), "%Y%m%d_%H%M%S")
    
    # Save as PDF
    ggplot2::ggsave(
      filename = paste0(file_name,"/", user_var, "：","Initial State Exploration History Curves ",cuRrent_TimE,".pdf"),
      plot = p,
      device = "pdf",
      width = total_width,
      height = total_height,
      units = "in"
    )
    
    message(paste("Plot saved as:", paste0(file_name,"/", user_var, "：","Initial State Exploration History Curves ",cuRrent_TimE,".pdf")))
  }
  #----------------------- 模型参数漂移触发方向改变记录图 -----------------------#
  Parameter_Drift_Change_Plot <- function(df,file_name,user_var){
    # 添加行号作为变量
    df <- df %>%
      mutate(Row = 1:n()) %>%  # 添加行号
      pivot_longer(cols = -Row, names_to = "Parameter", values_to = "Value")  # 转换为长格式
    
    # 创建绘图
    p <- ggplot(df, aes(x = Row, y = Parameter, fill = factor(Value))) +
      geom_tile(color = "white", size = log(1/nrow(df) + 1)) +  # 使用方块表示
      scale_fill_manual(values = c("-1" = "blue", "1" = "red")) +  # 设置颜色
      labs(
        title = "Parameter Drift Direction Trigger Change Chart",  # 英文标题
        x = "Iteration Number(1: Drift direction changed -1: Drift direction unchanged)",  # x轴标签
        y = "Parameter",   # y轴标签
        fill = "Value"     # 图例标题
      ) +
      theme_minimal() +
      theme(
        plot.title = element_text(hjust = 0.5),  # 标题居中
        axis.text.x = element_text(angle = 0, hjust = 0.5)  # x轴文本格式
      )
    cuRrent_TimE <- format(Sys.time(), "%Y%m%d_%H%M%S")
    ggplot2::ggsave(
      filename = paste0(file_name,"/", user_var, "：","Parameter Drift Direction Trigger Change Chart ",cuRrent_TimE,".pdf"),
      plot = p,
      device = "pdf",
      width = log2(nrow(df)),
      height = 10,
      units = "in",
      limitsize = FALSE
    )
    return(p)
  }
  #----------------------- 预测-测定曲线综合差距评估值相对差距迭代曲线图 -----------------------#
  RGCCEV_plot <- function(df,file_name,user_var){
    # 为数据框添加迭代轮数列（1到n）
    df$iteration <- 1:nrow(df)
    
    # 绘制图表
    p <- ggplot(df, aes(x = iteration, y = X1)) +
      geom_line(color = "steelblue", size = 1) +  # 线条样式
      geom_point(color = "darkred", size = 2) +   # 数据点样式
      labs(
        title = "RGCCEV between Predicted and Measured Values - Iteration Rounds",
        x = "Iteration Rounds",
        y = "Relative Gap of Comprehensive Curve Gap Evaluation Values, RGCCEV"
      ) +
      theme_minimal() +
      theme(
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold"), # 标题居中、加粗
        axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.text = element_text(size = 10)
      ) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") # 添加参考线（0值）
    cuRrent_TimE <- format(Sys.time(), "%Y%m%d_%H%M%S")
    
    ggsave(
      filename = paste0(file_name,"/", user_var, "：","Relative Gap of Comprehensive Curve Gap Evaluation Values ",cuRrent_TimE,".pdf"),
      plot = p,
      width = 10,
      height = 6
    )
    message(paste("Plot saved as:", paste0(file_name,"/", user_var, "：","RGCCEV_plot ",cuRrent_TimE,".pdf")))
  }
  #--------------------- 迭代优化预测结果曲面图 ----------------------#
  plot_all_trajectories_3D <- function(new_solution_group, output_dir, Exp_DF, user_var) {
    # 确保输出目录存在
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    }
    
    # 生成时间戳
    current_time <- format(Sys.time(), "%Y%m%d_%H%M%S")
    
    # 提取实验数据列名
    ExpColName2 <- colnames(Exp_DF)[2]
    ExpTimeCol <- colnames(Exp_DF)[1]
    
    # 提取待可视化变量名（排除"time"列）
    var_names <- setdiff(colnames(new_solution_group[[1]]), "time")
    
    # 检查核心变量是否存在
    if (!ExpColName2 %in% var_names) {
      warning(sprintf("Core variable %s is not in the visualization list", ExpColName2))
      }
    
    # 定义HTML文件路径
    html_file <- file.path(output_dir, sprintf(paste0(user_var, "：", "3D_trajectories_%s.html"), current_time))
    
    # 构建HTML头部内容
    html_content <- c(
      "<!DOCTYPE html>",
      "<html>",
      "<head>",
      "<title>3D Trajectory Visualization</title>",
      "<script src='https://cdn.plot.ly/plotly-latest.min.js'></script>",
      "<style>",
      "  .plots-container {",
      "    display: grid;",
      "    grid-template-columns: repeat(auto-fill, minmax(800px, 1fr));",
      "    gap: 30px;",
      "    padding: 20px;",
      "  }",
      "  .plot-container {",
      "    width: 100%;",
      "    height: 700px;",
      "    border: 1px solid #ddd;",
      "    border-radius: 8px;",
      "    box-shadow: 0 2px 10px rgba(0,0,0,0.1);",
      "    padding: 10px;",
      "  }",
      "  .page-title {",
      "    text-align: center;",
      "    font-size: 24px;",
      "    margin: 20px 0;",
      "  }",
      "  .plot-title {",
      "    text-align: center;",
      "    font-size: 18px;",
      "    margin: 10px 0;",
      "  }",
      "</style>",
      "</head>",
      "<body>",
      paste0("<h1 class='page-title'>3D Trajectories for ", ExpColName2, " (", current_time, ")</h1>"),
      "<div class='plots-container'>"
    )
    
    # 生成每个变量的图表容器
    for (i in seq_along(var_names)) {
      var <- var_names[i]
      html_content <- c(html_content,
                        sprintf("<div class='plot-container' id='plot-%d'>", i),
                        sprintf("<div class='plot-title'>3D Trajectory - %s</div>", var),
                        sprintf("<div id='plotly-div-%d'></div>", i),
                        "</div>")
    }
    
    html_content <- c(html_content, "</div>", "<script>")
    
    # 遍历每个变量，生成3D轨迹数据
    for (i in seq_along(var_names)) {
      var <- var_names[i]
      n_iterations <- length(new_solution_group)
      exp_iteration_pos <- n_iterations + 1
      mean_iteration_pos <- n_iterations + 2
      max_y_position <- mean_iteration_pos
      
      # 1. 创建赤橙黄绿青蓝紫渐变色阶
      rainbow_colorscale <- "[
      [0.00, 'rgb(255, 0, 0)'],     // 赤 (红)
      [0.17, 'rgb(255, 165, 0)'],   // 橙
      [0.33, 'rgb(255, 255, 0)'],   // 黄
      [0.50, 'rgb(0, 255, 0)'],     // 绿
      [0.67, 'rgb(0, 255, 255)'],   // 青
      [0.83, 'rgb(0, 0, 255)'],     // 蓝
      [1.00, 'rgb(128, 0, 128)']    // 紫
    ]"
      
      # 2. 为每个迭代创建单独的轨迹，使用彩虹色映射
      all_traces <- list()
      
      for (iter in seq_along(new_solution_group)) {
        solution <- new_solution_group[[iter]]
        valid_idx <- complete.cases(solution$time, solution[[var]])
        time_vals <- solution$time[valid_idx]
        value_vals <- solution[[var]][valid_idx]
        
        # 计算该迭代对应的颜色值（归一化到0-1范围）
        color_value <- (iter - 1) / (n_iterations - 1)  # 归一化
        
        # 根据彩虹色渐变计算RGB值
        r <- ifelse(color_value < 0.17, 255,
                    ifelse(color_value < 0.33, 255,
                           ifelse(color_value < 0.50, 255 - (color_value - 0.33)*2*255,
                                  ifelse(color_value < 0.67, 0,
                                         ifelse(color_value < 0.83, 0,
                                                (color_value - 0.83)*6*128)))))
        
        g <- ifelse(color_value < 0.17, (color_value)*6*165,
                    ifelse(color_value < 0.33, 165 + (color_value - 0.17)*6*90,
                           ifelse(color_value < 0.50, 255,
                                  ifelse(color_value < 0.67, 255 - (color_value - 0.50)*6*255,
                                         ifelse(color_value < 0.83, 0, 0)))))
        
        b <- ifelse(color_value < 0.17, 0,
                    ifelse(color_value < 0.33, 0,
                           ifelse(color_value < 0.50, 0,
                                  ifelse(color_value < 0.67, (color_value - 0.50)*6*255,
                                         ifelse(color_value < 0.83, 255,
                                                128 - (color_value - 0.83)*6*128)))))
        
        r <- round(ifelse(r < 0, 0, ifelse(r > 255, 255, r)))
        g <- round(ifelse(g < 0, 0, ifelse(g > 255, 255, g)))
        b <- round(ifelse(b < 0, 0, ifelse(b > 255, 255, b)))
        
        all_traces[[length(all_traces) + 1]] <- sprintf(
          "    {\n      x: [%s],\n      y: [%s],\n      z: [%s],\n      mode: 'lines',\n      type: 'scatter3d',\n      line: {\n        width: 3,\n        color: 'rgb(%d, %d, %d)'\n      },\n      name: 'Iteration %d',\n      showlegend: false\n    }",
          paste(time_vals, collapse = ","),
          paste(rep(iter, length(time_vals)), collapse = ","),
          paste(value_vals, collapse = ","),
          r, g, b,
          iter
        )
      }
      
      # 3. 添加颜色条轨迹（仅用于显示颜色条）
      colorbar_trace <- sprintf(
        "    {\n      x: [null],\n      y: [null],\n      z: [null],\n      mode: 'markers',\n      type: 'scatter3d',\n      marker: {\n        size: 0,\n        color: [%s],\n        colorscale: %s,\n        cmin: 1,\n        cmax: %d,\n        showscale: true,\n        colorbar: {\n          title: 'Iteration',\n          thickness: 15,\n          len: 0.8,\n          tickvals: [%s],\n          ticktext: [%s]\n        }\n      },\n      name: 'Color Scale',\n      showlegend: false\n    }",
        paste(1:n_iterations, collapse = ","),
        rainbow_colorscale,
        n_iterations,
        paste(seq(1, n_iterations, length.out = min(7, n_iterations)), collapse = ","),  # 7个主色，所以用7个刻度
        paste(round(seq(1, n_iterations, length.out = min(7, n_iterations))), collapse = ",")
      )
      
      all_traces[[length(all_traces) + 1]] <- colorbar_trace
      
      # 4. 计算平均值轨迹
      time_points <- new_solution_group[[1]]$time
      avg_values <- sapply(time_points, function(t) {
        values <- sapply(new_solution_group, function(sol) {
          idx <- which.min(abs(sol$time - t))
          sol[[var]][idx]
        })
        mean(values, na.rm = TRUE)
      })
      
      # 添加平均值轨迹（金色）
      all_traces[[length(all_traces) + 1]] <- sprintf(
        "    {\n      x: [%s],\n      y: [%s],\n      z: [%s],\n      mode: 'lines',\n      type: 'scatter3d',\n      line: {width: 5, color: 'gold'},\n      name: 'Mean Trajectory',\n      showlegend: true\n    }",
        paste(time_points, collapse = ","),
        paste(rep(mean_iteration_pos, length(time_points)), collapse = ","),
        paste(avg_values, collapse = ",")
      )
      
      # 5. 处理实验数据
      if (var == ExpColName2) {
        exp_data <- data.frame(
          time = Exp_DF[[ExpTimeCol]],
          value = Exp_DF[[ExpColName2]]
        )
        exp_data <- exp_data[complete.cases(exp_data), ]
        
        all_traces[[length(all_traces) + 1]] <- sprintf(
          "    {\n      x: [%s],\n      y: [%s],\n      z: [%s],\n      mode: 'lines+markers',\n      type: 'scatter3d',\n      line: {width: 0.5, color: 'black', dash: 'dash'},\n      marker: {size: 1, color: 'black'}, \n      name: 'Experimental Data',\n      showlegend: true\n    }",
          paste(exp_data$time, collapse = ","),
          paste(rep(exp_iteration_pos, nrow(exp_data)), collapse = ","),
          paste(exp_data$value, collapse = ",")
        )
      }
      
      # 6. 生成绘图代码
      html_content <- c(html_content,
                        sprintf("var data%d = [", i),
                        paste(all_traces, collapse = ",\n"),
                        "  ];",
                        "",
                        sprintf("var layout%d = {", i),
                        "    scene: {",
                        "      xaxis: {title: 'Time', gridcolor: '#eee'},",
                        sprintf("      yaxis: {title: 'Iteration', range: [1, %d], gridcolor: '#eee'},", max_y_position),
                        sprintf("      zaxis: {title: '%s', gridcolor: '#eee'},", var),
                        "      camera: {eye: {x: 1.8, y: 1.8, z: 1.2}}",
                        "    },",
                        "    margin: {l: 50, r: 50, b: 50, t: 50},",
                        "    legend: {orientation: 'h', y: -0.1}",
                        "  };",
                        "",
                        sprintf("Plotly.newPlot('plotly-div-%d', data%d, layout%d);", i, i, i),
                        "")
    }
    
    # 完成HTML内容
    html_content <- c(html_content, "</script>", "</body>", "</html>")
    
    # 写入HTML文件
    writeLines(html_content, html_file)
    
    message(sprintf("3D trajectory HTML file generated: %s", html_file))
    return(html_file)
  }
  #--------------------- 评估指标计算函数 ----------------------#
  calculate_metrics <- function(orig_sol, pred_sol, new_parameters, Next_Parameters = NULL,new_initial_state, Next_Initial_State = NULL) {
    # ------------ 1. 数据预处理：提取ODE求解结果中的变量数据 ------------
    # 将原始解和预测解（ODE solution结构）转换为数据框
    orig_solDFS <- as.data.frame(orig_sol)  # 原始解（真实值）
    pred_solDFS <- as.data.frame(pred_sol)  # 预测解（模型输出）
    
    # 提取变量列（排除第一列时间列）
    orig_varDF <- orig_solDFS[, -1, drop = FALSE]  # 原始变量数据（行：时间点，列：生物量名称）
    pred_varDF <- pred_solDFS[, -1, drop = FALSE]  # 预测变量数据
    
    
    # ------------ 2. 误差计算：均方误差（MSE）及标准化 ------------
    # 计算每个时间点的平方误差（变量维度对齐）
    sq_errorDF <- (orig_varDF - pred_varDF)^2
    
    # 计算各变量的均方误差（MSE）并标准化
    MSE_list <- list()
    for (var in colnames(sq_errorDF)) {
      # 计算MSE：平方误差对时间点取平均（核心：MSE = 平均平方误差）
      var_MSE <- mean(sq_errorDF[[var]], na.rm = TRUE)  # 用mean()更贴合MSE定义
      
      # 标准化MSE：除以原始变量最大值的平方（消除量级差异）
      orig_max <- max(orig_varDF[[var]], na.rm = TRUE)
      std_MSE <- ifelse(orig_max > 0, var_MSE / (orig_max^2), 0)  # 避免分母为0
      
      MSE_list[[var]] <- std_MSE
    }
    std_MSE_df <- as.data.frame(MSE_list)  # 标准化MSE数据框
    
    
    # ------------ 3. 优势得分计算：基于标准化MSE的综合评估 ------------
    # 提取标准化MSE值（转换为向量用于计算）
    std_MSE_values <- as.numeric(std_MSE_df[1, , drop = TRUE])
    
    # 定义微小常数，避免MSE接近0时的计算异常
    epsilon <- 1e-10  
    
    # 变量优势得分 = 标准化MSE的倒数（误差越小，得分越高）
    var_scores <- 1 / (std_MSE_values + epsilon)  
    
    # 整体优势得分：等权重平均（避免主观偏差）
    advantage <- mean(var_scores)  
    
    # 参数与最新参数的偏移程度（欧氏距离）
    if(!is.null(Next_Parameters)){
      param_shift <- sqrt(sum((unlist(Next_Parameters) - unlist(new_parameters))^2))
    } else {
      param_shift <- sqrt(sum((unlist(parameters) - unlist(new_parameters))^2))
    }
    # 初始状态与最新初始状态的偏移程度（欧氏距离）
    if(!is.null(Next_Initial_State)){
      initial_shift <- sqrt(sum((unlist(Next_Initial_State) - unlist(new_initial_state))^2))
    } else {
      initial_shift <- sqrt(sum((unlist(initial_state) - unlist(new_initial_state))^2))
    }
    list(
      advantage_score = round(advantage, 2),
      parameter_shift = round(param_shift, 2),
      initial_state_shift = round(initial_shift,2)
    )
  }
  
  #--------------------- 计算new_parameters与new_initial_state ---------------------#
  compute_new_PI <- function(predicted_solution_cut = NULL, TBPP_CUBE_model, parameters, initial_state, model_type, user_value = NULL, selected_var = NULL, user_time = NULL, times = NULL, tbpp_result = NULL, Auto = NULL, Type = NULL) {
    message("Starting optimization...")    
    #temp_env <- new.env()
    #load("ODE files/original parameters.Rdata", envir = temp_env)
    #original_parameters <- temp_env$parameters  # 直接通过已知名称提取
    if(!is.null(user_time)){
      #根据多组模拟数据的试运行，我们发现，该系统若仅仅对initial_state作迭代优化，而忽视parameters的话，会表现出“如果湿实验数据在此刻比模型数据高（低），那么我就把初始状态调高（低）以适应湿实验数据。”的现象。
      #这种行为，对于在同一时间轴上，数值不同，但数值变化趋势相同的数据可以有效拟合。例如CFU或OD600两种方法测得的细胞浓度数据，系统可根据它们分别拟合出符合检测方法的模型。
      #但是，如果时间轴表现出差异————例如，湿实验测定菌浓度指数增长期在第10个时间刻，但模型数据却在第2个时间刻就进入菌浓度指数增长期，这时系统会以为是“湿实验表现数据低，那我就应该调低初始状态。”。
      #显然，这解决的不是时间轴上趋势来临的早晚差异问题。
      #所以，在这里我们尝试以湿实验数据纠正趋势来临的时机问题，这里表现为对参数的某种修正。
      #注意，必须先调整趋势来临时机，再执行初始状态优化。
      #以当前选定的检测对象所在为标准。
      #那么，对于有n个元素的parameters,就有n个前继参数parameters_UP和n个后继参数parameters_DOWN，
      #于是，我们设计如下方法，通过探索波动后的parameters支撑的solution运算结果与湿实验测定值的差异度，我们选择更贴合湿实验的参数parameters,并尝试搜索多组参数，
      #再通过计算的parameters各自支持下的solution与原先solution的RMD，选取与原先组RMD的最低项目以保证各状态变量不会发生“即使满足靠近湿实验测定值但是曲线形状对不上”的情况，
      #并在保证趋势合法的条件下搜索高度贴合湿实验测定值的参数作为best_parameters,此处我们使用参数漂移偏好方法。
      format_list_II <- function(lst) {
        # 首先提取列表中所有的数值
        extract_values <- function(x) {
          if (is.list(x)) {
            unlist(lapply(x, extract_values))
          } else {
            x
          }
        }
        
        # 提取所有数值
        all_values <- extract_values(lst)
        
        # 计算平均值和标准差
        mean_val <- mean(all_values)
        sd_val <- sd(all_values)
        
        # 定义正常范围：平均值±1个标准差
        lower_bound <- mean_val - sd_val
        upper_bound <- mean_val + sd_val
        
        # 替换过大值和过小值为平均值
        replace_outliers <- function(element) {
          if (is.list(element)) {
            lapply(element, replace_outliers)
          } else {
            # 对于向量中的每个元素进行检查和替换
            if (length(element) > 1) {
              sapply(element, function(x) {
                if (x < lower_bound || x > upper_bound) {
                  mean_val
                } else {
                  x
                }
              })
            } else {
              if (element < lower_bound || element > upper_bound) {
                mean_val
              } else {
                element
              }
            }
          }
        }
        
        # 执行替换操作
        replace_outliers(lst)
      }
      adjusted_num_DF_FUN <- function(Para_UP_DF,Para_DOWN_DF,num_DF,sign,random_multipliers){
        params <- colnames(num_DF)
        Para_UP <- as.numeric(Para_UP_DF[1, ])
        Para_DOWN <- as.numeric(Para_DOWN_DF[1, ])
        num_vals <- as.numeric(num_DF[1, ])
        #先找扩大范围原先的中央值。
        Core_Value <- 0.5 * (Para_UP + Para_DOWN)
        #再将num_DF于sign规定的方向扩增或缩小.
        AL_VALUE <- as.data.frame(Core_Value + (0.5 * sign * (num_DF %% (Para_UP - Para_DOWN))))
        AL_VALUE[is.na(AL_VALUE)] <- 0
        if(all(AL_VALUE <= Para_UP_DF) && all(AL_VALUE >= Para_DOWN_DF)){
          adjusted_num_DF <- abs(AL_VALUE  * (1 - random_multipliers))
        } else {
          stop("Exploration parameters are outside the optimal range, optimization results are prohibited from use.")
          }
        return(adjusted_num_DF)
      }
      generate_uniform_around_anchor <- function(lower_df, upper_df, anchor_df, range_ratio = NULL) {
        # 检查所有数据框维度是否一致
        if (!identical(dim(lower_df), dim(upper_df)) || !identical(dim(lower_df), dim(anchor_df))) {
          stop("All input data frames must have the same dimensions")
          }
        
        # 获取维度信息
        rows <- nrow(lower_df)
        cols <- ncol(lower_df)
        
        # 初始化结果数据框
        result_df <- data.frame(matrix(nrow = rows, ncol = cols))
        colnames(result_df) <- colnames(lower_df)
        
        # 为每个位置生成符合条件的随机数
        for (i in 1:rows) {
          for (j in 1:cols) {
            # 基础上下限
            global_min <- min(lower_df[i, j], upper_df[i, j])
            global_max <- max(lower_df[i, j], upper_df[i, j])
            # 锚点值（确保在全局范围内）
            anchor_val <- ifelse(anchor_df[i, j] < global_min || anchor_df[i, j] > global_max,
                                 (global_min + global_max) / 2,  # 锚点越界时用中点替代
                                 anchor_df[i, j])
            
            # 计算以锚点为中心的子范围（受全局上下限约束）
            # range_ratio控制子范围占全局范围的比例（0~1）
            half_range <- (global_max - global_min) * range_ratio / 2
            local_min <- max(global_min, anchor_val - half_range)  # 不低于全局下限
            local_max <- min(global_max, anchor_val + half_range)  # 不高于全局上限
            
            # 在子范围内生成均匀分布的随机数（仅使用锚点和均匀分布）
            result_df[i, j] <- runif(1, min = local_min, max = local_max)
          }
        }
        
        return(result_df)
      }
      calculate_PI <- function(PI, original_PI_VEC, orientation_DF = NULL, orientation_index = NULL, Result_UD = NULL, UPDOWN = NULL, MULT, MULT_VEC, POWER, HH,RR_POWER,bestPL2_GAP_VALUE_IS,BestTRD,MM_T_PP_F_IS = NULL,orientation_DF_BACK,ORIG_UUDD,RR_Orien_IS) {
        
        #original_PI_VEC <- as.vector(unlist(PI))
        round_to_first_nonzero <- function(x) {
          # 处理0的情况
          if (x == 0) {
            return(0)
          }
          
          # 提取符号
          sign_x <- sign(x)
          x_abs <- abs(x)
          
          # 找到整数部分的位数
          int_digits <- floor(log10(x_abs)) + 1
          
          # 如果是小于1的数
          if (x_abs < 1) {
            # 找到小数点后第一个非零数字的位置
            pos <- 0
            temp <- x_abs
            while (floor(temp * 10) == 0) {
              temp <- temp * 10
              pos <- pos + 1
            }
            # 计算转换后的值
            result <- sign_x * (10^(-(pos + 1)))
          } else {
            # 对于大于等于1的数，找到第一个非零数字的位置
            # 实际上整数部分的第一个数字必然是非零的
            result <- sign_x * (10^(int_digits - 1))
          }
          
          return(result)
        }
        #MULT <- 1
        #stop()
        #这里我们根据每一次搜索后的需求水平定义漂移尺度，实现与数据搜索深度同步的漂移尺度微调。（注意到在这一点更新后，随着搜索不断加深导致后期出现奇异参数的问题得到了解决。现在参数会随着搜索不断加深围绕某个值震荡至平稳。若逐步调小BestTRD，可观察到此现象。而且搜索越深导致的耗时越长和收效越低的问题也得到了解决。然而，随着BestTRD的降低，搜索耗时越长。效率较好的方法是观察BestTRD设0.06,0.05,0.04的变化，设0.03的话，耗时会成倍增加，当然，如果时间充裕可以如此做。相对而言，不妨试试0.04 至0.039的变化探索。）
        #我们设计动态漂移机制。
        MAX_MIN_GET <- function(value,round_to_first_nonzero){
          x <- sapply(value, round_to_first_nonzero)
          max <- value / (100 * x)
          min <- value / (1000 * x)
          MAX_MIN <- list(
            max = max,
            min = min
          )
          return(MAX_MIN)
        }
        if(MM_T_PP_F_IS){
          MAX_MIN <- MAX_MIN_GET(bestPL2_GAP_VALUE,round_to_first_nonzero)
          AVNA <- bestPL2_GAP_VALUE
        } else {
          AVNA <- bestPL2_GAP_VALUE_IS
          MAX_MIN <- MAX_MIN_GET(bestPL2_GAP_VALUE_IS,round_to_first_nonzero)
        }
        max_multiplier <- MAX_MIN$max
        min_multiplier <- MAX_MIN$min  
        
        PI_VEC <- unlist(PI)
        n <- as.numeric(length(PI_VEC))
        #然后，我们设置一个膨胀抑制系数。
        
        AVNAR <- (abs(1 - AVNA) * AVNA) + AVNA #AVNAR会随着探索的不断加深而逐步趋近于AVNA,因AVNA恒大于0而使得AVNAR恒大于AVNA。
        
        # 生成两次随机波动（每次波动系数在min_multiplier和max_multiplier之间）
        generate_fluctuation <- function(n, min_multiplier, max_multiplier, PI_VEC, original_PI_VEC, Result_UD, UPDOWN, orientation_DF, orientation_index, POWER, HH,RR_POWER,orientation_DF_BACK,ORIG_UUDD,AVNAR,AVNA,RR_Orien_IS) {
          
          # 同时设置上下限，确保波动不会过小
          random_multipliers <- runif(n, min = min_multiplier, max = max_multiplier)
          names(random_multipliers) <- names(PI_VEC)
          #记忆湿实验数据偏好
          if(!is.null(orientation_DF)){
            
            sign <- unlist(as.vector(orientation_DF))  
            
            if(all(is.na(sign))){
              sign <- sample(c(1, -1), n, replace = TRUE)
            }               
          } else {
            # 初始运行时随机决定增减方向
            sign <- sample(c(1, -1), n, replace = TRUE)
          }
          # 计算波动后的值
          if(!is.null(Result_UD)){
            Para_UP_DF <-  Result_UD$Para_UP_DF
            Para_DOWN_DF <- Result_UD$Para_DOWN_DF
            Para_Middle_DF <- Result_UD$Para_Middle_DF
            
            Para_UP_DF <- Para_Middle_DF / ((1 - abs(Para_Middle_DF - Para_UP_DF) / Para_Middle_DF ))  #以当前最优解为锚点放缩Para_UP_DF
            Para_DOWN_DF <- Para_DOWN_DF / ((1 - abs(Para_Middle_DF - Para_DOWN_DF) / Para_DOWN_DF ))  #以当前最优解为锚点放缩Para_DOWN_DF
            
            #此处，我们调用orientation_index。
            #注意，当orientation_index均为FALSE时，意味着所有参数都在像同一方向漂移。这意味着统一调整参数的区间是有效的。
            #所以，当orientation_index有一个为TRUE时，意味着我们对除此之外的参数不进行优势区段探索，即“豁免”。因为漂移方向改变即意味着来到优势区段，方向未变则继续探索。
            if(any(1 == unlist(orientation_index))){
              #首先，假设每一个参数都被框定了优势区段，这里的generate_uniform_around_anchor采用折叠算法。
              num <- generate_uniform_around_anchor(Para_DOWN_DF, Para_UP_DF, Para_Middle_DF, range_ratio = 1)#注意，range_ratio越低，对参数的探索性越浅。若range_ratio小于1，参数优化会围绕某一个值漂移，会阻碍探索行为。
              # 将1转换为TRUE，-1转换为FALSE
              logical_orientation <- orientation_index == 1
              #对logical_orientation取反，此时TRUE为需覆盖（漂移方向未改变），FALSE为无需覆盖（漂移方向已改变，执行优势区间划分）
              LogicOrienIndex <- !logical_orientation
              #然后，我们取未折叠的上一步参数上下限的平均值，即Para_Mean_DF。我们使用orientation_index的反向值作为索引(以TRUE标识无需进行折叠的参数)，将最优解参数对应元素覆盖在num上。
              Para_Mean_DF <- (Para_UP_DF + Para_DOWN_DF) / 2
              num[1,LogicOrienIndex] <- Para_Mean_DF[1,LogicOrienIndex] 
              
            } else {
              num <- generate_uniform_around_anchor(Para_DOWN_DF, Para_UP_DF, Para_Middle_DF, range_ratio = 1)#注意，range_ratio越低，对参数的探索性越浅。若range_ratio小于1，参数优化会围绕某一个值漂移，会阻碍探索行为。
            }
            num <- abs(unlist(num))
            # print("优势区段探索触发")
          } else {
            if(!is.null(UPDOWN)){
              #print("方向正确，继续探索")
              if(any(1 != RR_Orien_IS[1,])){
                #orientation_DF_START <- HH * RR_Orien_IS[2,] * sign
                orientation_DF_START <- HH * sign
                print("RR_Orien")
              } else {
                orientation_DF_START <- HH * sign
              }
              orientation_DF_START <- unlist(as.data.frame(orientation_DF_START))
              if(AVNA < 0.1){
                num <- (PI_VEC + (orientation_DF_START * abs((original_PI_VEC * random_multipliers))) * (AVNAR / AVNA))#当重复呈3，4，3，4之类的重复过渡时，为了跳出局部最优，我们尝试转换探索方向。HH默认为1，即当前方向的正方向。
              } else {
                num <- (PI_VEC + (orientation_DF_START * abs((original_PI_VEC * random_multipliers))) * (AVNAR / AVNA))#当重复呈3，4，3，4之类的重复过渡时，为了跳出局部最优，我们尝试转换探索方向。HH默认为1，即当前方向的正方向。
              }
              cat("\rℹ️🔛⏭️✅。")
              MULT_VEC <- vector() #重置探索加速速度
            } else {
              if(any(1 != RR_Orien_IS[1,])){
                #orientation_DF_START <- HH * RR_Orien_IS[2,] * sign
                orientation_DF_START <- HH * sign
                print("RR_Orien")
              } else {
                orientation_DF_START <- HH * sign
              }
              orientation_DF_START[ORIG_UUDD] <- orientation_DF_BACK[,ORIG_UUDD]
              orientation_DF_START <- unlist(as.data.frame(orientation_DF_START))
              if(AVNA < 0.1){
                num <-   (PI_VEC + (orientation_DF_START * abs(((original_PI_VEC) * random_multipliers))) * (AVNAR / AVNA) ) 
              } else {
                # num <- abs(PI_VEC + (orientation_DF_START * abs(((original_PI_VEC) * random_multipliers))) * (AVNAR / AVNA)) 
                num <- (PI_VEC + (orientation_DF_START * (((original_PI_VEC) * random_multipliers))) * (1)) 
              }
              #print(num)
              #print("当前方向选择：")
              #print(unlist(orientation_DF_START))
              #print(num - num)
              cat("\rℹ️🔛↩️✅。") 
            }
          }
          #print(num)
          aca <- AVNAR / AVNA
          return(abs(ifelse(is.na(num), 0, num)))
        }          
        # 第一次随机波动
        PI_RAND_VEC1 <- generate_fluctuation(n, min_multiplier, max_multiplier, PI_VEC, original_PI_VEC, Result_UD, UPDOWN, orientation_DF, orientation_index, POWER = POWER, HH,RR_POWER,orientation_DF_BACK,ORIG_UUDD,AVNAR,AVNA,RR_Orien_IS)
        PI_RAND_VEC2 <- generate_fluctuation(n, min_multiplier, max_multiplier, PI_VEC, original_PI_VEC, Result_UD, UPDOWN, orientation_DF, orientation_index, POWER = POWER, HH,RR_POWER,orientation_DF_BACK,ORIG_UUDD,AVNAR,AVNA,RR_Orien_IS)
        #PI_RAND_VEC11 <- generate_fluctuation(n, min_multiplier, max_multiplier, PI_VEC, original_PI_VEC, Result_UD, UPDOWN, orientation_DF, orientation_index, POWER = POWER, HH,RR_POWER,orientation_DF_BACK,ORIG_UUDD,AVNAR,AVNA,RR_Orien_IS)
        #PI_RAND_VEC22 <- generate_fluctuation(n, min_multiplier, max_multiplier, PI_VEC, original_PI_VEC, Result_UD, UPDOWN, orientation_DF, orientation_index, POWER = POWER, HH,RR_POWER,orientation_DF_BACK,ORIG_UUDD,AVNAR,AVNA,RR_Orien_IS)
        # 第二次随机波动
        # 比较两次结果，确定UP和DOWN
        PI_UP_VEC <- PI_RAND_VEC1
        PI_DOWN_VEC <- PI_RAND_VEC2
        #PI_UP_VEC1 <- PI_RAND_VEC11
        #PI_DOWN_VEC2 <- PI_RAND_VEC22
        #检查数值应当为0的参数
        zero_names <- names(original_PI_VEC)[original_PI_VEC == 0]
        
        # 将对应名称的元素设为0
        PI_UP_VEC[zero_names] <- 0
        PI_DOWN_VEC[zero_names] <- 0
        #PI_UP_VEC1[zero_names] <- 0
        #PI_DOWN_VEC2[zero_names] <- 0
        
        list(
          original = PI,
          PI_UP = as.list(PI_UP_VEC),
          PI_DOWN = as.list(PI_DOWN_VEC)#,
          #PI_UP1 = as.list(PI_UP_VEC1),
          #PI_DOWN2 = as.list(PI_DOWN_VEC2)
        )
      }
      COD_SWCD <- function(x1, x2, x3) {
        align_first_point <- function(value, baseline) {
          # 处理输入格式
          if (is.data.frame(value)) value <- unlist(value)
          if (is.data.frame(baseline)) baseline <- unlist(baseline)
          
          # 检查输入有效性
          if (length(value) == 0 || length(baseline) == 0) {
            stop("The input value and baseline cannot be empty")
          }
          
          # 生成原始x坐标
          x_value_original <- seq_along(value)
          x_baseline_original <- seq_along(baseline)
          
          # 确定统一的x坐标范围和点数
          min_x <- min(min(x_value_original), min(x_baseline_original))
          max_x <- max(max(x_value_original), max(x_baseline_original))
          num_points <- max(length(value), length(baseline))
          aligned_x <- seq(from = min_x, to = max_x, length.out = num_points)
          
          # 插值得到x对齐后的y值（保持原始形状）
          value_interpolated <- approx(
            x = x_value_original, 
            y = value, 
            xout = aligned_x, 
            method = "linear", 
            rule = 2
          )$y
          
          baseline_interpolated <- approx(
            x = x_baseline_original, 
            y = baseline, 
            xout = aligned_x, 
            method = "linear", 
            rule = 2
          )$y
          
          # 计算平移量：使baseline的第一个点与value的第一个点y值相同
          translation <- value_interpolated[1] - baseline_interpolated[1]
          baseline_translated <- baseline_interpolated + translation
          
          # 仅返回对齐后的两种曲线
          list(
            value = data.frame(x = aligned_x, y = value_interpolated),
            baseline = data.frame(x = aligned_x, y = baseline_translated)
          )
        }
        NuToAc <- function(x){
          if(any(x<=0)){
            M <- abs(min(x)) + 1
            x <- M + x
          } else {
            x <- x
          }
        }
        MaxMseGet <- function(v1, v2){
          v1 <- NuToAc((v1))
          v2 <- NuToAc((v2))
          wv <- 1:length(v1)
          vw1 <- v1 * wv
          vw2 <- v2 * wv
          D1 <- outer(vw1, vw1, "-")
          D2 <- outer(vw2, vw2, "-")
          MSE <- mean((D1 - D2) ^ 2)
          return(MSE)
        }
        HA_MSE <- function(x1,x2){
          #数据框转向量
          v1 <- unlist(x1)
          v2 <- unlist(x2)
          vec1 <- c(v1[1],v1)
          vec2 <- c(v2[1],v2)
          vec3 <- c(0,v2)
          vec4 <- c(0,v1)
          
          MseO <- MaxMseGet(vec1, vec2) #无视高度的mse
          MseH <- MaxMseGet(vec3, vec4) #考虑高度的mse
          return(max(MseO,MseH))
        }
        return(HA_MSE(x1,x2))
      }
      gap_at <- function(sol1, sol2, sol0, p1, p2, var, value) {
        
        x1 <- as.data.frame(sol1[sol1$time %in% rownames(value), var])
        x2 <- as.data.frame(sol2[sol1$time %in% rownames(value), var])
        x3 <- as.data.frame(sol0[sol1$time %in% rownames(value), var])
        
        value_X0 <- as.data.frame(value[rownames(value) %in% sol1$time, var])
        
        colnames(x1) <- var 
        colnames(x2) <- var
        colnames(x3) <- var
        colnames(value_X0) <- var
        
        SU1 <- sum(abs(x1[,1] - value_X0))
        SU2 <- sum(abs(x2[,1] - value_X0))
        
        V1 <- COD_SWCD(x1 = x1, x2 = value_X0, x3 = x3)
        V2 <- COD_SWCD(x1 = x2, x2 = value_X0, x3 = x3)
        return(list(
          sol1 = SU1,
          sol2 = SU2,
          b1 = V1,
          b2 = V2
        ))
      }
      calc_RMD <- function(sol1, sol2, sol0, var) {
        s1 <- as.data.frame(sol1[sol1$time %in% rownames(sol2), var])
        s2 <- as.data.frame(sol2[rownames(sol2) %in% sol1$time, var])
        s0 <- as.data.frame(sol0[rownames(sol0) %in% sol1$time, var])
        colnames(s1) <- var#现在选择的参数制作的数据
        colnames(s2) <- var#测定值数据
        colnames(s0) <- var
        RMD <- COD_SWCD(x1 = s1, x2 = s2, x3 = s0)
        list(
          RMD = RMD  
        )
      }
      check_sequence <- function(vec) {
        # 确保向量长度至少为2才能进行检查
        if (length(vec) >= 2) {
          # 提取最后2个元素
          tail_elements <- tail(vec, 2)
          # 检查是否匹配目标序列
          return(all(tail_elements == c("3", "4")) || all(tail_elements == c("4", "3")))
        }
        # 向量长度不足2时返回FALSE
        return(FALSE)
      }
      check_sequence_HH <- function(vec) {
        # 确保向量长度至少为2才能可能有一组
        if (length(vec) < 2) {
          return(FALSE)
        }
        
        # 计数器，记录找到的"3","4"或"4","3"组数
        count <- 0
        # 从第一个元素开始检查每一对相邻元素
        i <- 1
        
        while (i < length(vec)) {
          # 检查当前和下一个元素是否构成目标对
          if ((vec[i] == "3" && vec[i+1] == "4") || 
              (vec[i] == "4" && vec[i+1] == "3")) {
            # 找到一组，计数器加1
            count <- count + 1
            # 跳过下一个元素，避免重复计数
            i <- i + 2
          } else {
            # 不构成目标对，检查下一个元素
            i <- i + 1
          }
          
          # 一旦找到三组，立即返回TRUE
          if (count >= 3) {
            return(TRUE)
          }
        }
        
        # 如果循环结束仍未找到三组，返回FALSE
        return(FALSE)
      }
      check_last_TWO_equal <- function(df) {
        # 检查输入是否为数据框
        if (!is.data.frame(df)) {
          stop("The input must be a data frame")
          }
        
        # 检查数据框行数是否至少为2
        if (nrow(df) < 2) {
          return(FALSE)
        }
        
        # 提取后2行
        last_three <- tail(df, 2)
        
        # 将数据框转换为矩阵（方便元素级比较）
        mat <- as.matrix(last_three)
        
        # 要求所有对应元素的绝对差均≤1e-14
        all(abs(mat[1, ] - mat[2, ]) <= 1e-14)
      }
      check_last_decimal <- function(x,BestTRD) {
        effective_decimal_places <- function(x) {
          # 将数值转换为字符串并分割
          parts <- strsplit(as.character(x), "\\.")[[1]]
          # 没有小数部分则返回0
          if (length(parts) < 2) return(0)
          # 去除小数部分末尾的0后计算长度
          nchar(sub("0+$", "", parts[2]))
        }
        NUM_2 <- effective_decimal_places(BestTRD)
        NUM_3 <- NUM_2 + 3
        # 检查输入修正为数值向量
        NUM_NUM <- 5
        
        x <- as.numeric(x)
        if (length(x) < NUM_NUM) {
          return(FALSE)
        }
        
        last <- tail(x, NUM_NUM)
        
        if (any(is.na(last))) {
          return(FALSE)
        }
        # 处理：取绝对值（忽略符号）→ 四舍五入到小数点后NUM_3位 → 转换为小数点后NUM_3位的整数表示，此处检查的小数点精度根据设定的相对误差精度而调整。
        digits <- as.integer(round(abs(last), NUM_3) * (10 ^ NUM_3))      
        # 检查5个数值的小数点后NUM_3位是否完全相同
        all(digits == digits[1])
      }
      # 整理列表的函数
      clean_char_list <- function(lst) {
        lapply(lst, function(element) {
          # 如果元素是向量，先递归处理每个元素
          if (length(element) > 1) {
            return(sapply(element, clean_char_list_helper))
          } else {
            return(clean_char_list_helper(element))
          }
        })
      }
      handle_precise_numbers <- function(lst) {
        # 辅助函数：安全地将元素转换为数值
        safe_as_numeric <- function(x) {
          # 使用as.numeric时保留高精度
          num <- suppressWarnings(as.numeric(x))
          if (is.na(num)) x else num  # 非数值保持原样
        }
        
        # 辅助函数：处理字符清洗
        clean_char_helper <- function(element) {
          if (is.numeric(element)) {
            return(element)
          }
          
          element <- as.character(element)
          # 更精确的清理模式，保留数字、字母、小数点、正负号和科学计数法符号
          cleaned <- gsub("[^a-zA-Z0-9.+-eE]", "", element)
          
          # 检查是否为科学计数法格式
          if (grepl("^[+-]?[0-9]+\\.?[0-9]*[eE][+-]?[0-9]+$", cleaned)) {
            num <- as.numeric(cleaned)
            if (!is.na(num)) {
              return(num)
            }
          } 
          # 检查是否为普通数字格式
          else if (grepl("^[+-]?[0-9]+\\.?[0-9]*$", cleaned)) {
            num <- as.numeric(cleaned)
            if (!is.na(num)) {
              return(num)
            }
          }
          
          if (nchar(cleaned) == 0) {
            return("")
          }
          
          # 只对非数字字符串应用"所有字符都相同"的检查
          # 新增：检查是否为纯数字字符串
          if (!grepl("^[0-9]+$", cleaned)) {
            chars <- strsplit(cleaned, "")[[1]]
            if (length(unique(chars)) == 1) {
              return(chars[1])
            }
          }
          
          return(cleaned)  # 返回清理后的字符
        }
        
        # 处理列表元素
        lapply(lst, function(element) {
          # 处理向量元素
          if (length(element) > 1) {
            # 尝试将所有元素转换为数值
            num_elements <- sapply(element, safe_as_numeric)
            
            # 检查是否全部转换为数值成功
            if (all(sapply(num_elements, is.numeric))) {
              # 全部是数值：返回最小值
              min_val <- min(num_elements)
              # 找到最小值在原始元素中的位置
              min_index <- which(num_elements == min_val)[1]
              return(element[min_index])  # 返回原始格式的最小值
            } else {
              # 混合类型或非数值：按字符逻辑处理
              return(sapply(element, clean_char_helper))
            }
          } else {
            # 单个元素：直接处理
            return(clean_char_helper(element))
          }
        })
      }
      # 辅助函数：处理单个元素
      clean_char_list_helper <- function(element) {
        # 确保元素是字符型
        element <- as.character(element)
        
        # 检查是否符合科学计数法和基本数字的格式
        if (grepl("^[a-zA-Z0-9.eE]+([eE][+-]?[0-9]+)?$", element)) {
          return(element)
        }
        
        # 如果不符合，则返回空字符串（可以根据需求调整为其他操作）
        return("")
      }      # 改进的清理函数：处理字符型并对数值型选择最小值
      clean_mixed_list <- function(lst) {
        lapply(lst, function(element) {
          # 如果元素是向量，先递归处理每个元素
          if (length(element) > 1) {
            # 检查是否为数值型向量
            if (is.numeric(element)) {
              # 数值型：返回最小值
              return(min(element, na.rm = TRUE))
            } else {
              # 字符型向量：逐个处理
              return(sapply(element, clean_element_helper))
            }
          } else {
            # 单个元素：调用辅助函数处理
            return(clean_element_helper(element))
          }
        })
      }
      # 定义函数：将列表中字符型数值转换为数值型
      convert_char_to_numeric <- function(input_list) {
        # 检查输入是否为列表
        if (!is.list(input_list)) {
          stop("The input must be a list")
          }
        
        # 遍历列表中的每个元素
        result_list <- lapply(input_list, function(element) {
          # 检查元素是否为字符型向量
          if (is.character(element)) {
            # 尝试转换为数值型
            converted <- as.numeric(element)
            
            # 检查转换是否有问题（是否产生了NA）
            if (any(is.na(converted)) && !any(is.na(element))) {
              warning("Some elements cannot be converted to numeric type and will remain as character type")
              return(element)  # 转换失败则保持原字符型
            } else {
              return(converted)  # 转换成功则返回数值型
            }
          } else {
            # 非字符型元素保持不变
            return(element)
          }
        })
        
        return(result_list)
      }
      RR_OrienChange <- function(RR_Orien,RR_Ori_STA,last_RMD,bestPL2_RMD,RRTFO,TRUE_TO_FALSE,RESET_RRO){
        
        if(RR_Ori_STA == ncol(RR_Orien)){
          if(last_RMD >= bestPL2_RMD){#如果最近一次参数得到的RMD值大于当前最优RMD，那么我们认为上一步的RR_Orien的参数调控方向无效，进行下一个参数方向调整。
            
            RR_Orien[,RR_Ori_STA-1] <- (10/10) * RR_Orien[,RR_Ori_STA-1]#对上一次落选漂移策略项目趋势弱化（更适合正方向）
            RR_Orien[,RR_Ori_STA-1] <- -1 * RR_Orien[,RR_Ori_STA-1]#此时RR_Ori_STA不改变，再次对同位置赋予1将方向调回
            
            RR_Orien[,RR_Ori_STA] <- -1 * RR_Orien[,RR_Ori_STA]#此时RR_Ori_STA不改变，再次对同位置赋予1将方向调回
            RR_Ori_STA <- 1#换到初始参数位置
            RRTFO <- TRUE
            # message(">=")
            RESET_RRO <- FALSE#矫正过头时弥补缺陷
            #if(TRUE_TO_FALSE){
            #RESET_RRO <- TRUE
            #RR_Ori_STA <- ncol(RR_Orien)-1#回退一次
            #}
            TRUE_TO_FALSE <- FALSE
          } else {#如果如果最近一次参数得到的RMD值小于于当前最优RMD，那么保持当前方向。对下一个参数漂移方向取反。
            RR_Orien[,RR_Ori_STA-1] <- (10/10) * RR_Orien[,RR_Ori_STA-1]#对上一次成功漂移策略项目趋势增幅（更适合反方向）
            
            RR_Orien[,RR_Ori_STA] <- -1 * RR_Orien[,RR_Ori_STA]#此时RR_Ori_STA不改变，再次对同位置赋予1将方向调回
            RR_Ori_STA <- 1#初始再尝试
            RRTFO <- TRUE
            #message("<下一次把倒数第一个方向改回来")
            #print(RRTFO)
            RESET_RRO <- FALSE#矫正过头时弥补缺陷
            TRUE_TO_FALSE <- TRUE
            
          }
        } else {
          if(last_RMD >= bestPL2_RMD){#如果最近一次参数得到的RMD值大于当前最优RMD，那么我们认为上一步的RR_Orien的参数调控方向无效，进行下一个参数方向调整。
            if(RR_Ori_STA == 1){
              ##message("<RRTFO允许改了")
              #print(RRTFO)
              if(RRTFO){
                RR_Orien[1,ncol(RR_Orien)] <- -1 * RR_Orien[1,ncol(RR_Orien)]
                RRTFO <- FALSE
              }
              RR_Orien[1,RR_Ori_STA] <- -1 * RR_Orien[1,RR_Ori_STA]
              RR_Orien[1,ncol(RR_Orien)] <- (10/10) * RR_Orien[1,ncol(RR_Orien)]#对上一次落选漂移策略项目弱化
            } else {
              RR_Orien[1,RR_Ori_STA-1] <- (10/10) * RR_Orien[1,RR_Ori_STA-1]#对上一次落选漂移策略项目弱化
              RR_Orien[1,RR_Ori_STA-1] <- -1 * RR_Orien[1,RR_Ori_STA-1]#此时RR_Ori_STA不改变，再次对同位置赋予1将方向调回
              RR_Orien[1,RR_Ori_STA] <- -1 * RR_Orien[1,RR_Ori_STA]#调整方向
            }
            RR_Ori_STA <- RR_Ori_STA + 1#换到下一个参数位置
            #message(">=")
            RESET_RRO <- FALSE#矫正过头时弥补缺陷
            #  if(TRUE_TO_FALSE){
            #    RESET_RRO <- TRUE
            #    if(RR_Ori_STA == 1){
            #      RR_Ori_STA <- ncol(RR_Orien)#回退一次
            #    } else {
            #      RR_Ori_STA <- RR_Ori_STA - 1
            #    }
            #  }
            TRUE_TO_FALSE <- FALSE
          } else {#如果如果最近一次参数得到的RMD值小于于当前最优RMD，那么保持当前方向。对下一个参数漂移方向取反。
            if(RR_Ori_STA == 1){
              RR_Orien[1,ncol(RR_Orien)] <- (10/10) * RR_Orien[1,ncol(RR_Orien)]#对上一次成功漂移策略项目增幅
            } else {
              RR_Orien[1,RR_Ori_STA-1] <- (10/10) * RR_Orien[1,RR_Ori_STA-1]#对上一次成功漂移策略项目增幅
            }
            RR_Orien[1,RR_Ori_STA] <- -1 * RR_Orien[1,RR_Ori_STA]
            RR_Ori_STA <- RR_Ori_STA + 1
            RESET_RRO <- FALSE#矫正过头时弥补缺陷
            TRUE_TO_FALSE <- TRUE
            #message("<")
          }
        }
        #print(RRTFO)
        
        return(list(RR_Orien = RR_Orien,RR_Ori_STA = RR_Ori_STA,RRTFO = RRTFO,TRUE_TO_FALSE = TRUE_TO_FALSE,RESET_RRO = RESET_RRO))
      }
      # Load dependent packages
      if (!requireNamespace("deSolve", quietly = TRUE)) {
        stop("Please install the deSolve package: install.packages('deSolve')")
      }
      if (!requireNamespace("jsonlite", quietly = TRUE)) {
        stop("Please install the jsonlite package: install.packages('jsonlite')")
      }
      if (!requireNamespace("lubridate", quietly = TRUE)) {
        stop("Please install the lubridate package: install.packages('lubridate')")
      }
      
      
      ###########################################################################
      # 1. 主函数：支持单元/组合权重范围+优选记录+新黑名单机制
      ###########################################################################
      weighted_random_orientation_PI <- function(
    orientation_DF,          # Orientation configuration blueprint (1 row × n columns, values: -1/1)
    user_value,              # User target value (RMD calculation baseline)
    last_PI,                 # Optimal PI from previous iteration
    calculate_PI_Input,      # Parameter list for PI calculation
    parameters,              # Model parameter list
    initial_state,           # Model initial state
    times,                   # Time points for ODE solving
    model_type,              # Model type (e.g., TBPP_CUBE_model)
    selected_var,            # Target variable for RMD calculation
    OriSol,                  # Initial prediction results
    # Weight range parameters (unified for single units and combinations by default)
    unit_weight_min = 0.01,  # Lower bound of unit weight (for each dimension: 1/-1)
    unit_weight_max = 10,    # Upper bound of unit weight
    combo_weight_min = 0.01, # Lower bound of combination weight (sampling weight for entire combinations)
    combo_weight_max = 10,   # Upper bound of combination weight
    # Other basic parameters
    sample_size = 2,         # Number of combinations generated per iteration
    initial_unit_weight = 1.0,  # Initial weight for single units
    initial_combo_weight = 1.0, # Initial weight for combinations
    reward_factor = 1.2,     # Weight reward multiplier (shared by units and combinations)
    penalty_factor = 0.8,    # Weight penalty multiplier (shared by units and combinations)
    perturbation_freq = 2,   # Forced perturbation interval
    bad_rmd_ratio = 1.0,     # RMD threshold for "bad" combinations
    bad_count_threshold = 1, # Minimum calculation count for "bad" combinations
    blacklist_clean_iter = 100, # Blacklist cleaning interval
    blacklist_expire_iter = 100, # Blacklist expiration iterations
    doubt_factor = 0.95,     # Doubt factor decay rate
    doubt_noise = 0.05,      # Doubt factor perturbation amplitude
    # New parameters: Threshold for consecutive non-improvement iterations and similarity threshold
    max_no_progress_iter = 1, # Threshold for consecutive non-improvement iterations (triggers blacklist update)
    similarity_threshold = 0.75, # Similarity threshold (0-1; combinations above this are considered similar)
    DeBugMode = FALSE        # Debug mode switch
      ) {
        # Internal helper function: Check validity of ODE results
        ode_is_invalid <- function(sol, target_len = nrow(user_value)) {
          # Convert to matrix uniformly to avoid data.frame/list method issues
          mat <- as.matrix(sol)
          nrow(mat) != target_len ||
            any(is.na(mat)) ||
            any(is.nan(mat)) ||
            any(apply(mat, 2, function(x) max(x) == min(x)))
        }
        
        
        ###########################################################################
        # Internal Helper Function 1: Print debug information
        ###########################################################################
        print_debug <- function(msg) {
          if (DeBugMode) {
            message(paste0("[Debug Mode] ", msg))
          }
        }
        
        
        ###########################################################################
        # Internal Helper Function 2: Validate combination values (-1/1)
        ###########################################################################
        validate_ori_values <- function(ori_df) {
          print_debug(paste0("Validate combination values: Input = ", paste(as.numeric(ori_df), collapse = ",")))
          ori_df[] <- lapply(ori_df, function(col) ifelse(col > 0, 1, -1))
          if (any(!(as.numeric(ori_df) %in% c(-1, 1)))) {
            stop(paste0("Invalid values in orientation_DF: ", paste(as.numeric(ori_df), collapse = ",")))
          }
          print_debug(paste0("Validation completed: Output = ", paste(as.numeric(ori_df), collapse = ",")))
          return(ori_df)
        }
        
        
        ###########################################################################
        # Internal Helper Function 3: Serialize combinations (generate unique ID)
        ###########################################################################
        serialize_orientation <- function(ori_df) {
          ori_df_sorted <- ori_df[, sort(colnames(ori_df))]
          json_str <- as.character(jsonlite::toJSON(ori_df_sorted, digits = 0, auto_unbox = TRUE))
          print_debug(paste0("Combination serialized ID: ", substr(json_str, 1, 50), "..."))
          return(json_str)
        }
        
        
        ###########################################################################
        # Internal Helper Function 4: Calculate similarity between two combinations (ratio of identical dimensions)
        ###########################################################################
        calc_similarity <- function(ori1, ori2) {
          # Ensure consistent column names and order for both combinations
          common_cols <- intersect(colnames(ori1), colnames(ori2))
          ori1 <- ori1[, common_cols, drop = FALSE]
          ori2 <- ori2[, common_cols, drop = FALSE]
          
          # Count dimensions with identical values
          same_count <- sum(ori1 == ori2)
          total_count <- length(common_cols)
          
          similarity <- same_count / total_count
          print_debug(paste0("Similarity calculation: ", same_count, "/", total_count, " = ", round(similarity, 3)))
          return(similarity)
        }
        
        
        ###########################################################################
        # Internal Helper Function 5: Generate pure random combinations (for perturbation) and filter against blacklist
        ###########################################################################
        generate_orientation_adjusted <- function(
    blueprint_df,
    NumOR,
    blacklist_df,
    input_vector = unlist(blueprint_df))   # ← Correct passing method          # << New orthogonal constraint vector
        {
          
          print_debug(paste0("Generate perturbed combinations: Count = ", NumOR, ", Dimension count = ", ncol(blueprint_df)))
          n_cols  <- ncol(blueprint_df)
          col_names <- colnames(blueprint_df)
          new_combinations <- list()
          
          ## ---------- 1. Orthogonal preprocessing ----------
          if (!is.null(input_vector)) {
            v0 <- as.integer(sign(input_vector))   # Only care about direction
            if (length(v0) != n_cols)
              stop("Length of input_vector does not match number of columns in blueprint")
          }
          
          ## ---------- 2. Internal: Random ±1 ----------
          rand_pm1  <- function() ifelse(rbinom(n_cols, 1, 0.5) == 1, 1L, -1L)
          
          ## ---------- 3. Internal: Orthogonal sampling (compatible with even/odd dimensions) ----------
          rand_ortho <- function() {
            if (n_cols %% 2 == 0) {
              ## Even dimensions: Strict orthogonality
              repeat {
                x <- rand_pm1()
                if (sum(v0 * x) == 0L) return(x)
              }
            } else {
              ## Odd dimensions: Leave 1 dimension free, others orthogonal in even subspace
              free_idx   <- sample(n_cols, 1)          # Randomly exclude one dimension
              work_idx   <- setdiff(seq_len(n_cols), free_idx)
              v0_work    <- v0[work_idx]
              repeat {
                x_work <- rand_pm1()[work_idx]         # Generate length n-1 only
                if (sum(v0_work * x_work) == 0L) {
                  x <- numeric(n_cols)
                  x[work_idx] <- x_work
                  x[free_idx] <- sample(c(1L, -1L), 1) # Free dimension
                  return(x)
                }
              }
            }
          }
          
          ## ---------- 4. Batch generation ----------
          for (i in 1:NumOR) {
            repeat {
              ## 4-a Select generation strategy based on orthogonality requirement
              pure_values <- if (is.null(input_vector)) rand_pm1() else rand_ortho()
              
              new_ori <- as.data.frame(
                matrix(pure_values, nrow = 1, dimnames = list(NULL, col_names))
              )
              new_ori <- validate_ori_values(new_ori)
              
              ## 4-b Blacklist similarity filtering (keep original logic)
              is_similar <- FALSE
              if (nrow(blacklist_df) > 0) {
                for (j in 1:nrow(blacklist_df)) {
                  black_ori <- blacklist_df[j, col_names, drop = FALSE]
                  similarity <- calc_similarity(new_ori, black_ori)
                  if (similarity >= similarity_threshold) {
                    is_similar <- TRUE
                    print_debug(paste0(
                      "Generated combination has similarity = ", round(similarity, 3), 
                      " with blacklist combination ", j, ", regenerating"
                    ))
                    break
                  }
                }
              }
              if (!is_similar) {
                new_combinations[[i]] <- new_ori
                print_debug(paste0(
                  "Perturbed combination ", i, ": ",
                  paste(colnames(new_ori), as.numeric(new_ori), sep = "=", collapse = ",")
                ))
                break
              }
            }
          }
          return(new_combinations)
        }  
        
        ###########################################################################
        # Internal Helper Function 6: Update unit weights (with range constraints)
        ###########################################################################
        update_unit_weights <- function(ori_df, current_rmd, historical_rmd, unit_weight_env) {
          col_names <- colnames(ori_df)
          print_debug(paste0(
            "Update unit weights: Current RMD = ", round(current_rmd, 6), 
            ", Historical best RMD = ", round(historical_rmd, 6)
          ))
          
          for (col in col_names) {
            val <- as.numeric(ori_df[[col]])
            unit_id <- paste0(col, "=", val)
            
            # Initialize/get current weight (fixed: use exists() for check)
            current_weight <- if (exists(unit_id, envir = unit_weight_env, inherits = FALSE)) {
              get(unit_id, envir = unit_weight_env, inherits = FALSE)
            } else {
              print_debug(paste0("Unit ", unit_id, ": First initialization, weight = ", initial_unit_weight))
              initial_unit_weight
            }
            
            # Reward/penalty adjustment
            if (current_rmd < historical_rmd) {
              new_weight <- current_weight * reward_factor
              msg <- paste0("Combination improved, weight × ", reward_factor)
            } else if (current_rmd > historical_rmd) {
              new_weight <- current_weight * penalty_factor
              msg <- paste0("Combination worsened, weight × ", penalty_factor)
            } else {
              new_weight <- current_weight
              msg <- "RMD unchanged, weight remains the same"
            }
            print_debug(paste0(
              "Unit ", unit_id, ": ", msg, ", Before adjustment = ", round(current_weight, 4)
            ))
            
            # Range constraints (consistent with combination weight logic)
            new_weight <- max(min(new_weight, unit_weight_max), unit_weight_min)
            if (new_weight != current_weight) {
              print_debug(paste0(
                "Unit ", unit_id, ": Weight out of bounds, truncated to = ", round(new_weight, 4), 
                " (range [", unit_weight_min, ",", unit_weight_max, "])"
              ))
            }
            
            # Update weight
            assign(unit_id, new_weight, envir = unit_weight_env)
            message(paste0(
              "Unit ", unit_id, ": Weight changed from ", round(current_weight, 3), " → ", round(new_weight, 3)
            ))
          }
        }
        
        
        ###########################################################################
        # Internal Helper Function 7: Update combination weights (with range constraints, consistent with unit weight logic)
        ###########################################################################
        update_combo_weights <- function(ori_id, current_rmd, historical_rmd, combo_weight_env) {
          print_debug(paste0(
            "Update combination weights: Combination ID = ", substr(ori_id, 1, 30), "...", 
            ", Current RMD = ", round(current_rmd, 6)
          ))
          
          # Initialize/get current combination weight (fixed: use exists() for check)
          current_weight <- if (exists(ori_id, envir = combo_weight_env, inherits = FALSE)) {
            get(ori_id, envir = combo_weight_env, inherits = FALSE)
          } else {
            print_debug(paste0(
              "Combination ", substr(ori_id, 1, 30), "...: First initialization, weight = ", initial_combo_weight
            ))
            initial_combo_weight
          }
          
          # Reward/penalty adjustment
          if (current_rmd < historical_rmd) {
            new_weight <- current_weight * reward_factor
            msg <- paste0("Combination improved, weight × ", reward_factor)
          } else if (current_rmd > historical_rmd) {
            new_weight <- current_weight * penalty_factor
            msg <- paste0("Combination worsened, weight × ", penalty_factor)
          } else {
            new_weight <- current_weight
            msg <- "RMD unchanged, weight remains the same"
          }
          print_debug(paste0(
            "Combination ", substr(ori_id, 1, 30), "...: ", msg, ", Before adjustment = ", round(current_weight, 4)
          ))
          
          # Range constraints (unified with unit weights: truncated via max(min()))
          new_weight <- max(min(new_weight, combo_weight_max), combo_weight_min)
          if (new_weight != current_weight) {
            print_debug(paste0(
              "Combination ", substr(ori_id, 1, 30), "...: Weight out of bounds, truncated to = ", round(new_weight, 4), 
              " (range [", combo_weight_min, ",", combo_weight_max, "])"
            ))
          }
          
          # Update combination weight
          assign(ori_id, new_weight, envir = combo_weight_env)
          message(paste0(
            "Combination ", substr(ori_id, 1, 20), "...: Weight changed from ", round(current_weight, 3), " → ", round(new_weight, 3)
          ))
        }
        
        
        ###########################################################################
        # Internal Helper Function 8: Adjust weights with doubt factor (adjust unit + combination weights simultaneously)
        ###########################################################################
        adjust_weights_with_doubt <- function(unit_weight_env, combo_weight_env) {
          # Adjust unit weights
          unit_ids <- ls(unit_weight_env)
          if (length(unit_ids) > 0) {
            message("=== Trigger doubt mechanism: Adjust unit weights ===")
            print_debug(paste0(
              "Doubt parameters: Decay factor = ", doubt_factor, ", Perturbation amplitude = ", doubt_noise
            ))
            for (unit_id in unit_ids) {
              current_w <- get(unit_id, envir = unit_weight_env, inherits = FALSE)
              decayed_w <- current_w * doubt_factor
              perturbed_w <- decayed_w * (1 + rnorm(1, 0, doubt_noise))
              final_w <- max(min(perturbed_w, unit_weight_max), unit_weight_min)
              assign(unit_id, final_w, envir = unit_weight_env)
              message(paste0(
                "Unit ", unit_id, ": Weight changed from ", round(current_w, 3), " → ", round(final_w, 3)
              ))
            }
          }
          
          # Adjust combination weights (consistent logic with unit weights)
          combo_ids <- ls(combo_weight_env)
          if (length(combo_ids) > 0) {
            message("=== Trigger doubt mechanism: Adjust combination weights ===")
            for (combo_id in combo_ids) {
              current_w <- get(combo_id, envir = combo_weight_env, inherits = FALSE)
              decayed_w <- current_w * doubt_factor
              perturbed_w <- decayed_w * (1 + rnorm(1, 0, doubt_noise))
              final_w <- max(min(perturbed_w, combo_weight_max), combo_weight_min)
              assign(combo_id, final_w, envir = combo_weight_env)
              message(paste0(
                "Combination ", substr(combo_id, 1, 20), "...: Weight changed from ", round(current_w, 3), " → ", round(final_w, 3)
              ))
            }
          }
        }
        
        
        ###########################################################################
        # Internal Helper Function 9: Generate new combinations via combination weight sampling + unit weights
        ###########################################################################
        generate_orientation_weighted <- function(
    blueprint_df, unit_weight_env, combo_weight_env, blacklist_df, current_iter
        ) {
          print_debug(paste0(
            "Generate combinations: Iteration = ", current_iter, ", Perturbation interval = ", perturbation_freq, 
            ", Sample size = ", sample_size
          ))
          
          # ---- 1. First generate sequence1 (exactly the same as original logic) ----
          if (current_iter %% perturbation_freq == 0) {
            message(paste0("Iteration ", current_iter, ": Trigger random perturbation, generate entirely new combinations"))
            sequence1 <- generate_orientation_adjusted(
              blueprint_df, NumOR = sample_size, blacklist_df
            )
          } else {
            message("Generate new combinations via combination weight sampling + unit weights")
            combo_ids <- ls(combo_weight_env)
            
            if (length(combo_ids) == 0) {
              print_debug("No historical combinations available, generate directly based on unit weights")
              sequence1 <- lapply(
                1:sample_size,
                function(x) generate_ori_from_units(blueprint_df, unit_weight_env)
              )
            } else {
              combo_weights <- sapply(combo_ids,
                                      function(id) get(id, envir = combo_weight_env, inherits = FALSE))
              sampled_ids <- sample(combo_ids, size = sample_size, replace = TRUE, prob = combo_weights)
              print_debug(paste0("Sample based on combination weights: Selected ", length(sampled_ids), " historical combinations"))
              
              base_combos <- lapply(sampled_ids, function(id) {
                ori_json <- gsub('^"|"$', "", id)
                as.data.frame(jsonlite::fromJSON(ori_json))
              })
              sequence1 <- lapply(base_combos,
                                  function(base_ori) generate_ori_variant(base_ori, unit_weight_env))
            }
          }
          
          # ---- 2. Construct sequence2 = -sequence1 ----
          sequence2 <- lapply(sequence1, function(df) {
            df[] <- lapply(df, `-`)          # Negate all columns
            validate_ori_values(df)          # Verify values are still in {-1,1}
          })
          
          # ---- 3. Return ----
          return(list(sequence1 = sequence1,
                      sequence2 = sequence2))
        }  
        
        ###########################################################################
        # Internal Helper Function 10: Generate/fine-tune combinations based on unit weights
        ###########################################################################
        #' Generate new orientation combinations based on unit weights, optional "orthogonal to specified vector"
        #'
        #' @param blueprint_df   Orientation blueprint (used only for column names and count)
        #' @param unit_weight_env Environment storing weights for each "dimension=±1"
        #' @param input_vector   Optional; if provided, generate new vector with 90° angle to this row vector
        #' @return data.frame 1 row, all elements ±1
        generate_ori_from_units <- function(blueprint_df,
                                            unit_weight_env,
                                            input_vector = unlist(blueprint_df))  # ← Correct passing method) 
        {
          
          col_names <- colnames(blueprint_df)
          n_cols    <- length(col_names)
          new_vals  <- numeric(n_cols)
          
          ## =========================================================
          ## 1) If orthogonality is required, first symbolize input vector and check length
          ## =========================================================
          if (!is.null(input_vector)) {
            v0 <- as.integer(sign(input_vector))   # Only care about direction, not magnitude
            if (length(v0) != n_cols)
              stop("Length of input_vector does not match number of columns in blueprint")
          }
          
          ## =========================================================
          ## 2) Sample an "initial candidate" x0 by weight (same as original logic)
          ##     Higher weight → higher probability of taking the corresponding sign for that dimension
          ## =========================================================
          for (i in seq_along(col_names)) {
            col <- col_names[i]
            
            # --- Get weight for "=+1" ---
            w1 <- if (exists(paste0(col, "=1"), envir = unit_weight_env, inherits = FALSE))
              get(paste0(col, "=1"),  envir = unit_weight_env, inherits = FALSE)
            else initial_unit_weight
            
            # --- Get weight for "=-1" ---
            w_neg1 <- if (exists(paste0(col, "=-1"), envir = unit_weight_env, inherits = FALSE))
              get(paste0(col, "=-1"), envir = unit_weight_env, inherits = FALSE)
            else initial_unit_weight
            
            # Range truncation (prevent weight from becoming extreme)
            w1    <- max(min(w1,    unit_weight_max), unit_weight_min)
            w_neg1<- max(min(w_neg1,unit_weight_max), unit_weight_min)
            
            # Sample ±1 by weight probability
            new_vals[i] <- ifelse(rbinom(1, 1, w1/(w1 + w_neg1)) == 1, 1, -1)
          }
          
          ## =========================================================
          ## 3) If no orthogonality required → return directly (original path)
          ## =========================================================
          if (is.null(input_vector)) {
            return(validate_ori_values(
              as.data.frame(matrix(new_vals, nrow = 1,
                                   dimnames = list(NULL, col_names)))))
          }
          
          ## =========================================================
          ## 4) Orthogonal correction for even-dimensional subspaces
          ##    Principle: Sum of odd number of ±1 is never 0, so
          ##    – n even → strict orthogonality;
          ##    – n odd → randomly exclude 1 dimension (free), force orthogonality for remaining n-1 dimensions
          ## =========================================================
          flip_sign <- function(idx) new_vals[idx] <<- -new_vals[idx]
          
          dp <- sum(v0 * new_vals)          # Current dot product
          if (dp == 0) return(validate_ori_values(
            as.data.frame(matrix(new_vals, nrow = 1,
                                 dimnames = list(NULL, col_names)))))
          
          ## 4-a) Odd dimensions: First randomly leave one dimension out of orthogonality check
          if (n_cols %% 2 == 1) {
            free_idx <- sample(n_cols, 1)   # Can also be changed to "dimension with lowest weight"
            idx_work <- setdiff(seq_len(n_cols), free_idx)
            v0_work  <- v0[idx_work]
            dp_work  <- sum(v0_work * new_vals[idx_work])
          } else {
            idx_work <- seq_len(n_cols)
            v0_work  <- v0
            dp_work  <- dp
          }
          
          ## 4-b) In idx_work subspace: "Flip dimension with lowest weight" until dot product is zero
          ##      Each flip changes dot product by ±2, direction determined by v0[i]*new_vals[i]
          while (dp_work != 0) {
            flip_cand <- which(v0_work * new_vals[idx_work] == sign(dp_work))
            if (length(flip_cand) == 0) break
            
            flip_probs <- numeric(length(idx_work))
            for (k in seq_along(idx_work)) {
              col         <- col_names[idx_work[k]]
              unit_id_flip<- paste0(col, "=", -new_vals[idx_work[k]])
              w_flip      <- if (exists(unit_id_flip, envir = unit_weight_env, inherits = FALSE))
                get(unit_id_flip, envir = unit_weight_env, inherits = FALSE)
              else
                initial_unit_weight
              flip_probs[k] <- 1 / (1 + w_flip)   # Lower weight → higher flip probability
            }
            flip_probs[-flip_cand] <- 0
            flip_idx <- sample(idx_work, 1, prob = flip_probs)
            
            flip_sign(flip_idx)
            dp_work  <- dp_work - 2 * v0[flip_idx] * (v0[flip_idx] * new_vals[flip_idx])
          }    
          ## =========================================================
          ## 5) Package and return
          ## =========================================================
          new_ori <- as.data.frame(matrix(new_vals, nrow = 1,
                                          dimnames = list(NULL, col_names)))
          return(validate_ori_values(new_ori))
        }  
        
        generate_ori_variant <- function(base_ori, unit_weight_env) {
          # For each dimension of base_ori, decide whether to flip based on unit weights (flip probability = low weight / total weight)
          col_names <- colnames(base_ori)
          variant_ori <- base_ori
          
          for (col in col_names) {
            current_val <- as.numeric(base_ori[[col]])
            opp_val <- ifelse(current_val == 1, -1, 1)
            
            # Get unit weights (fixed: use exists() for check, replace ifnotfound parameter)
            unit_id_current <- paste0(col, "=", current_val)
            w_current <- if (exists(unit_id_current, envir = unit_weight_env, inherits = FALSE)) {
              get(unit_id_current, envir = unit_weight_env, inherits = FALSE)
            } else {
              initial_unit_weight  # Use initial value if not exists
            }
            
            unit_id_opp <- paste0(col, "=", opp_val)
            w_opp <- if (exists(unit_id_opp, envir = unit_weight_env, inherits = FALSE)) {
              get(unit_id_opp, envir = unit_weight_env, inherits = FALSE)
            } else {
              initial_unit_weight  # Use initial value if not exists
            }
            
            # Range constraints
            w_current <- max(min(w_current, unit_weight_max), unit_weight_min)
            w_opp <- max(min(w_opp, unit_weight_max), unit_weight_min)
            
            # Flip probability = opposite unit weight / (current + opposite weight)
            flip_prob <- w_opp / (w_current + w_opp)
            if (rbinom(1, 1, flip_prob) == 1) {
              variant_ori[[col]] <- opp_val
              print_debug(paste0(
                "Dimension ", col, ": Flipped from ", current_val, " to ", opp_val, 
                " (flip probability = ", round(flip_prob, 3), ")"
              ))
            }
          }
          return(validate_ori_values(variant_ori))
        }
        
        
        ###########################################################################
        # Internal Helper Function 11: Update blacklist (new mechanism)
        ###########################################################################
        update_blacklist <- function(no_progress_count, max_no_progress_iter, record_env, blacklist_env) {
          if (no_progress_count >= max_no_progress_iter) {
            message(paste0(
              "No improvement for ", no_progress_count, " consecutive rounds, trigger blacklist update mechanism"
            ))
            
            # Get current optimal records
            if (exists("best_ori_record", envir = record_env, inherits = FALSE)) {
              current_best_record <- get("best_ori_record", envir = record_env, inherits = FALSE)
              
              # Add optimal records to blacklist
              if (exists("blacklist_df", envir = blacklist_env, inherits = FALSE)) {
                current_blacklist <- get("blacklist_df", envir = blacklist_env, inherits = FALSE)
                # Extract only direction columns and remove duplicates
                ori_cols <- setdiff(colnames(current_best_record), c("Iteration", "Timestamp", "Optimal RMD"))
                to_blacklist <- unique(current_best_record[, ori_cols, drop = FALSE])
                updated_blacklist <- dplyr::bind_rows(current_blacklist, to_blacklist)
              } else {
                updated_blacklist <- current_best_record
              }
              
              # Save updated blacklist
              assign("blacklist_df", updated_blacklist, envir = blacklist_env)
              message(paste0(
                "Added ", nrow(current_best_record), " optimal combinations to blacklist, total blacklist count: ", nrow(updated_blacklist)
              ))
              
              # Clear optimal records
              assign("best_ori_record", data.frame(), envir = record_env)
              message("Cleared optimal records")
            }
            
            # Reset no-progress counter
            return(0)
          }
          return(no_progress_count)
        }
        
        
        ###########################################################################
        # Internal Helper Function 12: Record optimal results (cbind combination + RMD, rbind to global data.frame)
        ###########################################################################
        record_best_orientation <- function(best_ori, best_rmd, current_iter, record_env) {
          # Construct record row: Iteration count + combination dimensions + RMD + Timestamp
          record_row <- cbind(
            data.frame(Iteration = current_iter,  Timestamp = lubridate::now()),
            best_ori,
            data.frame(Optimal_RMD = round(best_rmd, 6))
          )
          
          # Read global records and append new row
          if (!exists("best_ori_record", envir = record_env, inherits = FALSE)) {
            assign("best_ori_record", record_row, envir = record_env)
          } else {
            existing_record <- get("best_ori_record", envir = record_env, inherits = FALSE)
            updated_record <- rbind(existing_record, record_row)
            assign("best_ori_record", updated_record, envir = record_env)
          }
          
          print_debug(paste0(
            "Optimal result recorded: Iteration ", current_iter, ", RMD = ", round(best_rmd, 6)
          ))
          return(record_row)
        }
        
        
        ###########################################################################
        # Internal Helper Function 13: Greedy fine-tuning (use improved combination as seed, local flip attempt for further optimization)
        ###########################################################################
        greedy_fine_tune <- function(
    base_ori,               # Combination that just brought improvement
    user_value,
    last_PI,
    calculate_PI_Input,
    parameters,
    initial_state,
    times,
    model_type,
    selected_var,
    tune_trials = 10,       # Maximum number of fine-tuning attempts
    flip_k = 5,             # Randomly flip k dimensions each time
    similarity_threshold = 1,
    DeBugMode = FALSE
        ) {
          # Internal debug print
          print_debug <- function(msg) {
            if (DeBugMode) message("[Fine-tuning] ", msg)
          }
          
          best_ori <- base_ori
          best_rmd <- Inf
          blacklist_tmp <- list()
          
          col_names <- colnames(base_ori)
          n_dim <- length(col_names)
          
          for (t in 1:tune_trials) {
            # 1. Generate neighbor
            flip_idx <- sample(n_dim, flip_k)
            new_ori <- base_ori
            for (idx in flip_idx) {
              new_ori[[idx]] <- -1 * new_ori[[idx]]
            }
            
            if (calc_similarity(new_ori, base_ori) >= similarity_threshold) {
              next
            }
            
            # 2. Calculate RMD
            pi_res <- calculate_PI(
              PI = as.list(last_PI),
              original_PI_VEC = calculate_PI_Input$original_PI_VEC,
              orientation_DF = new_ori,
              orientation_index = calculate_PI_Input$orientation_index,
              Result_UD = calculate_PI_Input$Result_UD,
              UPDOWN = calculate_PI_Input$UPDOWN,
              MULT = calculate_PI_Input$MULT,
              MULT_VEC = calculate_PI_Input$MULT_VEC,
              POWER = calculate_PI_Input$POWER,
              HH = calculate_PI_Input$HH,
              RR_POWER = calculate_PI_Input$RR_POWER,
              bestPL2_GAP_VALUE_IS = calculate_PI_Input$bestPL2_GAP_VALUE_IS,
              BestTRD = calculate_PI_Input$BestTRD,
              MM_T_PP_F_IS = calculate_PI_Input$MM_T_PP_F_IS,
              orientation_DF_BACK = calculate_PI_Input$orientation_DF_BACK,
              ORIG_UUDD = calculate_PI_Input$ORIG_UUDD,
              RR_Orien_IS = calculate_PI_Input$RR_Orien_IS
            )
            PI_new <- as.data.frame(pi_res$PI_UP)
            params <- as.list(PI_new[, 1:length(parameters)])
            init <- unlist(PI_new[, (ncol(PI_new) - length(initial_state) + 1):ncol(PI_new)])
            sol <- as.data.frame(deSolve::ode(
              y = init, times = as.numeric(times),
              func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
              parms = params, method = "vode"
            ))
            
            if (ode_is_invalid(sol, target_len = nrow(user_value))) {
              message("❌ Fine-tuning ODE abnormal, added to temporary blacklist")
              blacklist_tmp[[length(blacklist_tmp) + 1]] <- new_ori
              rmd <- Inf
              sol <- user_value
            } else {
              rmd <- calc_RMD(sol1 = sol, sol2 = user_value, sol0 = OriSol, var = selected_var)$RMD
            }
            rmd <- calc_RMD(sol1 = sol, sol2 = user_value, sol0 = OriSol, var = selected_var)$RMD
            
            print_debug(paste0("Fine-tuning ", t, " RMD = ", round(rmd, 6)))
            
            # 3. Success/failure determination
            if (rmd < best_rmd) {
              best_ori <- new_ori
              best_rmd <- rmd
              print_debug("→ Updated fine-tuning best")
            } else {
              blacklist_tmp[[length(blacklist_tmp) + 1]] <- new_ori
              print_debug("→ Added to temporary blacklist")
            }
          }
          
          # Sync blacklist before returning
          blacklist_df <- get("blacklist_df", envir = blacklist_env, inherits = FALSE)
          return(list(
            best_ori = best_ori,
            best_rmd = best_rmd,
            blacklist_add = dplyr::bind_rows(blacklist_tmp)
          ))
        }
        
        
        ###########################################################################
        # Core Logic 1: Initialize global environments (unit weights/combination weights/records/blacklist, etc.)
        ###########################################################################
        print_debug("=== Initialize global environments ===")
        # Unit weight environment
        if (!exists(".unit_weight_env", envir = parent.frame())) {
          assign(".unit_weight_env", new.env(hash = TRUE), envir = parent.frame())
          print_debug("Initialized unit weight environment (.unit_weight_env)")
        }
        unit_weight_env <- get(".unit_weight_env", envir = parent.frame())
        
        # Combination weight environment
        if (!exists(".combo_weight_env", envir = parent.frame())) {
          assign(".combo_weight_env", new.env(hash = TRUE), envir = parent.frame())
          print_debug("Initialized combination weight environment (.combo_weight_env)")
        }
        combo_weight_env <- get(".combo_weight_env", envir = parent.frame())
        
        # Optimal result record environment
        if (!exists(".best_ori_record_env", envir = parent.frame())) {
          assign(".best_ori_record_env", new.env(hash = TRUE), envir = parent.frame())
          print_debug("Initialized optimal result record environment (.best_ori_record_env)")
        }
        record_env <- get(".best_ori_record_env", envir = parent.frame())
        
        # Blacklist environment (new mechanism: store data.frame)
        if (!exists(".blacklist_env", envir = parent.frame())) {
          assign(".blacklist_env", new.env(hash = TRUE), envir = parent.frame())
          assign("blacklist_df", data.frame(), envir = .blacklist_env)
          print_debug("Initialized blacklist environment (.blacklist_env)")
        }
        blacklist_env <- get(".blacklist_env", envir = parent.frame())
        blacklist_df <- get("blacklist_df", envir = blacklist_env, inherits = FALSE)
        
        # No-progress counter environment
        if (!exists(".no_progress_env", envir = parent.frame())) {
          assign(".no_progress_env", new.env(hash = TRUE), envir = parent.frame())
          assign("no_progress_count", 0, envir = .no_progress_env)
          print_debug("Initialized no-progress counter environment (.no_progress_env)")
        }
        no_progress_env <- get(".no_progress_env", envir = parent.frame())
        no_progress_count <- get("no_progress_count", envir = no_progress_env, inherits = FALSE)
        
        # Combination RMD environment
        if (!exists(".combo_rmd_env", envir = parent.frame())) {
          assign(".combo_rmd_env", new.env(hash = TRUE), envir = parent.frame())
        }
        combo_rmd_env <- get(".combo_rmd_env", envir = parent.frame())
        
        # Global best RMD environment
        if (!exists(".global_best_rmd_env", envir = parent.frame())) {
          assign(".global_best_rmd_env", new.env(hash = TRUE), envir = parent.frame())
          assign("global_best", Inf, envir = .global_best_rmd_env)
        }
        global_best_env <- get(".global_best_rmd_env", envir = parent.frame())
        historical_global_best <- get("global_best", envir = global_best_env, inherits = FALSE)
        
        # Iteration counter
        if (!exists(".total_iter_count", envir = parent.frame())) {
          assign(".total_iter_count", 0, envir = parent.frame())
        }
        total_iter <- get(".total_iter_count", envir = parent.frame()) + 1
        assign(".total_iter_count", total_iter, envir = parent.frame())
        message(paste0("=== Total iteration count: ", total_iter, " ==="))
        
        
        ###########################################################################
        # Core Logic 2: Generate combinations (unit + combination weight collaboration)
        ###########################################################################
        print_debug("=== Generate new combinations ===")
        ori_sequences <- generate_orientation_weighted(
          blueprint_df = validate_ori_values(orientation_DF),
          unit_weight_env = unit_weight_env,
          combo_weight_env = combo_weight_env,
          blacklist_df = blacklist_df,
          current_iter = total_iter
        )
        sequence1 <- ori_sequences$sequence1
        sequence2 <- ori_sequences$sequence2
        
        
        ###########################################################################
        # Core Logic 3: Calculate RMD (evaluate combination quality)
        ###########################################################################
        print_debug("=== Calculate combination RMD ===")
        OriMidSel <- data.frame()
        current_ori_rmd <- list()
        
        for (i in 1:length(sequence1)) {
          message(paste0("--- Processing combination pair ", i, "/", length(sequence1), " ---"))
          # Calculate for sequence1
          ori1 <- sequence1[[i]]
          ori1_id <- serialize_orientation(ori1)
          
          result1 <- calculate_PI(
            PI = as.list(last_PI),
            original_PI_VEC = calculate_PI_Input$original_PI_VEC,
            orientation_DF = ori1,
            orientation_index = calculate_PI_Input$orientation_index,
            Result_UD = calculate_PI_Input$Result_UD,
            UPDOWN = calculate_PI_Input$UPDOWN,
            MULT = calculate_PI_Input$MULT,
            MULT_VEC = calculate_PI_Input$MULT_VEC,
            POWER = calculate_PI_Input$POWER,
            HH = calculate_PI_Input$HH,
            RR_POWER = calculate_PI_Input$RR_POWER,
            bestPL2_GAP_VALUE_IS = calculate_PI_Input$bestPL2_GAP_VALUE_IS,
            BestTRD = calculate_PI_Input$BestTRD,
            MM_T_PP_F_IS = calculate_PI_Input$MM_T_PP_F_IS,
            orientation_DF_BACK = calculate_PI_Input$orientation_DF_BACK,
            ORIG_UUDD = calculate_PI_Input$ORIG_UUDD,
            RR_Orien_IS = calculate_PI_Input$RR_Orien_IS
          )
          PI_1 <- as.data.frame(result1$PI_UP)
          params1 <- as.list(PI_1[, 1:length(parameters)])
          init1 <- unlist(PI_1[, (ncol(PI_1) - length(initial_state) + 1):ncol(PI_1)])
          sol1 <- as.data.frame(deSolve::ode(
            y = init1, times = as.numeric(times),
            func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
            parms = params1, method = "vode"
          ))
          
          if (ode_is_invalid(sol1, target_len = nrow(user_value))) {
            message("❌ sequence1 ODE abnormal, added to blacklist -> ", substr(ori1_id, 1, 30))
            blacklist_df <- dplyr::bind_rows(
              blacklist_df,
              ori1[, setdiff(colnames(ori1), "RMD"), drop = FALSE]
            )
            assign("blacklist_df", blacklist_df, envir = blacklist_env)
            RMD1 <- list(RMD = Inf)
            sol1 <- user_value
          } else {
            RMD1 <- calc_RMD(sol1 = sol1, sol2 = user_value, sol0 = OriSol, var = selected_var)
          }
          RMD1 <- calc_RMD(sol1 = sol1, sol2 = user_value, sol0 = OriSol, var = selected_var)
          current_ori_rmd[[ori1_id]] <- RMD1$RMD
          message(paste0("Sequence1 combination ", i, " RMD: ", round(RMD1$RMD, 6)))
          # Sync blacklist
          blacklist_df <- get("blacklist_df", envir = blacklist_env, inherits = FALSE)
          
          # Calculate for sequence2 (same logic as sequence1)
          ori2 <- sequence2[[i]]
          ori2_id <- serialize_orientation(ori2)
          result2 <- calculate_PI(
            PI = as.list(last_PI),
            original_PI_VEC = calculate_PI_Input$original_PI_VEC,
            orientation_DF = ori2,
            orientation_index = calculate_PI_Input$orientation_index,
            Result_UD = calculate_PI_Input$Result_UD,
            UPDOWN = calculate_PI_Input$UPDOWN,
            MULT = calculate_PI_Input$MULT,
            MULT_VEC = calculate_PI_Input$MULT_VEC,
            POWER = calculate_PI_Input$POWER,
            HH = calculate_PI_Input$HH,
            RR_POWER = calculate_PI_Input$RR_POWER,
            bestPL2_GAP_VALUE_IS = calculate_PI_Input$bestPL2_GAP_VALUE_IS,
            BestTRD = calculate_PI_Input$BestTRD,
            MM_T_PP_F_IS = calculate_PI_Input$MM_T_PP_F_IS,
            orientation_DF_BACK = calculate_PI_Input$orientation_DF_BACK,
            ORIG_UUDD = calculate_PI_Input$ORIG_UUDD,
            RR_Orien_IS = calculate_PI_Input$RR_Orien_IS
          )
          PI_2 <- as.data.frame(result2$PI_DOWN)
          params2 <- as.list(PI_2[, 1:length(parameters)])
          init2 <- unlist(PI_2[, (ncol(PI_2) - length(initial_state) + 1):ncol(PI_2)])
          sol2 <- as.data.frame(deSolve::ode(
            y = init2, times = as.numeric(times),
            func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
            parms = params2, method = "vode"
          ))
          
          if (ode_is_invalid(sol2, target_len = nrow(user_value))) {
            message("❌ sequence2 ODE abnormal, added to blacklist -> ", substr(ori2_id, 1, 30))
            blacklist_df <- dplyr::bind_rows(
              blacklist_df,
              ori2[, setdiff(colnames(ori2), "RMD"), drop = FALSE]
            )
            assign("blacklist_df", blacklist_df, envir = blacklist_env)
            RMD2 <- list(RMD = Inf)
            sol2 <- user_value
          } else {
            RMD2 <- calc_RMD(sol1 = sol2, sol2 = user_value, sol0 = OriSol, var = selected_var)
          }
          RMD2 <- calc_RMD(sol1 = sol2, sol2 = user_value, sol0 = OriSol, var = selected_var)
          current_ori_rmd[[ori2_id]] <- RMD2$RMD
          message(paste0("Sequence2 combination ", i, " RMD: ", round(RMD2$RMD, 6)))
          # Sync blacklist
          blacklist_df <- get("blacklist_df", envir = blacklist_env, inherits = FALSE)
          
          # Merge results
          OMS1 <- cbind(ori1, RMD = round(RMD1$RMD, 6))
          OMS2 <- cbind(ori2, RMD = round(RMD2$RMD, 6))
          OriMidSel <- rbind(OriMidSel, OMS1, OMS2)
        }
        
        
        ###########################################################################
        # Core Logic 4: Select optimal combination + update weights + record results
        ###########################################################################
        print_debug("=== Process results of current round ===")
        # Select optimal combination and RMD
        final_rmd_min <- min(as.numeric(OriMidSel$RMD), na.rm = TRUE)
        best_ori_candidates <- OriMidSel[as.numeric(OriMidSel$RMD) == final_rmd_min, ]
        best_ori <- validate_ori_values(best_ori_candidates[1, colnames(orientation_DF)])
        best_ori_id <- serialize_orientation(best_ori)
        
        # Select optimal PI
        if (RMD2$RMD > RMD1$RMD) {
          best_PI <- PI_1
          message(paste0("Optimal PI from sequence1 (RMD: ", round(RMD1$RMD, 6), ")"))
        } else {
          best_PI <- PI_2
          message(paste0("Optimal PI from sequence2 (RMD: ", round(RMD2$RMD, 6), ")"))
        }
        
        # Determine if improved + update no-progress counter
        is_progress <- final_rmd_min < historical_global_best
        if (is_progress) {
          assign("global_best", final_rmd_min, envir = global_best_env)
          no_progress_count <- 0  # Reset counter if improved
          message(paste0(
            "=== Improved in current round: Global best RMD changed from ", round(historical_global_best, 6), 
            " → ", round(final_rmd_min, 6), " ==="
          ))
        } else {
          no_progress_count <- no_progress_count + 1  # Increase counter if no improvement
          message(paste0(
            "=== No improvement in current round: Current RMD = ", round(final_rmd_min, 6), 
            ", Global best = ", round(historical_global_best, 6), 
            ", Consecutive no-improvement rounds = ", no_progress_count, " ==="
          ))
          adjust_weights_with_doubt(unit_weight_env, combo_weight_env)  # Adjust unit + combination weights simultaneously
        }
        
        # Greedy fine-tuning after improvement
        if (is_progress) {
          message(">>> Start greedy fine-tuning ...")
          
          cat(
            "[Fine-tuning] Similarity threshold = ", similarity_threshold, 
            "  base_ori = ", paste(as.numeric(best_ori), collapse = ""), "\n"
          )
          tune_res <- greedy_fine_tune(
            base_ori = best_ori,
            user_value = user_value,
            last_PI = last_PI,
            calculate_PI_Input = calculate_PI_Input,
            parameters = parameters,
            initial_state = initial_state,
            times = times,
            model_type = model_type,
            selected_var = selected_var,
            tune_trials = 5,
            flip_k = 1,
            DeBugMode = DeBugMode
          )
          
          # If fine-tuning is better, replace current round's optimal
          if (tune_res$best_rmd < final_rmd_min) {
            best_ori <- tune_res$best_ori
            final_rmd_min <- tune_res$best_rmd
            message(paste0("RMD further reduced after fine-tuning → ", round(final_rmd_min, 6)))
          }
          
          # Immediately add combinations that failed fine-tuning to blacklist
          if (nrow(tune_res$blacklist_add) > 0) {
            blacklist_env <- get(".blacklist_env", envir = parent.frame())
            current_df <- get("blacklist_df", envir = blacklist_env, inherits = FALSE)
            updated_df <- dplyr::bind_rows(current_df, tune_res$blacklist_add)
            assign("blacklist_df", updated_df, envir = blacklist_env)
            message(paste0("Fine-tuning added ", nrow(tune_res$blacklist_add), " combinations to blacklist"))
          }
        }
        
        # Save no-progress counter
        assign("no_progress_count", no_progress_count, envir = no_progress_env)
        
        # Update weights in debug mode
        if (DeBugMode) {
          message("--- Update unit weights and combination weights ---")
          invisible(lapply(names(current_ori_rmd), function(ori_id) {
            current_rmd <- current_ori_rmd[[ori_id]]
            ori <- as.data.frame(jsonlite::fromJSON(gsub("^\"|\"$", "", ori_id)))
            
            # Update unit weights
            hist_rmd <- if (exists(ori_id, envir = combo_rmd_env, inherits = FALSE)) {
              get(ori_id, envir = combo_rmd_env, inherits = FALSE)$best_rmd
            } else {
              Inf
            }
            update_unit_weights(ori, current_rmd, hist_rmd, unit_weight_env)
            
            # Update combination weights
            update_combo_weights(ori_id, current_rmd, hist_rmd, combo_weight_env)
            
            # Update combination RMD records
            if (!exists(ori_id, envir = combo_rmd_env, inherits = FALSE)) {
              assign(ori_id, list(count = 1, best_rmd = current_rmd), envir = combo_rmd_env)
            } else {
              combo_data <- get(ori_id, envir = combo_rmd_env, inherits = FALSE)
              new_count <- combo_data$count + 1
              new_best_rmd <- min(combo_data$best_rmd, current_rmd)
              assign(ori_id, list(count = new_count, best_rmd = new_best_rmd), envir = combo_rmd_env)
            }
          }))
        }
        
        # Record optimal results
        record_best_orientation(best_ori, final_rmd_min, total_iter, record_env)
        
        # Check and update blacklist (new mechanism)
        no_progress_count <- update_blacklist(
          no_progress_count, max_no_progress_iter, record_env, blacklist_env
        )
        assign("no_progress_count", no_progress_count, envir = no_progress_env)
        
        
        ###########################################################################
        # Core Logic 5: Return results (including weight ranges + optimal records)
        ###########################################################################
        best_ori_record <- if (exists("best_ori_record", envir = record_env, inherits = FALSE)) {
          get("best_ori_record", envir = record_env, inherits = FALSE)
        } else {
          data.frame()
        }
        
        blacklist_df <- get("blacklist_df", envir = blacklist_env, inherits = FALSE)
        
        return(list(
          best_PI = best_PI,
          best_orientation = best_ori,
          current_rmd_min = final_rmd_min,
          global_best_rmd = get("global_best", envir = global_best_env, inherits = FALSE),
          total_iter = total_iter,
          blacklist_size = nrow(blacklist_df),
          is_progress = is_progress,
          no_progress_count = no_progress_count,
          # Weight range information (unified for units and combinations)
          unit_weight_range = c(min = unit_weight_min, max = unit_weight_max),
          combo_weight_range = c(min = combo_weight_min, max = combo_weight_max),
          # Optimal result records (complete data.frame)
          best_ori_record = best_ori_record,
          # Blacklist records (complete data.frame)
          blacklist_record = blacklist_df
        ))
      }      
      
      ###########################################################################
      # 2. 重置函数：清空所有环境（含权重/记录/黑名单/无进步计数器）
      ###########################################################################
      reset_orientation_weights <- function(DeBugMode = FALSE) {
        # Internal debug print
        print_debug <- function(msg) {
          if (DeBugMode) message(paste0("[Debug Mode - Reset] ", msg))
        }
        
        print_debug("=== Start resetting all environments ===")
        # Clear unit weight environment
        if (exists(".unit_weight_env", envir = parent.frame())) {
          rm(".unit_weight_env", envir = parent.frame())
          message("Unit weight environment cleared")
        }
        # Clear combination weight environment
        if (exists(".combo_weight_env", envir = parent.frame())) {
          rm(".combo_weight_env", envir = parent.frame())
          message("Combination weight environment cleared")
        }
        # Clear optimal result record environment
        if (exists(".best_ori_record_env", envir = parent.frame())) {
          rm(".best_ori_record_env", envir = parent.frame())
          message("Optimal result record environment cleared")
        }
        # Clear blacklist environment (new mechanism)
        if (exists(".blacklist_env", envir = parent.frame())) {
          rm(".blacklist_env", envir = parent.frame())
          message("Blacklist environment cleared")
        }
        # Clear no-progress counter environment
        if (exists(".no_progress_env", envir = parent.frame())) {
          rm(".no_progress_env", envir = parent.frame())
          message("No-progress counter environment cleared")
        }
        # Clear combination RMD environment
        if (exists(".combo_rmd_env", envir = parent.frame())) {
          rm(".combo_rmd_env", envir = parent.frame())
          message("Combination RMD environment cleared")
        }
        # Clear global best RMD environment
        if (exists(".global_best_rmd_env", envir = parent.frame())) {
          rm(".global_best_rmd_env", envir = parent.frame())
          message("Global best RMD environment cleared")
        }
        # Reset iteration counter
        if (exists(".total_iter_count", envir = parent.frame())) {
          assign(".total_iter_count", 0, envir = parent.frame())
          message("Iteration counter reset to 0")
        }
        print_debug("=== Reset completed ===")
      }      
      ###########################################################################
      # 3. 辅助函数：查看优选记录（从全局环境提取data.frame）
      ###########################################################################
      view_best_ori_record <- function() {
        if (exists(".best_ori_record_env", envir = parent.frame())) {
          record_env <- get(".best_ori_record_env", envir = parent.frame())
          if (exists("best_ori_record", envir = record_env, inherits = FALSE)) {
            return(get("best_ori_record", envir = record_env, inherits = FALSE))
          } else {
            message("No optimal records available (iterations not run)")
            return(data.frame())
          }
        } else {
          message("Optimal record environment not initialized (please run an iteration first)")
          return(data.frame())
        }
      }
      
      
      ###########################################################################
      # 4. Helper function: View blacklist records (extract data.frame from global environment)
      ###########################################################################
      view_blacklist_record <- function() {
        if (exists(".blacklist_env", envir = parent.frame())) {
          blacklist_env <- get(".blacklist_env", envir = parent.frame())
          if (exists("blacklist_df", envir = blacklist_env, inherits = FALSE)) {
            return(get("blacklist_df", envir = blacklist_env, inherits = FALSE))
          } else {
            message("Blacklist is empty")
            return(data.frame())
          }
        } else {
          message("Blacklist environment not initialized (please run an iteration first)")
          return(data.frame())
        }
      }
      #此处，我们分别以3和4为参数漂移偏好方向位置作标签，
      #当运行while循环时，如果它们交替出现，则可认为参数来到一处“优势区段”。
      #但是，它们之所以会尝试上下漂移，终究是因为在予以随机波动的幅度限制，让参数漂移没法迈出更小的距离。
      #所以，我们需要在参数漂移至优势区段时，予以其迈出更小距离的能力。
      #另一方面，我们要确认优势区段的上限和下限。
      #显然，当上下漂移现象出现时，选取最新参数和第二最新参数即可，使用pmax()和pmin()确定它们各自是上限还是下限。
      #在确认了优势区段的范围后，先前基于优化前的参数而随机赋予波动幅度带来猜测缓慢现象便可解决。
      #而下一个随机行为，则是直接在优势区段里随机采样，并继续使用参数漂移偏好方法。
      #如此循环，不断缩小优势区段，即可高精度定位优质参数。
      #首先，将测定值开始时的数据纳入初始状态的对应区域
      #initial_state[selected_var] <- user_value[rownames(user_value) == 0,selected_var]
      while(TRUE) {
        # Display prompt message
        cat("Please confirm the current acceptable Relative Gap of Comprehensive Curve Evaluation Value (RGCCEV): (Recommended: 0.01)\n")
        cat("Please enter a value greater than 0 and less than 0.1: ")
        
        # Read user input
        input <- readLines(n = 1)
        
        # Attempt to convert input to numeric
        BestTRD <- as.numeric(input)
        
        # Check if input is valid
        if(!is.na(BestTRD) && BestTRD > 0 && BestTRD < 0.1) {
          # Input is valid, exit loop
          break
        } else {
          # Input is invalid, prompt user to re-enter
          cat("Invalid input! Please enter a value between 0 and 0.1.\n\n")
        }
      }
      
      MAX_INDEX_L <- 10
      while(TRUE) {
        # Display prompt message
        cat("Please confirm the maximum number of search iterations. (Recommended: 500)\n")
        cat("Please enter an integer greater than or equal to 10: ")
        
        # Read user input
        input <- readLines(n = 1)
        
        # Attempt to convert input to numeric
        MAX_INDEX_L <- as.numeric(input)
        
        # Check if input is valid: not NA, >=10, and is an integer
        if(!is.na(MAX_INDEX_L) && MAX_INDEX_L >= 10 && MAX_INDEX_L == as.integer(MAX_INDEX_L)) {
          # Input is valid, exit loop
          break
        } else {
          # Input is invalid, prompt user to re-enter with specific error
          if(is.na(MAX_INDEX_L)) {
            cat("Invalid input! Please enter a valid number.\n\n")
          } else if(MAX_INDEX_L < 10) {
            cat("Invalid input! Please enter a value greater than or equal to 10.\n\n")
          } else {
            cat("Invalid input! You must enter an integer.\n\n")
          }
        }
      }
      
      
      
      
      prev_rate <- 0  # 初始速率设为0
      INDEX <- 1
      RR_TicVec_IIDOCK <- FALSE
      
      # 确保加载必要的包
      if (!require("deSolve")) {
        install.packages("deSolve")
        library(deSolve)
      }
      library(memoise)
      #forget(make_gradient_matrix)
      # 初始化图形设备（只创建一个窗口）
      init_plot_device <- function() {
        # Check if there are existing devices and close them
        if (length(dev.list()) > 0) {
          dev.off(dev.list()[1])
        }
        
        # Create a single graphics window based on the operating system
        if (Sys.info()["sysname"] == "Windows") {
          windows(title = "Dynamically Updated Plot")  # Windows system
        } else if (Sys.info()["sysname"] == "Darwin") {
          quartz(title = "Dynamically Updated Plot")   # macOS system
        } else {
          X11(title = "Dynamically Updated Plot")      # Linux system
        }
      }
      
      # 初始化设备（只需要运行一次）
      # 改进的绘图函数 - 在原图基础上叠加user_value[,2]
      # Initialize device (only needs to be run once)
      # Improved plotting function - overlays user_value[,2] on the original plot
      plot_view_FUNC <- function(){
        # Check if necessary variables exist
        if (!exists("selected_var")) {
          stop("Variable 'selected_var' is not defined. Please set the variable to plot first.")
        }
        if (!exists("PIV_df")) {
          stop("Data frame 'PIV_df' not found")
        }
        if (!exists("TBPP_CUBE_model")) {
          stop("Model function 'TBPP_CUBE_model' is not defined")
        }
        if (!exists("user_value")) {
          stop("Data 'user_value' not found")
        }
        # Check if user_value has at least two columns
        if (ncol(user_value) < 2) {
          stop("user_value needs to contain at least two columns of data")
        }
        
        # Get parameters and state
        parameters <- as.list(PIV_df[nrow(PIV_df), 1:length(parameters)])
        state <- unlist(PIV_df[nrow(PIV_df), (length(parameters)+1):(ncol(PIV_df)-2)])
        
        # Define time points
        times <- seq(0, 48, by = 0.1)
        
        # Solve ODE
        solution <- ode(
          y = state,
          times = times,
          func = TBPP_CUBE_model, 
          parms = parameters, 
          method = "vode"
        )
        
        # Convert to data frame
        solution_df <- as.data.frame(solution)
        
        # Check if selected_var exists in results
        if (!selected_var %in% colnames(solution_df)) {
          stop(paste("Variable", selected_var, "is not in the solution results"))
        }
        
        # Ensure using current device (same window)
        dev.set(dev.list()[1])
        
        # Clear current plot but keep window
        plot.new()
        
        # Plot original curve
        with(solution_df, {
          plot(time, get(selected_var), 
               type = "l", 
               lwd = 2,
               col = "blue",
               xlab = "Time",
               ylab = "Value",
               main = paste0("Dynamically Updated Plot: ", INDEX, "th Fitting Result"),
               # Adjust y-axis range to fit both curves
               ylim = c(0, max(c(get(selected_var), user_value[,2])) * 1.5))
          
          # Overlay user_value[,2] on the original plot
          lines(user_value[,1], user_value[,2],  # Assuming first column is time, second is value
                type = "l", 
                lwd = 2, 
                col = "red")  # Use different color for distinction
          
          # Add grid
          grid()
          
          # Add legend to distinguish the two lines
          legend("topright", 
                 legend = c(selected_var, "user_value"),
                 col = c("blue", "red"),
                 lwd = 2)
        })
        
        # Refresh device to show updates
        dev.flush()
      }
      init_plot_device()
      PIII1 <- FALSE  #这个放置于循环开始之前
      
      
      PI_MOVE_Trigger <- FALSE  #这个放置于循环开始之前
      
      #另一方面，我们要确认优势区段的上限和下限。
      #显然，当上下漂移现象出现时，选取最新参数和第二最新参数即可，使用pmax()和pmin()确定它们各自是上限还是下限。
      #在确认了优势区段的范围后，先前基于优化前的参数而随机赋予波动幅度带来猜测缓慢现象便可解决。
      
      #而下一个随机行为，则是直接在优势区段里随机采样，并继续使用参数漂移偏好方法。
      #如此循环，不断缩小优势区段，即可高精度定位优质参数。
      #首先，将测定值开始时的数据纳入初始状态的对应区域
      #initial_state[selected_var] <- user_value[rownames(user_value) == 0,selected_var]
      RR_POWER <- 1
      
      best_parameters <- list() #初始化
      new_initial_state <- list()
      
      
      PI <- c(parameters,as.list(initial_state))
      original_PI <- PI
      
      original_PI_VEC <- unlist(PI)
      best_PI <- list()
      TRUE_Best_PI <- PI
      
      TRUE_Best_Parameters <- parameters
      #TRUE_Best_Parameters_IS <- as.list(initial_state)
      
      
      
      
      
      MULT <- 1 
      
      
      
      bestPL2 <- data.frame()
      #bestPL2_IS <- data.frame()
      
      
      
      
      
      GAP2 <- data.frame()
      #GAP2_IS <- data.frame()
      bestPL2_GAP_VALUE <- 1
      bestPL2_GAP_VALUE_IS <- 1
      TicVec <- vector()
      #TicVec_IS <- vector()
      last2_GAP <- "last2_GAP"
      #last2_GAP_IS <- "last2_GAP_IS"
      last2_RMD <- "last2_RMD"
      #last2_RMD_IS <- "last2_RMD_IS"
      E_vector <- vector()
      #E_vector_IS <- vector()
      POWER <- 1
      
      
      
      orientation_DF <- as.data.frame(t(data.frame(a = 1:length(original_PI),
                                                   A = TRUE)))
      orientation_DF <- orientation_DF[2,]
      colnames(orientation_DF) <- names(original_PI)
      n <- ncol(orientation_DF)
      
      # 生成与列数相同长度的随机向量，包含1和-1（各占约50%）
      random_values <- sample(c(1, -1), size = n, replace = TRUE)
      
      # 将数据框中的值替换为随机生成的1和-1
      orientation_DF[1, ] <- random_values
      
      
      #orientation_DF_IS <- as.data.frame(t(data.frame(a = 1:length(initial_state),
      #                                             A = TRUE)))
      #orientation_DF_IS <- orientation_DF_IS[2,]
      #colnames(orientation_DF_IS) <- names(initial_state)
      Result_UD <- NULL
      UPDOWN <- NULL
      NEXT_SOPA <- "NEXT_SOPA"
      
      #original_parameters_IS <- as.list(initial_state)
      #original_PI_VEC_IS <- unlist(original_parameters_IS)
      # Result_UD_IS <- NULL
      #UPDOWN_IS <- NULL
      #NEXT_SOPA_IS <- "NEXT_SOPA_IS"
      ERROR_VEC <- vector()
      #ERROR_VEC_IS <- vector()
      INDEX_VEC <- vector()
      
      orientation_DF_Last <- NULL
      #orientation_DF_Last_IS <- NULL
      orientation_DF_Last_STA <- TRUE
      #orientation_DF_Last_IS_STA <- TRUE
      
      #  orientation_index_IS <- as.data.frame(t(data.frame(a = 1:length(initial_state),
      #                                                 A = -1)))
      # orientation_index_IS <- orientation_index_IS[2,]
      #colnames(orientation_index_IS) <- names(initial_state)
      
      
      orientation_index <- as.data.frame(t(data.frame(a = 1:length(PI),
                                                      A = -1)))
      orientation_index <- orientation_index[2,]
      
      colnames(orientation_index) <- names(PI)
      
      HH <- 1
      #HH_IS <- 1
      CHANGE_PP <- data.frame() #我们用于绘制参数数值变化情况的素材。
      CHANGE_IS <- data.frame() 
      VALUE_POINTS <- data.frame() #我们用于绘制预测值与测定值RGCCEV相对比变化情况的素材。
      #   initial_state[selected_var] <- user_value[rownames(user_value) == 0,2] #注意，测定值第零时刻的值即已知的初始状态。
      
      #注意，为了确保预测连续性，我们需要使用最近一次的预测数据。
      if(file.exists("PBPP_RESULT/new_parameters.xlsx") && file.exists("PBPP_RESULT/new_initial_state.xlsx")){
        Last_parameters <- openxlsx::read.xlsx("PBPP_RESULT/new_parameters.xlsx")
        Last_parameters <- as.list(Last_parameters)
        Last_initial_state <- openxlsx::read.xlsx("PBPP_RESULT/new_initial_state.xlsx")
        Last_initial_state <- unlist(Last_initial_state)
        #Last_initial_state[selected_var] <- user_value[rownames(user_value) == 0,selected_var]
        
        #    Last_initial_state[selected_var] <- user_value[rownames(user_value) == 0,2] #注意，测定值第零时刻的值即已知的初始状态。
        Last_sol <- as.data.frame(ode(
          y = unlist(Last_initial_state),
          times = as.numeric(times),
          func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
          parms = as.list(Last_parameters),
          method = "vode"
        ))
      } else {
        Last_parameters <- parameters
        Last_initial_state <- initial_state
        #Last_initial_state[selected_var] <- user_value[rownames(user_value) == 0,selected_var]
        
        Last_sol <- as.data.frame(ode(
          y = unlist(Last_initial_state),
          times = as.numeric(times),
          func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
          parms = Last_parameters,
          method = "vode"
        ))
      }
      
      Last_PI <- c(Last_parameters,as.list(Last_initial_state))
      
      PI34 <- PI
      
      
      
      
      
      
      
      
      
      ORIG_UD <- 1e+14
      PARA_LIST <- list()
      IS_LIST <- list()
      SOLT_LIST <- list()
      MULT_VEC <- vector()
      #ERROR_VEC_II_IS <- vector()
      FSL <- FALSE
      
      ALL_EV <- vector()
      #ALL_EV_IS <- vector()
      ALL_D <- FALSE
      #ALL_D_IS <- FALSE
      RR_TicVec <- FALSE
      #RR_TicVec_IS <- FALSE
      RR_OI <- 1
      #RR_OI_IS <- 1
      RR_EM <- FALSE
      #RR_EM_IS <- FALSE
      RR_TRI <- FALSE
      #RR_TRI_IS <- FALSE
      
      OrienPP <- data.frame()
      OrienIS <- data.frame()
      RESET <- FALSE
      
      BREAK_ALL <- FALSE
      PP_ORIG_U_D <- as.data.frame(PI)
      PP_ORIG_U <- PP_ORIG_U_D * ORIG_UD
      PP_ORIG_D <- PP_ORIG_U_D / ORIG_UD
      
      orientation_DF_BACK <- data.frame(matrix(-1, nrow = 1, ncol = ncol(orientation_DF)))
      colnames(orientation_DF_BACK) <- colnames(orientation_DF)
      #orientation_DF_BACK_IS <- data.frame(matrix(-1, nrow = 1, ncol = ncol(orientation_DF_IS)))
      #colnames(orientation_DF_BACK_IS) <- colnames(orientation_DF_IS)
      ORIG_UUDD <- data.frame(matrix(FALSE, nrow = 1, ncol = ncol(orientation_DF)))
      colnames(ORIG_UUDD) <- colnames(orientation_DF)
      ORIG_UUDD <- unlist(ORIG_UUDD)
      #ORIG_UUDD_IS <- data.frame(matrix(FALSE, nrow = 1, ncol = ncol(orientation_DF_IS)))
      #colnames(ORIG_UUDD_IS) <- colnames(orientation_DF_IS)
      #ORIG_UUDD_IS <- unlist(ORIG_UUDD_IS)
      RTV_ST <- FALSE
      #RTV_ST_IS <- FALSE
      NEXT_VEC <- vector()
      #NEXT_VEC_IS <- vector()
      RR_Ori_STA <- 1 #注意，这一个放在总迭代循环开始前
      RR_Ori_STA <- 1 #注意，这一个放在总迭代循环开始前
      RR_Orien <- as.data.frame(PI)
      RR_Orien <- rbind(RR_Orien,RR_Orien)
      
      RR_Orien[1,] <- 1
      RR_Orien[2,] <- 0
      
      PIV_df <- data.frame()
      #RR_Ori_STA_IS <- 1 #注意，这一个放在总迭代循环开始前
      #RR_Orien_IS <- as.data.frame(as.list(initial_state))
      #RR_Orien_IS[] <- 1
      RRTFO <- FALSE
      #RRTFO_IS <- FALSE
      
      RMD_Reco <- 1
      RMD_Reco2 <- 2
      #RMD_Reco_IS <- 1
      #RMD_Reco2_IS <- 2
      GR_Trigger <-F
      #BestTRD <- 0.001
      
      
      TRUE_TO_FALSE <- FALSE
      RESET_RRO <- FALSE
      
      #设置RMD_GAP值存储器
      RMD_GAP_BOXER <- data.frame()
      
      
      
      parameters <- TRUE_Best_Parameters
      #initial_state[selected_var] <- user_value[rownames(user_value) == 0,selected_var]
      
      
      
      
      
      FS <- as.data.frame(ode(
        y = unlist(initial_state),
        times = times,
        func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
        parms = parameters,
        method = "vode"
      ))
      FSL <- !any(is.na(FS)) && length(SOLT_LIST) > 0
      Final_parameters <- parameters 
      Final_initial_state <- unlist(initial_state)
      if(( (bestPL2_GAP_VALUE < BestTRD) && FSL) || (ALL_D && ALL_D_IS && FSL)){
        break()#SEM IS PDP的每一次运行会尝试纠正错误直到总绝对误差比例尽可能降低。到显示ℹ️⚠➡️🛑 时会尝试完成运行.但是该本次投入的参数与初始状态的拟合结果不可以再对Exp.xlsx进行更深的学习，请调整ODE files，删除PBPP_RESULT，后重启SEM IS PDP
      } 
      
      if(BREAK_ALL && FSL){
        break() #
      }
      if( ((bestPL2_GAP_VALUE < BestTRD) && !FSL) || RESET ){
        #这里防止重置时使用的启动变量
        GR_Trigger <-F
        RR_POWER <- 1
        TRUE_TO_FALSE <- FALSE
        RESET_RRO <- FALSE
        
        best_parameters <- list() #初始化
        new_initial_state <- list()
        
        
        PI <- c(parameters,as.list(initial_state))
        original_PI <- PI
        
        original_PI_VEC <- unlist(PI)
        best_PI <- list()
        TRUE_Best_PI <- PI
        
        TRUE_Best_Parameters <- parameters
        #TRUE_Best_Parameters_IS <- as.list(initial_state)
        
        
        
        
        
        MULT <- 1 
        
        
        
        bestPL2 <- data.frame()
        #bestPL2_IS <- data.frame()
        
        
        
        
        
        GAP2 <- data.frame()
        #GAP2_IS <- data.frame()
        bestPL2_GAP_VALUE <- 1
        #bestPL2_GAP_VALUE_IS <- 1
        TicVec <- vector()
        #TicVec_IS <- vector()
        last2_GAP <- "last2_GAP"
        #last2_GAP_IS <- "last2_GAP_IS"
        last2_RMD <- "last2_RMD"
        #last2_RMD_IS <- "last2_RMD_IS"
        E_vector <- vector()
        #E_vector_IS <- vector()
        POWER <- 1
        
        
        
        orientation_DF <- as.data.frame(t(data.frame(a = 1:length(original_PI),
                                                     A = TRUE)))
        orientation_DF <- orientation_DF[2,]
        colnames(orientation_DF) <- names(original_PI)
        
        n <- ncol(orientation_DF)
        
        # 生成与列数相同长度的随机向量，包含1和-1（各占约50%）
        random_values <- sample(c(1, -1), size = n, replace = TRUE)
        
        # 将数据框中的值替换为随机生成的1和-1
        orientation_DF[1, ] <- random_values
        
        #orientation_DF_IS <- as.data.frame(t(data.frame(a = 1:length(initial_state),
        #                                             A = TRUE)))
        #orientation_DF_IS <- orientation_DF_IS[2,]
        #colnames(orientation_DF_IS) <- names(initial_state)
        Result_UD <- NULL
        UPDOWN <- NULL
        NEXT_SOPA <- "NEXT_SOPA"
        
        #original_parameters_IS <- as.list(initial_state)
        #original_PI_VEC_IS <- unlist(original_parameters_IS)
        # Result_UD_IS <- NULL
        #UPDOWN_IS <- NULL
        #NEXT_SOPA_IS <- "NEXT_SOPA_IS"
        ERROR_VEC <- vector()
        #ERROR_VEC_IS <- vector()
        INDEX_VEC <- vector()
        
        orientation_DF_Last <- NULL
        #orientation_DF_Last_IS <- NULL
        orientation_DF_Last_STA <- TRUE
        #orientation_DF_Last_IS_STA <- TRUE
        
        #  orientation_index_IS <- as.data.frame(t(data.frame(a = 1:length(initial_state),
        #                                                 A = -1)))
        # orientation_index_IS <- orientation_index_IS[2,]
        #colnames(orientation_index_IS) <- names(initial_state)
        
        
        orientation_index <- as.data.frame(t(data.frame(a = 1:length(PI),
                                                        A = -1)))
        orientation_index <- orientation_index[2,]
        colnames(orientation_index) <- names(PI)
        
        HH <- 1
        #HH_IS <- 1
        CHANGE_PP <- data.frame() #我们用于绘制参数数值变化情况的素材。
        CHANGE_IS <- data.frame() 
        VALUE_POINTS <- data.frame() #我们用于绘制预测值与测定值RGCCEV相对比变化情况的素材。
        #   initial_state[selected_var] <- user_value[rownames(user_value) == 0,2] #注意，测定值第零时刻的值即已知的初始状态。
        
        #注意，为了确保预测连续性，我们需要使用最近一次的预测数据。
        if(file.exists("PBPP_RESULT/new_parameters.xlsx") && file.exists("PBPP_RESULT/new_initial_state.xlsx")){
          Last_parameters <- openxlsx::read.xlsx("PBPP_RESULT/new_parameters.xlsx")
          Last_parameters <- as.list(Last_parameters)
          Last_initial_state <- openxlsx::read.xlsx("PBPP_RESULT/new_initial_state.xlsx")
          Last_initial_state <- unlist(Last_initial_state)
          #    Last_initial_state[selected_var] <- user_value[rownames(user_value) == 0,2] #注意，测定值第零时刻的值即已知的初始状态。
          Last_sol <- as.data.frame(ode(
            y = unlist(Last_initial_state),
            times = as.numeric(times),
            func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
            parms = as.list(Last_parameters),
            method = "vode"
          ))
        } else {
          Last_parameters <- parameters
          Last_initial_state <- initial_state
          #    Last_initial_state[selected_var] <- user_value[rownames(user_value) == 0,2] #注意，测定值第零时刻的值即已知的初始状态。
          Last_sol <- as.data.frame(ode(
            y = unlist(Last_initial_state),
            times = as.numeric(times),
            func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
            parms = Last_parameters,
            method = "vode"
          ))
        }
        
        Last_PI <- c(Last_parameters,as.list(Last_initial_state))
        
        #BestTRD <- 0.05
        ORIG_UD <- 1e+14
        PARA_LIST <- list()
        IS_LIST <- list()
        SOLT_LIST <- list()
        MULT_VEC <- vector()
        #ERROR_VEC_II_IS <- vector()
        FSL <- FALSE
        
        ALL_EV <- vector()
        #ALL_EV_IS <- vector()
        ALL_D <- FALSE
        #ALL_D_IS <- FALSE
        RR_TicVec <- FALSE
        #RR_TicVec_IS <- FALSE
        RR_OI <- 1
        #RR_OI_IS <- 1
        RR_EM <- FALSE
        #RR_EM_IS <- FALSE
        RR_TRI <- FALSE
        #RR_TRI_IS <- FALSE
        
        OrienPP <- data.frame()
        OrienIS <- data.frame()
        RESET <- FALSE
        
        BREAK_ALL <- FALSE
        PP_ORIG_U_D <- as.data.frame(PI)
        PP_ORIG_U <- PP_ORIG_U_D * ORIG_UD
        PP_ORIG_D <- PP_ORIG_U_D / ORIG_UD
        
        orientation_DF_BACK <- data.frame(matrix(-1, nrow = 1, ncol = ncol(orientation_DF)))
        colnames(orientation_DF_BACK) <- colnames(orientation_DF)
        #orientation_DF_BACK_IS <- data.frame(matrix(-1, nrow = 1, ncol = ncol(orientation_DF_IS)))
        #colnames(orientation_DF_BACK_IS) <- colnames(orientation_DF_IS)
        ORIG_UUDD <- data.frame(matrix(FALSE, nrow = 1, ncol = ncol(orientation_DF)))
        colnames(ORIG_UUDD) <- colnames(orientation_DF)
        ORIG_UUDD <- unlist(ORIG_UUDD)
        #ORIG_UUDD_IS <- data.frame(matrix(FALSE, nrow = 1, ncol = ncol(orientation_DF_IS)))
        #colnames(ORIG_UUDD_IS) <- colnames(orientation_DF_IS)
        #ORIG_UUDD_IS <- unlist(ORIG_UUDD_IS)
        RTV_ST <- FALSE
        #RTV_ST_IS <- FALSE
        NEXT_VEC <- vector()
        #NEXT_VEC_IS <- vector()
        RR_Ori_STA <- 1 #注意，这一个放在总迭代循环开始前
        RR_Orien <- as.data.frame(PI)
        RR_Orien <- rbind(RR_Orien,RR_Orien)
        
        RR_Orien[1,] <- 1
        RR_Orien[2,] <- 0
        
        PIV_df <- data.frame()
        
        #RR_Ori_STA_IS <- 1 #注意，这一个放在总迭代循环开始前
        #RR_Orien_IS <- as.data.frame(as.list(initial_state))
        #RR_Orien_IS[] <- 1
        RRTFO <- FALSE
        #RRTFO_IS <- FALSE
        
        RMD_Reco <- 1
        RMD_Reco2 <- 2
        #RMD_Reco_IS <- 1
        #RMD_Reco2_IS <- 2
        
        #设置RMD_GAP值存储器
        RMD_GAP_BOXER <- data.frame()
        BestTRD <- 0.01
        GR_Trigger <-F
        
        
      }
      
      
      
      
      
      
      
      reset_orientation_weights(DeBugMode = TRUE)
      
      #user_value <- Exp_DF
      user_value_smooth <- user_value
      
      # 改进的突变点检测（使用更灵敏的方法）
      diff_vals <- c(0, diff(user_value_smooth[,2]))  # 计算一阶差分
      # 使用中位数绝对偏差替代标准差，更稳健地处理异常值
      mad_val <- mad(diff_vals, constant = 1)
      threshold <- 3 * mad_val  # 调整阈值使其更灵敏
      
      # 识别突变点并添加前后边界
      change_points <- which(abs(diff_vals) > threshold)
      
      # 为每个突变点创建一个"保护区域"，避免过度平滑
      if (length(change_points) > 0) {
        smoothed_vals <- numeric(nrow(user_value_smooth))
        
        # 确定所有需要特殊处理的区域
        special_regions <- unique(unlist(lapply(change_points, function(cp) {
          max(1, cp - 2):min(nrow(user_value_smooth), cp + 2)
        })))
        
        # 先对非突变区域进行常规平滑
        non_special <- setdiff(1:nrow(user_value_smooth), special_regions)
        if (length(non_special) > 0) {
          lowess_non_special <- lowess(user_value_smooth$time_index[non_special],
                                       user_value_smooth[non_special, 2],
                                       f = 0.1)  # 常规区域使用正常平滑参数
          smoothed_vals[non_special] <- lowess_non_special$y
        }
        
        # 单独处理每个突变点及其附近区域，保留突变特征
        for (cp in change_points) {
          # 定义突变点周围的小区域
          start_idx <- max(1, cp - 2)
          end_idx <- min(nrow(user_value_smooth), cp + 2)
          
          # 在突变点附近使用极小的平滑参数，几乎不进行平滑
          # 保留原始数据的突变特征
          lowess_special <- lowess(user_value_smooth$time_index[start_idx:end_idx],
                                   user_value_smooth[start_idx:end_idx, 2],
                                   f = 0.01)  # 非常小的平滑参数
          
          smoothed_vals[start_idx:end_idx] <- lowess_special$y
        }
        
        # 确保突变点处的值与原始数据一致，完全保留突变
        smoothed_vals[change_points] <- user_value_smooth[change_points, 2]
        
        user_value[, 2] <- as.numeric(smoothed_vals)
      } else {
        # 如果没有检测到突变点，使用原始方法
        lowess_result <- lowess(user_value_smooth$time_index, user_value_smooth[,2], f = 0.1)
        user_value[, 2] <- as.numeric(lowess_result$y)
      }
      
      
      
      
      # 可视化对比
      plot(user_value_smooth[,1], user_value_smooth[,2], col = "gray", 
           main = "Improved lowess smoothing (preserving mutation features)")
      lines(user_value[,1], user_value[,2], col = "purple", lwd = 2)
      points(user_value_smooth$time_index[change_points], 
             user_value_smooth[change_points, 2], 
             col = "red", pch = 16, cex = 1.2)  # Mark mutation points
      legend("topright", legend = c("Original data", "Smoothed", "Mutation points"), 
             col = c("gray", "purple", "red"), lty = c(NA, 1, NA), 
             pch = c(1, NA, 16), cex = 0.8)      
      prev_value <- PIV_df$last_RMD[nrow(PIV_df)]  # 初始值
      OriSol <- as.data.frame(ode(
        y = unlist(initial_state),
        times = as.numeric(times),
        func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
        parms = parameters,
        method = "vode"
      ))
      FSL <- FALSE
      MAX_INDEX_Breaker <- FALSE
      #此处，依据模型参数与初始状态相互绑定的关系，我们设置装载优化模型参数和优化初始状态两个双循环的大循环，以此实现“模型参数-初始状态”循环互优化。
      while(!( (bestPL2_GAP_VALUE < BestTRD) && FSL)){
        if(FSL && MAX_INDEX_Breaker){
          break()
        }
        
        parameters <- TRUE_Best_Parameters
        #initial_state[selected_var] <- user_value[rownames(user_value) == 0,selected_var]
        
        
        
        
        
        FS <- as.data.frame(ode(
          y = unlist(initial_state),
          times = times,
          func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
          parms = parameters,
          method = "vode"
        ))
        FSL <- !any(is.na(FS)) && length(SOLT_LIST) > 0
        Final_parameters <- parameters 
        Final_initial_state <- unlist(initial_state)
        if(( (bestPL2_GAP_VALUE < BestTRD) && FSL) || (ALL_D && ALL_D_IS && FSL)){
          break()#SEM IS PDP的每一次运行会尝试纠正错误直到总绝对误差比例尽可能降低。到显示ℹ️⚠➡️🛑 时会尝试完成运行.但是该本次投入的参数与初始状态的拟合结果不可以再对Exp.xlsx进行更深的学习，请调整ODE files，删除PBPP_RESULT，后重启SEM IS PDP
        } 
        
        if(BREAK_ALL && FSL){
          break() #
        }
        if( ((bestPL2_GAP_VALUE < BestTRD) && !FSL) || RESET ){
          prev_rate <- 0  # 初始速率设为0
          INDEX <- 1
          RR_TicVec_IIDOCK <- FALSE
          
          # 确保加载必要的包
          if (!require("deSolve")) {
            install.packages("deSolve")
            library(deSolve)
          }
          library(memoise)
          #forget(make_gradient_matrix)
          # 初始化图形设备（只创建一个窗口）
          init_plot_device <- function() {
            # Check if there are existing devices and close them
            if (length(dev.list()) > 0) {
              dev.off(dev.list()[1])
            }
            
            # Create a single graphics window based on the operating system
            if (Sys.info()["sysname"] == "Windows") {
              windows(title = "Dynamically Updated Plot")  # Windows system
            } else if (Sys.info()["sysname"] == "Darwin") {
              quartz(title = "Dynamically Updated Plot")   # macOS system
            } else {
              X11(title = "Dynamically Updated Plot")      # Linux system
            }
          }
          
          # 初始化设备（只需要运行一次）
          # 改进的绘图函数 - 在原图基础上叠加user_value[,2]
          plot_view_FUNC <- function(){
            # Check if necessary variables exist
            if (!exists("selected_var")) {
              stop("Variable 'selected_var' is not defined. Please set the variable to plot first.")
            }
            if (!exists("PIV_df")) {
              stop("Data frame 'PIV_df' not found")
            }
            if (!exists("TBPP_CUBE_model")) {
              stop("Model function 'TBPP_CUBE_model' is not defined")
            }
            if (!exists("user_value")) {
              stop("Data 'user_value' not found")
            }
            # Check if user_value has at least two columns
            if (ncol(user_value) < 2) {
              stop("user_value needs to contain at least two columns of data")
            }
            
            # Get parameters and state
            parameters <- as.list(PIV_df[nrow(PIV_df), 1:length(parameters)])
            state <- unlist(PIV_df[nrow(PIV_df), (length(parameters)+1):(ncol(PIV_df)-2)])
            
            # Define time points
            times <- seq(0, 48, by = 0.1)
            
            # Solve ODE
            solution <- ode(
              y = state,
              times = times,
              func = TBPP_CUBE_model, 
              parms = parameters, 
              method = "vode"
            )
            
            # Convert to data frame
            solution_df <- as.data.frame(solution)
            
            # Check if selected_var exists in results
            if (!selected_var %in% colnames(solution_df)) {
              stop(paste("Variable", selected_var, "is not in the solution results"))
            }
            
            # Ensure using current device (same window)
            dev.set(dev.list()[1])
            
            # Clear current plot but keep window
            plot.new()
            
            # Plot original curve
            with(solution_df, {
              plot(time, get(selected_var), 
                   type = "l", 
                   lwd = 2,
                   col = "blue",
                   xlab = "Time",
                   ylab = "Value",
                   main = paste0("Dynamically Updated Plot: ", INDEX, "th Fitting Result"),
                   # Adjust y-axis range to fit both curves
                   ylim = c(0, max(c(get(selected_var), user_value[,2])) * 1.5))
              
              # Overlay user_value[,2] on the original plot
              lines(user_value[,1], user_value[,2],  # Assuming first column is time, second is value
                    type = "l", 
                    lwd = 2, 
                    col = "red")  # Use different color for distinction
              
              # Add grid
              grid()
              
              # Add legend to distinguish the two lines
              legend("topright", 
                     legend = c(selected_var, "user_value"),
                     col = c("blue", "red"),
                     lwd = 2)
            })
            
            # Refresh device to show updates
            dev.flush()
          }
          init_plot_device()
          PIII1 <- FALSE  #这个放置于循环开始之前
          
          
          PI_MOVE_Trigger <- FALSE  #这个放置于循环开始之前
          
          #另一方面，我们要确认优势区段的上限和下限。
          #显然，当上下漂移现象出现时，选取最新参数和第二最新参数即可，使用pmax()和pmin()确定它们各自是上限还是下限。
          #在确认了优势区段的范围后，先前基于优化前的参数而随机赋予波动幅度带来猜测缓慢现象便可解决。
          # 提示用户输入
          #而下一个随机行为，则是直接在优势区段里随机采样，并继续使用参数漂移偏好方法。
          #如此循环，不断缩小优势区段，即可高精度定位优质参数。
          #首先，将测定值开始时的数据纳入初始状态的对应区域
          #initial_state[selected_var] <- user_value[rownames(user_value) == 0,selected_var]
          RR_POWER <- 1
          
          best_parameters <- list() #初始化
          new_initial_state <- list()
          
          
          PI <- c(parameters,as.list(initial_state))
          original_PI <- PI
          
          original_PI_VEC <- unlist(PI)
          best_PI <- list()
          TRUE_Best_PI <- PI
          
          TRUE_Best_Parameters <- parameters
          #TRUE_Best_Parameters_IS <- as.list(initial_state)
          
          
          
          
          
          MULT <- 1 
          
          
          
          bestPL2 <- data.frame()
          #bestPL2_IS <- data.frame()
          
          
          
          
          
          GAP2 <- data.frame()
          #GAP2_IS <- data.frame()
          bestPL2_GAP_VALUE <- 1
          bestPL2_GAP_VALUE_IS <- 1
          TicVec <- vector()
          #TicVec_IS <- vector()
          last2_GAP <- "last2_GAP"
          #last2_GAP_IS <- "last2_GAP_IS"
          last2_RMD <- "last2_RMD"
          #last2_RMD_IS <- "last2_RMD_IS"
          E_vector <- vector()
          #E_vector_IS <- vector()
          POWER <- 1
          
          
          
          orientation_DF <- as.data.frame(t(data.frame(a = 1:length(original_PI),
                                                       A = TRUE)))
          orientation_DF <- orientation_DF[2,]
          colnames(orientation_DF) <- names(original_PI)
          n <- ncol(orientation_DF)
          
          # 生成与列数相同长度的随机向量，包含1和-1（各占约50%）
          random_values <- sample(c(1, -1), size = n, replace = TRUE)
          
          # 将数据框中的值替换为随机生成的1和-1
          orientation_DF[1, ] <- random_values
          
          
          #orientation_DF_IS <- as.data.frame(t(data.frame(a = 1:length(initial_state),
          #                                             A = TRUE)))
          #orientation_DF_IS <- orientation_DF_IS[2,]
          #colnames(orientation_DF_IS) <- names(initial_state)
          Result_UD <- NULL
          UPDOWN <- NULL
          NEXT_SOPA <- "NEXT_SOPA"
          
          #original_parameters_IS <- as.list(initial_state)
          #original_PI_VEC_IS <- unlist(original_parameters_IS)
          # Result_UD_IS <- NULL
          #UPDOWN_IS <- NULL
          #NEXT_SOPA_IS <- "NEXT_SOPA_IS"
          ERROR_VEC <- vector()
          #ERROR_VEC_IS <- vector()
          INDEX_VEC <- vector()
          
          orientation_DF_Last <- NULL
          #orientation_DF_Last_IS <- NULL
          orientation_DF_Last_STA <- TRUE
          #orientation_DF_Last_IS_STA <- TRUE
          
          #  orientation_index_IS <- as.data.frame(t(data.frame(a = 1:length(initial_state),
          #                                                 A = -1)))
          # orientation_index_IS <- orientation_index_IS[2,]
          #colnames(orientation_index_IS) <- names(initial_state)
          
          
          orientation_index <- as.data.frame(t(data.frame(a = 1:length(PI),
                                                          A = -1)))
          orientation_index <- orientation_index[2,]
          
          colnames(orientation_index) <- names(PI)
          
          HH <- 1
          #HH_IS <- 1
          CHANGE_PP <- data.frame() #我们用于绘制参数数值变化情况的素材。
          CHANGE_IS <- data.frame() 
          VALUE_POINTS <- data.frame() #我们用于绘制预测值与测定值RGCCEV相对比变化情况的素材。
          #   initial_state[selected_var] <- user_value[rownames(user_value) == 0,2] #注意，测定值第零时刻的值即已知的初始状态。
          
          #注意，为了确保预测连续性，我们需要使用最近一次的预测数据。
          if(file.exists("PBPP_RESULT/new_parameters.xlsx") && file.exists("PBPP_RESULT/new_initial_state.xlsx")){
            Last_parameters <- openxlsx::read.xlsx("PBPP_RESULT/new_parameters.xlsx")
            Last_parameters <- as.list(Last_parameters)
            Last_initial_state <- openxlsx::read.xlsx("PBPP_RESULT/new_initial_state.xlsx")
            Last_initial_state <- unlist(Last_initial_state)
            #Last_initial_state[selected_var] <- user_value[rownames(user_value) == 0,selected_var]
            
            #    Last_initial_state[selected_var] <- user_value[rownames(user_value) == 0,2] #注意，测定值第零时刻的值即已知的初始状态。
            Last_sol <- as.data.frame(ode(
              y = unlist(Last_initial_state),
              times = as.numeric(times),
              func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
              parms = as.list(Last_parameters),
              method = "vode"
            ))
          } else {
            Last_parameters <- parameters
            Last_initial_state <- initial_state
            #Last_initial_state[selected_var] <- user_value[rownames(user_value) == 0,selected_var]
            
            Last_sol <- as.data.frame(ode(
              y = unlist(Last_initial_state),
              times = as.numeric(times),
              func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
              parms = Last_parameters,
              method = "vode"
            ))
          }
          
          Last_PI <- c(Last_parameters,as.list(Last_initial_state))
          
          PI34 <- PI
          
          
          
          
          
          
          
          
          
          ORIG_UD <- 1e+14
          PARA_LIST <- list()
          IS_LIST <- list()
          SOLT_LIST <- list()
          MULT_VEC <- vector()
          #ERROR_VEC_II_IS <- vector()
          FSL <- FALSE
          
          ALL_EV <- vector()
          #ALL_EV_IS <- vector()
          ALL_D <- FALSE
          #ALL_D_IS <- FALSE
          RR_TicVec <- FALSE
          #RR_TicVec_IS <- FALSE
          RR_OI <- 1
          #RR_OI_IS <- 1
          RR_EM <- FALSE
          #RR_EM_IS <- FALSE
          RR_TRI <- FALSE
          #RR_TRI_IS <- FALSE
          
          OrienPP <- data.frame()
          OrienIS <- data.frame()
          RESET <- FALSE
          
          BREAK_ALL <- FALSE
          PP_ORIG_U_D <- as.data.frame(PI)
          PP_ORIG_U <- PP_ORIG_U_D * ORIG_UD
          PP_ORIG_D <- PP_ORIG_U_D / ORIG_UD
          
          orientation_DF_BACK <- data.frame(matrix(-1, nrow = 1, ncol = ncol(orientation_DF)))
          colnames(orientation_DF_BACK) <- colnames(orientation_DF)
          #orientation_DF_BACK_IS <- data.frame(matrix(-1, nrow = 1, ncol = ncol(orientation_DF_IS)))
          #colnames(orientation_DF_BACK_IS) <- colnames(orientation_DF_IS)
          ORIG_UUDD <- data.frame(matrix(FALSE, nrow = 1, ncol = ncol(orientation_DF)))
          colnames(ORIG_UUDD) <- colnames(orientation_DF)
          ORIG_UUDD <- unlist(ORIG_UUDD)
          #ORIG_UUDD_IS <- data.frame(matrix(FALSE, nrow = 1, ncol = ncol(orientation_DF_IS)))
          #colnames(ORIG_UUDD_IS) <- colnames(orientation_DF_IS)
          #ORIG_UUDD_IS <- unlist(ORIG_UUDD_IS)
          RTV_ST <- FALSE
          #RTV_ST_IS <- FALSE
          NEXT_VEC <- vector()
          #NEXT_VEC_IS <- vector()
          RR_Ori_STA <- 1 #注意，这一个放在总迭代循环开始前
          RR_Ori_STA <- 1 #注意，这一个放在总迭代循环开始前
          RR_Orien <- as.data.frame(PI)
          RR_Orien <- rbind(RR_Orien,RR_Orien)
          
          RR_Orien[1,] <- 1
          RR_Orien[2,] <- 0
          
          PIV_df <- data.frame()
          #RR_Ori_STA_IS <- 1 #注意，这一个放在总迭代循环开始前
          #RR_Orien_IS <- as.data.frame(as.list(initial_state))
          #RR_Orien_IS[] <- 1
          RRTFO <- FALSE
          #RRTFO_IS <- FALSE
          
          RMD_Reco <- 1
          RMD_Reco2 <- 2
          #RMD_Reco_IS <- 1
          #RMD_Reco2_IS <- 2
          GR_Trigger <-F
          #BestTRD <- 0.01
          
          
          TRUE_TO_FALSE <- FALSE
          RESET_RRO <- FALSE
          
          #设置RMD_GAP值存储器
          RMD_GAP_BOXER <- data.frame()
          
          
          
          parameters <- TRUE_Best_Parameters
          #initial_state[selected_var] <- user_value[rownames(user_value) == 0,selected_var]
          
          
          
          
          
          FS <- as.data.frame(ode(
            y = unlist(initial_state),
            times = times,
            func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
            parms = parameters,
            method = "vode"
          ))
          FSL <- !any(is.na(FS)) && length(SOLT_LIST) > 0
          Final_parameters <- parameters 
          Final_initial_state <- unlist(initial_state)
          if(( (bestPL2_GAP_VALUE < BestTRD) && FSL) || (ALL_D && ALL_D_IS && FSL)){
            break()#SEM IS PDP的每一次运行会尝试纠正错误直到总绝对误差比例尽可能降低。到显示ℹ️⚠➡️🛑 时会尝试完成运行.但是该本次投入的参数与初始状态的拟合结果不可以再对Exp.xlsx进行更深的学习，请调整ODE files，删除PBPP_RESULT，后重启SEM IS PDP
          } 
          
          if(BREAK_ALL && FSL){
            break() #
          }
          if( ((bestPL2_GAP_VALUE < BestTRD) && !FSL) || RESET ){
            #这里防止重置时使用的启动变量
            GR_Trigger <-F
            RR_POWER <- 1
            TRUE_TO_FALSE <- FALSE
            RESET_RRO <- FALSE
            
            best_parameters <- list() #初始化
            new_initial_state <- list()
            
            
            PI <- c(parameters,as.list(initial_state))
            original_PI <- PI
            
            original_PI_VEC <- unlist(PI)
            best_PI <- list()
            TRUE_Best_PI <- PI
            
            TRUE_Best_Parameters <- parameters
            #TRUE_Best_Parameters_IS <- as.list(initial_state)
            
            
            
            
            
            MULT <- 1 
            
            
            
            bestPL2 <- data.frame()
            #bestPL2_IS <- data.frame()
            
            
            
            
            
            GAP2 <- data.frame()
            #GAP2_IS <- data.frame()
            bestPL2_GAP_VALUE <- 1
            #bestPL2_GAP_VALUE_IS <- 1
            TicVec <- vector()
            #TicVec_IS <- vector()
            last2_GAP <- "last2_GAP"
            #last2_GAP_IS <- "last2_GAP_IS"
            last2_RMD <- "last2_RMD"
            #last2_RMD_IS <- "last2_RMD_IS"
            E_vector <- vector()
            #E_vector_IS <- vector()
            POWER <- 1
            
            
            
            orientation_DF <- as.data.frame(t(data.frame(a = 1:length(original_PI),
                                                         A = TRUE)))
            orientation_DF <- orientation_DF[2,]
            colnames(orientation_DF) <- names(original_PI)
            
            n <- ncol(orientation_DF)
            
            # 生成与列数相同长度的随机向量，包含1和-1（各占约50%）
            random_values <- sample(c(1, -1), size = n, replace = TRUE)
            
            # 将数据框中的值替换为随机生成的1和-1
            orientation_DF[1, ] <- random_values
            
            #orientation_DF_IS <- as.data.frame(t(data.frame(a = 1:length(initial_state),
            #                                             A = TRUE)))
            #orientation_DF_IS <- orientation_DF_IS[2,]
            #colnames(orientation_DF_IS) <- names(initial_state)
            Result_UD <- NULL
            UPDOWN <- NULL
            NEXT_SOPA <- "NEXT_SOPA"
            
            #original_parameters_IS <- as.list(initial_state)
            #original_PI_VEC_IS <- unlist(original_parameters_IS)
            # Result_UD_IS <- NULL
            #UPDOWN_IS <- NULL
            #NEXT_SOPA_IS <- "NEXT_SOPA_IS"
            ERROR_VEC <- vector()
            #ERROR_VEC_IS <- vector()
            INDEX_VEC <- vector()
            
            orientation_DF_Last <- NULL
            #orientation_DF_Last_IS <- NULL
            orientation_DF_Last_STA <- TRUE
            #orientation_DF_Last_IS_STA <- TRUE
            
            #  orientation_index_IS <- as.data.frame(t(data.frame(a = 1:length(initial_state),
            #                                                 A = -1)))
            # orientation_index_IS <- orientation_index_IS[2,]
            #colnames(orientation_index_IS) <- names(initial_state)
            
            
            orientation_index <- as.data.frame(t(data.frame(a = 1:length(PI),
                                                            A = -1)))
            orientation_index <- orientation_index[2,]
            colnames(orientation_index) <- names(PI)
            
            HH <- 1
            #HH_IS <- 1
            CHANGE_PP <- data.frame() #我们用于绘制参数数值变化情况的素材。
            CHANGE_IS <- data.frame() 
            VALUE_POINTS <- data.frame() #我们用于绘制预测值与测定值RGCCEV相对比变化情况的素材。
            #   initial_state[selected_var] <- user_value[rownames(user_value) == 0,2] #注意，测定值第零时刻的值即已知的初始状态。
            
            #注意，为了确保预测连续性，我们需要使用最近一次的预测数据。
            if(file.exists("PBPP_RESULT/new_parameters.xlsx") && file.exists("PBPP_RESULT/new_initial_state.xlsx")){
              Last_parameters <- openxlsx::read.xlsx("PBPP_RESULT/new_parameters.xlsx")
              Last_parameters <- as.list(Last_parameters)
              Last_initial_state <- openxlsx::read.xlsx("PBPP_RESULT/new_initial_state.xlsx")
              Last_initial_state <- unlist(Last_initial_state)
              #    Last_initial_state[selected_var] <- user_value[rownames(user_value) == 0,2] #注意，测定值第零时刻的值即已知的初始状态。
              Last_sol <- as.data.frame(ode(
                y = unlist(Last_initial_state),
                times = as.numeric(times),
                func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
                parms = as.list(Last_parameters),
                method = "vode"
              ))
            } else {
              Last_parameters <- parameters
              Last_initial_state <- initial_state
              #    Last_initial_state[selected_var] <- user_value[rownames(user_value) == 0,2] #注意，测定值第零时刻的值即已知的初始状态。
              Last_sol <- as.data.frame(ode(
                y = unlist(Last_initial_state),
                times = as.numeric(times),
                func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
                parms = Last_parameters,
                method = "vode"
              ))
            }
            
            Last_PI <- c(Last_parameters,as.list(Last_initial_state))
            
            #BestTRD <- 0.05
            ORIG_UD <- 1e+14
            PARA_LIST <- list()
            IS_LIST <- list()
            SOLT_LIST <- list()
            MULT_VEC <- vector()
            #ERROR_VEC_II_IS <- vector()
            FSL <- FALSE
            
            ALL_EV <- vector()
            #ALL_EV_IS <- vector()
            ALL_D <- FALSE
            #ALL_D_IS <- FALSE
            RR_TicVec <- FALSE
            #RR_TicVec_IS <- FALSE
            RR_OI <- 1
            #RR_OI_IS <- 1
            RR_EM <- FALSE
            #RR_EM_IS <- FALSE
            RR_TRI <- FALSE
            #RR_TRI_IS <- FALSE
            
            OrienPP <- data.frame()
            OrienIS <- data.frame()
            RESET <- FALSE
            
            BREAK_ALL <- FALSE
            PP_ORIG_U_D <- as.data.frame(PI)
            PP_ORIG_U <- PP_ORIG_U_D * ORIG_UD
            PP_ORIG_D <- PP_ORIG_U_D / ORIG_UD
            
            orientation_DF_BACK <- data.frame(matrix(-1, nrow = 1, ncol = ncol(orientation_DF)))
            colnames(orientation_DF_BACK) <- colnames(orientation_DF)
            #orientation_DF_BACK_IS <- data.frame(matrix(-1, nrow = 1, ncol = ncol(orientation_DF_IS)))
            #colnames(orientation_DF_BACK_IS) <- colnames(orientation_DF_IS)
            ORIG_UUDD <- data.frame(matrix(FALSE, nrow = 1, ncol = ncol(orientation_DF)))
            colnames(ORIG_UUDD) <- colnames(orientation_DF)
            ORIG_UUDD <- unlist(ORIG_UUDD)
            #ORIG_UUDD_IS <- data.frame(matrix(FALSE, nrow = 1, ncol = ncol(orientation_DF_IS)))
            #colnames(ORIG_UUDD_IS) <- colnames(orientation_DF_IS)
            #ORIG_UUDD_IS <- unlist(ORIG_UUDD_IS)
            RTV_ST <- FALSE
            #RTV_ST_IS <- FALSE
            NEXT_VEC <- vector()
            #NEXT_VEC_IS <- vector()
            RR_Ori_STA <- 1 #注意，这一个放在总迭代循环开始前
            RR_Orien <- as.data.frame(PI)
            RR_Orien <- rbind(RR_Orien,RR_Orien)
            
            RR_Orien[1,] <- 1
            RR_Orien[2,] <- 0
            
            PIV_df <- data.frame()
            
            #RR_Ori_STA_IS <- 1 #注意，这一个放在总迭代循环开始前
            #RR_Orien_IS <- as.data.frame(as.list(initial_state))
            #RR_Orien_IS[] <- 1
            RRTFO <- FALSE
            #RRTFO_IS <- FALSE
            
            RMD_Reco <- 1
            RMD_Reco2 <- 2
            #RMD_Reco_IS <- 1
            #RMD_Reco2_IS <- 2
            
            #设置RMD_GAP值存储器
            RMD_GAP_BOXER <- data.frame()
            #BestTRD <- 0.001
            GR_Trigger <-F
            
            
          }
          
          
          
          
          
          
          
          reset_orientation_weights(DeBugMode = TRUE)
          
          #user_value <- Exp_DF
          user_value_smooth <- user_value
          
          # 改进的突变点检测（使用更灵敏的方法）
          diff_vals <- c(0, diff(user_value_smooth[,2]))  # 计算一阶差分
          # 使用中位数绝对偏差替代标准差，更稳健地处理异常值
          mad_val <- mad(diff_vals, constant = 1)
          threshold <- 3 * mad_val  # 调整阈值使其更灵敏
          
          # 识别突变点并添加前后边界
          change_points <- which(abs(diff_vals) > threshold)
          
          # 为每个突变点创建一个"保护区域"，避免过度平滑
          if (length(change_points) > 0) {
            smoothed_vals <- numeric(nrow(user_value_smooth))
            
            # 确定所有需要特殊处理的区域
            special_regions <- unique(unlist(lapply(change_points, function(cp) {
              max(1, cp - 2):min(nrow(user_value_smooth), cp + 2)
            })))
            
            # 先对非突变区域进行常规平滑
            non_special <- setdiff(1:nrow(user_value_smooth), special_regions)
            if (length(non_special) > 0) {
              lowess_non_special <- lowess(user_value_smooth$time_index[non_special],
                                           user_value_smooth[non_special, 2],
                                           f = 0.1)  # 常规区域使用正常平滑参数
              smoothed_vals[non_special] <- lowess_non_special$y
            }
            
            # 单独处理每个突变点及其附近区域，保留突变特征
            for (cp in change_points) {
              # 定义突变点周围的小区域
              start_idx <- max(1, cp - 2)
              end_idx <- min(nrow(user_value_smooth), cp + 2)
              
              # 在突变点附近使用极小的平滑参数，几乎不进行平滑
              # 保留原始数据的突变特征
              lowess_special <- lowess(user_value_smooth$time_index[start_idx:end_idx],
                                       user_value_smooth[start_idx:end_idx, 2],
                                       f = 0.01)  # 非常小的平滑参数
              
              smoothed_vals[start_idx:end_idx] <- lowess_special$y
            }
            
            # 确保突变点处的值与原始数据一致，完全保留突变
            smoothed_vals[change_points] <- user_value_smooth[change_points, 2]
            
            user_value[, 2] <- as.numeric(smoothed_vals)
          } else {
            # 如果没有检测到突变点，使用原始方法
            lowess_result <- lowess(user_value_smooth$time_index, user_value_smooth[,2], f = 0.1)
            user_value[, 2] <- as.numeric(lowess_result$y)
          }
          
          
          
          
          # 可视化对比
          plot(user_value_smooth[,1], user_value_smooth[,2], col = "gray", 
               main = "Improved lowess smoothing (preserving mutation features)")
          lines(user_value[,1], user_value[,2], col = "purple", lwd = 2)
          points(user_value_smooth$time_index[change_points], 
                 user_value_smooth[change_points, 2], 
                 col = "red", pch = 16, cex = 1.2)  # Mark mutation points
          legend("topright", legend = c("Original data", "Smoothed", "Mutation points"), 
                 col = c("gray", "purple", "red"), lty = c(NA, 1, NA), 
                 pch = c(1, NA, 16), cex = 0.8)
          prev_value <- PIV_df$last_RMD[nrow(PIV_df)]  # 初始值
          OriSol <- as.data.frame(ode(
            y = unlist(initial_state),
            times = as.numeric(times),
            func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
            parms = parameters,
            method = "vode"
          ))
        }#####################################################################################################################
        
        while(!( ((bestPL2_GAP_VALUE < BestTRD) && FSL) || RESET )){
          CHANGE_IS <- rbind(CHANGE_IS, as.data.frame(as.list(initial_state))) 
          CHANGE_PP <- rbind(CHANGE_PP, as.data.frame(parameters)) #我们用于绘制参数数值变化情况的素材。
          VALUE_POINTS <- rbind(VALUE_POINTS, bestPL2_GAP_VALUE) #我们用于绘制预测值与测定值RGCCEV相对比变化情况的素材。
          OrienPP <- rbind(OrienPP,as.data.frame(orientation_index)) #用于绘制参数转向记录的素材。
          ERROR_VEC <- vector()
          INDEX_VEC <- c(INDEX_VEC,"INDEX_VEC")
          INDEX <- length(INDEX_VEC)
          candidate_PI <- list()  # 存储候选参数
          candidate_solutions <- list()   # 存储候选参数对应的解决方案
          candidate_info <- list()        # 存储候选参数的详细信息
          
          for (i in 1) {
            #我们使用分区搜索策略，为参数漂移算法划分2个域。
            multiplier <- runif(1, min = 0.5, max = 1.5)
            r1 <- list()
            r1$sol1 <- NA
            r1$sol2 <- NA
            ERROR_VEC <- vector()#重置错误累计。
            solPU <- NA
            solPD <- NA
            solPU1 <- NA
            solPD2 <- NA
            while((is.na(r1$sol1) || is.na(r1$sol2)) || length(solPU$time)-1 != 480 || length(solPD$time)-1 != 480 || length(solPU1$time)-1 != 480 || length(solPD2$time)-1 != 480){ #随机生成的参数存在不适配模型解的可能，此处需要有效参数。
              
              while(any(is.na(solPU)) || any(is.na(solPD)) || any(is.na(solPU1)) || any(is.na(solPD2)) || length(solPU$time)-1 != 480 || length(solPD$time)-1 != 480 || length(solPU1$time)-1 != 480 || length(solPD2$time)-1 != 480){
                PI <- c(parameters,as.list(initial_state))
                
                
                if(!FALSE){
                  #if(!is.null(orientation_DF)){
                  if(PIII1){
                    calculate_PI_Input <- list(
                      PI = as.list(PI),
                      original_PI_VEC = original_PI_VEC,
                      orientation_index = orientation_index,
                      Result_UD = Result_UD,
                      UPDOWN = UPDOWN,
                      MULT = MULT,
                      MULT_VEC = MULT_VEC,
                      POWER = POWER,
                      HH = HH,
                      RR_POWER = RR_POWER,
                      bestPL2_GAP_VALUE_IS = bestPL2_GAP_VALUE,
                      BestTRD = BestTRD,
                      MM_T_PP_F_IS = TRUE,
                      orientation_DF_BACK = orientation_DF_BACK,
                      ORIG_UUDD = ORIG_UUDD,
                      RR_Orien_IS = RR_Orien
                    )
                    # 调用优化函数（使用上一次迭代的最优结果作为输入）
                    # 3. 运行迭代（设置权重范围，开启调试）
                    # 3. 运行迭代（设置权重范围，开启调试）
                    current_result <- weighted_random_orientation_PI(
                      OriSol = OriSol,
                      orientation_DF = orientation_DF,
                      user_value = user_value,
                      last_PI = PI,
                      calculate_PI_Input = calculate_PI_Input,
                      parameters = parameters,
                      initial_state = initial_state,
                      times = times,
                      model_type = model_type,
                      selected_var = selected_var, # RMD计算变量
                      # 自定义权重范围（单元+组合一视同仁）
                      unit_weight_min = 0.05,
                      unit_weight_max = 80,
                      combo_weight_min = 0.05,
                      combo_weight_max = 80,
                      # 新参数：连续无进步轮数阈值和相似度阈值
                      max_no_progress_iter = 1,
                      similarity_threshold = (length(orientation_DF))/(length(orientation_DF)+1),
                      DeBugMode = FALSE
                    )
                    PI_C <- current_result$best_PI  # 替换为当前最优PI
                    orientation_DF <- current_result$best_orientation  # 替换为当前最优方向组合
                  } else {
                    PI_C <- PI
                  }
                  
                  result <- calculate_PI(PI = as.list(PI_C), original_PI_VEC = original_PI_VEC,orientation_DF = orientation_DF, orientation_index = orientation_index, Result_UD = Result_UD, UPDOWN = UPDOWN, MULT = MULT, MULT_VEC = MULT_VEC, POWER = POWER, HH = HH,RR_POWER = RR_POWER,bestPL2_GAP_VALUE_IS = bestPL2_GAP_VALUE, BestTRD = BestTRD, MM_T_PP_F_IS = TRUE, orientation_DF_BACK = orientation_DF_BACK, ORIG_UUDD = ORIG_UUDD, RR_Orien_IS = RR_Orien)
                  PI_UP <- as.data.frame(result$PI_UP)
                  PI_DOWN <- as.data.frame(result$PI_DOWN)
                } else {
                  RR_TicOri <- orientation_DF
                  RR_TicOri[] <- 0
                  RR_TicOri_UP <- RR_TicOri
                  RR_TicOri_DOWN <- RR_TicOri
                  RR_TicOri_UP[colnames(RR_TicOri) == selected_var] <- 1
                  RR_TicOri_DOWN[colnames(RR_TicOri) == selected_var] <- -1
                  
                  result_UP <- calculate_PI(PI = PI, original_PI_VEC = original_PI_VEC,orientation_DF = RR_TicOri_UP, orientation_index = orientation_index, Result_UD = Result_UD, UPDOWN = UPDOWN, MULT = MULT, MULT_VEC = MULT_VEC, POWER = POWER, HH = HH,RR_POWER = RR_POWER,bestPL2_GAP_VALUE_IS = bestPL2_GAP_VALUE, BestTRD = BestTRD, MM_T_PP_F_IS = TRUE, orientation_DF_BACK = orientation_DF_BACK, ORIG_UUDD = ORIG_UUDD, RR_Orien_IS = RR_Orien)
                  PI_UP <- as.data.frame(result_UP$PI_UP)
                  result_DOWN <- calculate_PI(PI = PI, original_PI_VEC = original_PI_VEC,orientation_DF = RR_TicOri_DOWN, orientation_index = orientation_index, Result_UD = Result_UD, UPDOWN = UPDOWN, MULT = MULT, MULT_VEC = MULT_VEC, POWER = POWER, HH = HH,RR_POWER = RR_POWER,bestPL2_GAP_VALUE_IS = bestPL2_GAP_VALUE, BestTRD = BestTRD, MM_T_PP_F_IS = TRUE, orientation_DF_BACK = orientation_DF_BACK, ORIG_UUDD = ORIG_UUDD, RR_Orien_IS = RR_Orien)
                  PI_DOWN <- as.data.frame(result_DOWN$PI_DOWN)
                  RR_TicVec_IIDOCK <- TRUE
                }
                Result_UD <- NULL
                if(RR_TicVec_IIDOCK){
                  #PI_UP[selected_var] <- user_value[rownames(user_value) == 0,selected_var]
                  #PI_DOWN[selected_var] <- user_value[rownames(user_value) == 0,selected_var]
                  RR_TicVec_IIDOCK <- FALSE
                  RR_TicVec <- FALSE
                }
                parameters_UP <- as.list(PI_UP[,1:length(parameters)])
                parameters_DOWN <- as.list(PI_DOWN[,1:length(parameters)])
                initial_state_UP <- unlist(PI_UP[,(ncol(PI_UP) - length(initial_state) + 1):ncol(PI_UP)])
                initial_state_DOWN <- unlist(PI_DOWN[,(ncol(PI_DOWN) - length(initial_state) + 1):ncol(PI_DOWN)])
                
                
                
                
                
                solPU <- as.data.frame(ode(
                  y = unlist(initial_state_UP),
                  times = as.numeric(times),
                  func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
                  parms = parameters_UP,
                  method = "vode"
                ))
                solPD <- as.data.frame(ode(
                  y = unlist(initial_state_DOWN),
                  times = as.numeric(times),
                  func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
                  parms = parameters_DOWN,
                  method = "vode"
                ))
                solPU1 <- solPU
                solPD2 <- solPD
                PI_UP <- as.list(PI_UP)
                PI_DOWN <- as.list(PI_DOWN)
                
                if(any(is.na(solPU)) || any(is.na(solPD)) || any(is.na(solPU1)) || any(is.na(solPD2)) || length(solPU$time)-1 != 480 || length(solPD$time)-1 != 480 || length(solPU1$time)-1 != 480 || length(solPD2$time)-1 != 480){
                  orientation_DF <- orientation_DF * -1
                  cat("\rℹ️🔍🔁🔜 。。")
                }
              }
              r1 <- gap_at(sol1 = solPU, sol2 = solPD, sol0 = OriSol,
                           p1 = PI_UP, p2 = PI_DOWN,
                           var = selected_var, 
                           value = user_value)
              
              if((is.na(r1$sol1) || is.na(r1$sol2)) || length(solPU$time)-1 != 480 || length(solPD$time)-1 != 480 || length(solPU1$time)-1 != 480 || length(solPD2$time)-1 != 480){
                cat("\rℹ️🔍🔁🔜 。。") #此处表示发现异常参数。
                #注意，因为参数具有一定的随机分布性质，所以会有无法生成完整solution的参数。我们需要记忆这些参数的特征。
                #但是，“上一次”的参数必然是可运行的。所以，我们只需要获取异常参数与上一次参数之间的相对偏移方向。
                #如此，就可知晓需获得正常参数，上一步的参数应当往哪里偏移。
                # print("error")
                #首先，将上一步的最优质参数与异常参数作比较。
                ParaIS_DF <- as.data.frame(TRUE_Best_PI)
                SUMP <- sum(ParaIS_DF)
                cat(SUMP,"SUMP")#我们发现参数幅度异常波动会触发错误。
                #vode方法得到的异常数据框含有NA，我们检测NA即可发现异常参数。先假设参数均正常，则有：
                BAD_ParaIS_DFUU <- as.data.frame(PI_UP)
                BAD_ParaIS_DFDD <- as.data.frame(PI_DOWN)
                
                ParaIS_DF_DIRE <- BAD_ParaIS_DFUU < BAD_ParaIS_DFDD
                BAD_ParaIS_DF <- ParaIS_DF
                if(any(is.na(solPU))){
                  BAD_ParaIS_DF <- as.data.frame(PI_UP)
                  ParaIS_DF_DIRE <- BAD_ParaIS_DF > ParaIS_DF
                  
                }
                if(any(is.na(solPD))){
                  BAD_ParaIS_DF <- as.data.frame(PI_DOWN)
                  ParaIS_DF_DIRE <- BAD_ParaIS_DF > ParaIS_DF
                  
                }
                if(any(is.na(solPD)) && any(is.na(solPU)) && any(is.na(solPU1)) && any(is.na(solPD2))){
                  BAD_ParaIS_DF_U <- as.data.frame(PI_UP)
                  BAD_ParaIS_DF_D <- as.data.frame(PI_DOWN)
                  ParaIS_DF_DIRE_U <- BAD_ParaIS_DF_U > ParaIS_DF
                  ParaIS_DF_DIRE_D <- BAD_ParaIS_DF_D > ParaIS_DF
                  ParaIS_DF_DIRE <- ParaIS_DF_DIRE_U & ParaIS_DF_DIRE_D
                }
                ERROR_VEC <- c(ERROR_VEC, "ERROR_VEC")#重置错误累计。
                ERROR <- length(ERROR_VEC)
                #注意，为了防止极端情况————orientation_DF的所有方向相同，我们使用POWER来打乱它，以此辅助优势区段的搜索力度。
                SC_POWER <- 1 / (1 + exp(-POWER))
                
                # 每个元素被反向的概率 = scaled_prob
                flip_prob_matrix <- matrix(
                  runif(n = nrow(orientation_DF) * ncol(orientation_DF)),  # 生成0~1的随机数
                  nrow = nrow(orientation_DF),
                  ncol = ncol(orientation_DF)
                )
                
                # 3. 随机反向逻辑值：当随机概率 < scaled_prob时，反转该元素
                flipped_df <- orientation_DF
                flipped_df[flip_prob_matrix < SC_POWER] <- !orientation_DF[flip_prob_matrix < SC_POWER]
                
                BAD_DIRE <- ParaIS_DF_DIRE != flipped_df # 其中为TRUE的项目，是跑偏了的参数。
                BAD_DIRE[] <- lapply(BAD_DIRE, function(col) {
                  2 * as.numeric(col) - 1
                })
                G_DIRE <- as.data.frame(t(as.data.frame(-1 * as.numeric(BAD_DIRE)))) #现在正为偏好，负为厌恶。
                colnames(G_DIRE) <- names(ParaIS_DF)
                rownames(G_DIRE) <- 1 #获取了G_DIRE。
                #紧接着，我们便对照G_DIRE的内容，重新修正orientation_DF.
                #显然，orientation_DF中看似是参数所喜爱的偏向，实则与模型不符。
                #那么，观察不同的元素，以生成的FALSE化为-1，再用乘法改变orientation_DF的方向。
                VA_DI <- orientation_DF == G_DIRE
                VA_DI[] <- lapply(VA_DI, function(col) {
                  2 * as.numeric(col) - 1
                })
                orientation_DF <- VA_DI * orientation_DF
                ParaIS <- TRUE_Best_PI
                PI <- format_list_II(TRUE_Best_PI)#以平均值覆盖异常值
                ParaIS <- format_list_II(TRUE_Best_PI)#以平均值覆盖异常值
                TRUE_Best_PI <- format_list_II(TRUE_Best_PI)#以平均值覆盖异常值
                #现在，orientation_DF便被修正了，再经代入calculate_parameters()即可。
                #然而，我们设置的参数漂移回避系统，仅仅是为了防止运算因参数奇异而崩溃。
                #所以，我们设计的拓展搜索方法，可用来解决优势区段越小越难搜索的问题，即结合POWER和BestTRD对高精度区域的调控方案，具体见calculate_parameters的调控项。
                if(ERROR > 5){
                  RESET <- TRUE
                  break()
                }
              }         
            }
            if(RESET){
              break()
            }
            if(r1$b1 < r1$b2){
              current_ParaIS <- PI_UP
              current_sol <- solPU
              current_gap <- r1$sol1
            } else {
              current_ParaIS <- PI_DOWN
              current_sol <- solPD
              current_gap <- r1$sol2
            }
            
            candidate_PI[[i]] <- current_ParaIS
            candidate_solutions[[i]] <- current_sol
            candidate_info[[i]] <- list(
              iteration = i,
              multiplier = multiplier,
              gap = current_gap
            )
          }
          ERROR_VEC <- vector()
          if(RESET){
            break()
          }
          
          RMD_results <- numeric(length(candidate_solutions))
          if(bestPL2_GAP_VALUE <= BestTRD){
            cat("\rℹ️ ......Search count: ", INDEX, " Current Relative Gap of Comprehensive Curve Evaluation Value (RGCCEV) between predicted values of test model parameters and measured values: ", 
                sprintf("%.14f", bestPL2_GAP_VALUE), "..")
            break()
          }
          
          
          for (i in 1:length(candidate_solutions)) {
            RMD <- calc_RMD(sol1 = candidate_solutions[[i]], sol2 = user_value, sol0 = OriSol, var = selected_var)
            RMD_results[i] <- RMD$RMD
            candidate_info[[i]]$RMD <- RMD$RMD
          }
          
          best_index <- which.min(unique(RMD_results))
          best_PI <- candidate_PI[[best_index]]
          best_info <- candidate_info[best_index]
          best_info1 <- best_info[[1]]
          best_gap <- best_info1$gap
          
          PI <- best_PI
          best_PI_PER1 <- as.data.frame(best_PI)
          best_PI_PER2 <- as.data.frame(best_gap)
          best_PI_PER3 <- as.data.frame(best_info1$RMD)
          colnames(best_PI_PER3) <- "best_RMD"
          
          best_PI_PER <- cbind(best_PI_PER1,best_PI_PER2,best_PI_PER3)
          # 提取列名和对应的值
          col_names <- colnames(best_PI_PER)
          values <- as.numeric(best_PI_PER[1, ])
          
          # 创建数据框以便分组操作
          temp_df <- data.frame(
            name = col_names,
            value = values,
            stringsAsFactors = FALSE
          )
          
          # 按列名分组，每组只保留值最小的行
          unique_df <- temp_df %>%
            group_by(name) %>%
            filter(value == min(value)) %>%
            distinct(name, .keep_all = TRUE)  # 如果有多个相同最小值，只保留第一个
          
          # 构建清洗后的新数据框
          best_PI_PER <- data.frame(t(unique_df$value))
          colnames(best_PI_PER) <- unique_df$name
          
          bestPL2 <- unique(rbind(bestPL2,best_PI_PER))
          
          bestPL2 <- unique(bestPL2)
          ##if(RMD_Reco <= RMD_Reco2){
          if(GR_Trigger){
            bestPL2_RMD <- min(unique(bestPL2$best_RMD))
            bestPL2_GAP <- min(unique(bestPL2$best_gap))
            bestPL2_GAP <- bestPL2_GAP[1]
            bestPL2ROW <- unique(bestPL2[bestPL2_GAP == bestPL2$best_gap,])
            GAP_results <- bestPL2$best_gap
            sorted_indices <- order(GAP_results)
          } else {
            bestPL2_RMD <- min(unique(bestPL2$best_RMD))
            bestPL2_RMD <- bestPL2_RMD[1]
            bestPL2_GAP <- unique(bestPL2[bestPL2$best_RMD == bestPL2_RMD,ncol(bestPL2)-1])
            bestPL2_GAP <- bestPL2_GAP[1]
            bestPL2ROW <- unique(bestPL2[bestPL2_RMD == bestPL2$best_RMD,])
            RMD_results <- bestPL2$best_RMD
            sorted_indices <- order(RMD_results)
          }
          if(length(sorted_indices) == 1){
            second_last_best_index <- 1
          } else {
            second_last_best_index <- sorted_indices[2]
          }
          SecbestPL2ROW <- bestPL2[second_last_best_index,]
          
          TRUE_Best_PI <- as.list(bestPL2ROW[,1:(ncol(bestPL2ROW)-2)])
          TRUE_Best_PI <- clean_char_list(TRUE_Best_PI)
          TRUE_Best_PI <- handle_precise_numbers(TRUE_Best_PI)
          TRUE_Best_PI <- convert_char_to_numeric(TRUE_Best_PI)
          
          TRUE_Best_PI_DF <- as.data.frame(TRUE_Best_PI)
          TRUE_SECOND_Best_PI <- as.list(SecbestPL2ROW[,1:(ncol(SecbestPL2ROW)-2)])
          TRUE_SECOND_Best_PI_DF <- as.data.frame(TRUE_SECOND_Best_PI)
          if(any(is.na(TRUE_SECOND_Best_PI_DF))){
            TRUE_SECOND_Best_PI_DF <- TRUE_Best_PI_DF
          }
          #GAP用于显示误差差距，但系统学习曲线特征必须使用RMD
          last_GAP <- bestPL2[nrow(bestPL2),ncol(bestPL2)-1]
          last_GAP_VALUE <- last_GAP/(sum(user_value[,2]))
          last_RMD <- bestPL2[nrow(bestPL2),ncol(bestPL2)]
          last_PI <- bestPL2[nrow(bestPL2),(1:(ncol(bestPL2)-2))]
          if(nrow(bestPL2) == 1){
            # 为last_PI数据框的每个数值添加0.1强度的噪声，保持原符号不变
            last2_PI <- last_PI * (1 + 0.1 * (runif(ncol(last_PI)) * 2 - 1))
          } else {
            last2_PI <- bestPL2[nrow(bestPL2)-1,(1:(ncol(bestPL2)-2))]
          }
          
          Breaker <- FALSE
          #orientation_DF_AAA <- orientation_DF
          
          
          
          
          if(nrow(TRUE_SECOND_Best_PI_DF) != nrow(TRUE_Best_PI_DF)){
            Breaker <- TRUE #此处为达到机器运算制约时，差异值再也不能精细划分，数据框的行数会异常，此时不再探索。
          } else {
            #if(RMD_Reco <= RMD_Reco2){
            if(GR_Trigger){
              if(NEXT_SOPA > last_GAP && NEXT_SOPA != "NEXT_SOPA" && last2_GAP != "last2_GAP"){
                print("1")#表示可发现新最小差异
                PIII1 <- FALSE
                #bestPL2 <- data.frame()
                #bestPL2 <- unique(rbind(bestPL2,best_PI_PER))
                #bestPL2 <- rbind(bestPL2,best_PI_PER)
                
                #reset_orientation_weights(DeBugMode = FALSE)
                orientation_DF <- as.data.frame(TRUE_SECOND_Best_PI_DF < TRUE_Best_PI_DF)
                orientation_DF[] <- lapply(orientation_DF, function(col) {
                  2 * as.numeric(col) - 1
                })
                #if(!is.null(Result_UD)){
                UPDOWN <- list(
                  Para_UP_DF_O = Result_UD$Para_UP_DF,
                  Para_DOWN_DF_O = Result_UD$Para_DOWN_DF
                )
                #}
                HH <- 1 #探索f方向调整重置
                MULT_VEC <- c(MULT_VEC,"MULT_VEC")
                MULT <- length(MULT_VEC) #催化幅度累计
                if(RR_EM){
                  cat("\rℹ️🔄➡️✅")
                  RR_TRI <- TRUE #彻底激活方向探查
                  RR_EM <- FALSE
                }
                NEXT_VEC <- c(NEXT_VEC,"NEXT_VEC")
                NEXT_VEC_TF <- length(NEXT_VEC)
                #              if(NEXT_VEC_TF > 3){#初始状态接力探索
                #                NEXT_VEC <- vector()
                #                break()
                #              }
                if(RR_TicVec){
                  RR_EM <- TRUE
                  cat("\rℹ️↕️➡️🔄")
                  #orientation_DF <- RR_Orien
                }
                RR_TicVec <- FALSE           
                
              } else {
                UPDOWN <- NULL 
                print("2")#表示未发现新最小差异
                PIII1 <- TRUE
                MULT_VEC <- vector() # 催化幅度重置
                #RR_TicVec触发器建构如下：当多次触发高频优势区段检测时，此时缩小漂移尺度为探索方法将成为辅助方法，调控在精微尺度下的漂移方向则是主要方法。
                if(RR_TicVec){
                  RR_EM <- TRUE
                  cat("\rℹ️↕️➡️🔄")
                }
                # if(last2_RMD < last_RMD){
                if(last2_GAP < last_GAP){
                  print("4")#表示确认了向着参数漂移偏好的反方向作为下一次参数漂移的方向
                  orientation_DF <- as.data.frame(TRUE_SECOND_Best_PI_DF > TRUE_Best_PI_DF)
                  
                  orientation_DF[] <- lapply(orientation_DF, function(col) {
                    2 * as.numeric(col) - 1
                  })
                  
                  TicVec <- c(TicVec,"4")
                } else {
                  print("3")#表示确认了向着参数漂移偏好的正方向作为下一次参数漂移的方向
                  orientation_DF <- as.data.frame(TRUE_SECOND_Best_PI_DF <= TRUE_Best_PI_DF)
                  
                  orientation_DF[] <- lapply(orientation_DF, function(col) {
                    2 * as.numeric(col) - 1
                  })
                  # 调用优化函数（使用上一次迭代的最优结果作为输入）
                  TicVec <- c(TicVec,"3")
                }
              }
            } else {
              if(NEXT_SOPA > last_RMD && NEXT_SOPA != "NEXT_SOPA" && last2_RMD != "last2_RMD"){
                print("1")#表示可发现新最小差异
                PIII1 <- FALSE
                #bestPL2 <- data.frame()
                #bestPL2 <- unique(rbind(bestPL2,best_PI_PER))
                #bestPL2 <- rbind(bestPL2,best_PI_PER)
                
                #reset_orientation_weights(DeBugMode = FALSE)
                orientation_DF <- as.data.frame(TRUE_SECOND_Best_PI_DF < TRUE_Best_PI_DF)
                orientation_DF[] <- lapply(orientation_DF, function(col) {
                  2 * as.numeric(col) - 1
                })
                
                
                
                
                #if(!is.null(Result_UD)){
                UPDOWN <- list(
                  Para_UP_DF_O = Result_UD$Para_UP_DF,
                  Para_DOWN_DF_O = Result_UD$Para_DOWN_DF
                )
                #}
                HH <- 1 #探索f方向调整重置
                MULT_VEC <- c(MULT_VEC,"MULT_VEC")
                MULT <- length(MULT_VEC) #催化幅度累计
                if(RR_EM){
                  cat("\rℹ️🔄➡️✅")
                  RR_TRI <- TRUE #彻底激活方向探查
                  RR_EM <- FALSE
                }
                NEXT_VEC <- c(NEXT_VEC,"NEXT_VEC")
                NEXT_VEC_TF <- length(NEXT_VEC)
                #              if(NEXT_VEC_TF > 3){#初始状态接力探索
                #                NEXT_VEC <- vector()
                #                break()
                #              }
                RR_TicVec <- FALSE           
              } else {
                UPDOWN <- NULL 
                print("2")#表示未发现新最小差异
                PIII1 <- TRUE
                MULT_VEC <- vector() # 催化幅度重置
                #RR_TicVec触发器建构如下：当多次触发高频优势区段检测时，此时缩小漂移尺度为探索方法将成为辅助方法，调控在精微尺度下的漂移方向则是主要方法。
                if(RR_TicVec){
                  RR_EM <- TRUE
                  cat("\rℹ️↕️➡️🔄")
                  #RR_RES <- RR_OrienChange(RR_Orien,RR_Ori_STA,last_RMD,NEXT_SOPA,RRTFO,TRUE_TO_FALSE,RESET_RRO)
                  #RR_Orien <- RR_RES$RR_Orien
                  #RR_Ori_STA <- RR_RES$RR_Ori_STA
                  #RRTFO <- RR_RES$RRTFO
                  #TRUE_TO_FALSE <- RR_RES$TRUE_TO_FALSE
                  #RESET_RRO <- RR_RES$RESET_RRO
                  #print(RR_Ori_STA)
                  #orientation_DF <- RR_Orien
                }
                if(last2_RMD < last_RMD){
                  print("4")#表示确认了向着参数漂移偏好的反方向作为下一次参数漂移的方向
                  orientation_DF <- as.data.frame(TRUE_SECOND_Best_PI_DF > TRUE_Best_PI_DF)
                  
                  orientation_DF[] <- lapply(orientation_DF, function(col) {
                    2 * as.numeric(col) - 1
                  })
                  TicVec <- c(TicVec,"4")
                } else {
                  print("3")#表示确认了向着参数漂移偏好的正方向作为下一次参数漂移的方向
                  orientation_DF <- as.data.frame(TRUE_SECOND_Best_PI_DF <= TRUE_Best_PI_DF)
                  
                  orientation_DF[] <- lapply(orientation_DF, function(col) {
                    2 * as.numeric(col) - 1
                  })
                  
                  
                  TicVec <- c(TicVec,"3")
                }
              }
            }
          }
          
          
          
          
          #orientation_DF <- orientation_DF_AAA
          #print(last_GAP)
          #print(last2_GAP)
          #print(last_RMD)
          cat(format(last_RMD, scientific = FALSE),"\n")
          #print(last2_RMD)
          cat(format(last2_RMD, scientific = FALSE),"\n")
          last2_GAP <- last_GAP
          last2_RMD <- last_RMD
          RMD_Reco2 <- bestPL2_RMD * 2
          RMD_Reco <- last2_RMD
          
          bestPL2_GAP_VALUE <- bestPL2_GAP/(sum(user_value[,2]))
          
          #POWER <- log((abs(bestPL2_GAP_VALUE - BestTRD)) + 1) #注意，此时POWER对应的bestPL2_GAP_VALUE与BestTRD各自在0.1~0.01之间，则POWER也在0~0.1之间。但前二者之一一旦大于0.1，后者亦可能突破0.1。
          POWER <- 1
          if(NEXT_SOPA != "NEXT_SOPA"){
            Break_Val1 <- abs(NEXT_SOPA - bestPL2_GAP) <= 1e-14
            CLT <- check_last_TWO_equal(bestPL2)
            Break_Val <- Break_Val1 && CLT #此处表示当参数探索不能够引起差距在1e-14精度变化下，且参数变化可在1e-14精度时判定为无变化时，终止探索。
          } else {
            Break_Val <- FALSE
          }
          #if(RMD_Reco <= RMD_Reco2){
          if(GR_Trigger){
            NEXT_SOPA <- bestPL2_GAP
          } else {
            NEXT_SOPA <- bestPL2_RMD
          }
          #print(bestPL2_GAP)
          #print(bestPL2_RMD)
          cat(format(bestPL2_RMD, scientific = FALSE),"\n")
          
          #E_vector <- c(E_vector, bestPL2_GAP_VALUE)
          #E_Breaker <- check_last_decimal(E_vector, BestTRD)
          E_Breaker <- FALSE
          
          cat("\rℹ️ ......Search count: ", INDEX, " Current RGCCEV (Relative Gap of Comprehensive Curve Evaluation Value) between predicted and measured values: ", 
              sprintf("%.14f", bestPL2_GAP_VALUE), "..")
          
          PI <- TRUE_Best_PI
          
          PI34 <- last_PI
          original_PI_VEC <- unlist(TRUE_Best_PI)
          #此处监测参数漂移是否于优势区段处
          START_TICVEC <- check_sequence(TicVec)
          HH_TICVEC <- check_sequence_HH(TicVec)
          TicVec5 <- TicVec[TicVec != "3" & TicVec != "4"]#check_sequence_HH多次被触发的检测
          
          if(HH_TICVEC){
            HH <- 1
            if(POWER < 0.3){
              RR_POWER <- POWER * (RR_POWER ^ 2) #当POWER指标即将收敛时，我们以此方法不断细化漂移距离。
            }
            TicVec <- c(TicVec,"5")
            
            if((length(TicVec5) >= 2) || RR_TRI){
              TicVec <- TicVec[TicVec != "5"] #如果check_sequence_HH多次被触发，认为当前精度仍需加强。
              if(POWER < 0.3){
                RR_POWER <- POWER * (RR_POWER ^ 2) #当POWER指标即将收敛时，我们以此方法不断细化漂移距离。
              }
              #然而，根据先前的经验，当参数探索的深度到达足以触发该条件时，意味着如何细化漂移距离也是收效甚微，
              #注意到参数漂移方向触发改变图显示，当这种情况来临时所有可改变的参数都触发了方向改变。这意味着现有的漂移规则已无法适用于更深层次的探索。
              #那么，在这样一个细微漂移步长调整下，如何调整漂移方向? 我们在这里设置触发逻辑值RR_TicVec,以便于后续orientation_index的调整。
              RR_TicVec <- TRUE
            }          
          } else {
            HH <- 1 #探索f方向调整重置
            if(POWER < 0.3){
              RR_POWER <- 1 #当POWER指标即将收敛时，我们以此方法不断细化漂移距离。
            }
          }
          #使用偏离倍数约束上下限矫正方向，#这里TRUE在需要改变方向的元素位置
          ORIG_UU <- TRUE_Best_PI_DF > PP_ORIG_U 
          ORIG_DD <- TRUE_Best_PI_DF < PP_ORIG_D
          ORIG_UUDD <- ORIG_UU | ORIG_DD
          #orientation_DF[] <- lapply(orientation_DF, function(col) {
          #  2 * as.numeric(col) - 1
          #})
          orientation_DF_BACK <- -orientation_DF * HH#制作反向版本
          #注意。每个参数实际应当单独搜索自身范围。所以，我们得找出到达参数各自独有的优势区段时的信号。
          #orientation_DF，它装载着本次参数尝试漂移得到的优势方向。
          #orientation_DF_Last ,它装载着上一次参数尝试漂移得到的优势方向。
          #当orientation_DF和orientation_DF_Last出现不一致的元素时，我们认为，这些不一致的元素代表的参数到达了优势区段。
          #而其他一致的元素，则保持原方向继续漂移。
          #所以，我们不能改变当前漂移方向未改变的参数所处区段幅度，只是改变当前漂移方向改变的参数所属的区段幅度。
          if(orientation_DF_Last_STA){
            orientation_DF_Last <- orientation_DF
            orientation_DF_Last_STA <- FALSE
          }
          #首先，构筑方向改变时的触发器。
          if(!is.null(orientation_DF_Last) && any(orientation_DF_Last != orientation_DF)){
            orientation_index <- -1 * (orientation_DF_Last * orientation_DF) #如果有元素为1，那么它会作为calculate_PI()尝试改变参数所属区段的依据。
          } else {
            orientation_index <- -1 * (orientation_DF_Last * orientation_DF) #此时orientation_index均为FALSE。
          }
          #其次，我们构筑记录上一次漂移方向的orientation_DF_Last，待下一个循环来临时即有可能满足比较要求.
          orientation_DF_Last <- orientation_DF
          
          # cat("START_TICVEC",START_TICVEC)
          message(TicVec)
          if(START_TICVEC){
            cat("\rℹ️⭐🆙🔜 ")
            print("TicVec Detected.")
            
            Para_Fir <- unlist(TRUE_Best_PI_DF)
            if(nrow(bestPL2) == 1){
              Para_Sec <- 0
            } else {
              Para_Sec <- unlist(TRUE_SECOND_Best_PI_DF)
            }
            Para_Best <- as.list(pmean(Para_Fir, Para_Sec))
            Para_UP <- as.list(pmax(Para_Fir,Para_Sec))
            Para_DOWN <- as.list(pmin(Para_Fir,Para_Sec))
            Para_Middle <- as.list(Para_Best)
            Para_UP_DF <- as.data.frame(Para_UP)
            Para_DOWN_DF <- as.data.frame(Para_DOWN)
            Para_Middle_DF <- as.data.frame(Para_Middle)
            
            if(all(Para_Middle_DF <= Para_UP_DF) && all(Para_Middle_DF >= Para_DOWN_DF)){
              Result_UD <- list(
                Para_UP_DF = Para_UP_DF,
                Para_DOWN_DF = Para_DOWN_DF,
                Para_Middle_DF = Para_Middle_DF
              )
            } else {
              stop("Dominant segment found, but the current optimal test parameters are outside this segment. Optimization results cannot be used.")
              }
          } else {
            cat("\rℹ️。。。。")
          }
          TRUE_Best_PI_DF <- as.data.frame(TRUE_Best_PI)
          TRUE_Best_Parameters <- as.list(TRUE_Best_PI_DF[,1:length(parameters)])
          TRUE_Best_Initial_State <- as.list(TRUE_Best_PI_DF[,(length(parameters)+1):ncol(TRUE_Best_PI_DF)])
          parameters <- as.list(TRUE_Best_Parameters)
          initial_state <- unlist(TRUE_Best_Initial_State)
          SOLT_LIST[[INDEX]] <- as.data.frame(ode(
            y = unlist(TRUE_Best_Initial_State),
            times = as.numeric(times),
            func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
            parms = TRUE_Best_Parameters,
            method = "vode"
          ))
          PARA_LIST[[INDEX]] <- TRUE_Best_Parameters
          IS_LIST[[INDEX]] <- as.list(TRUE_Best_Initial_State)
          save_TRUE_new_parameters <- function() {
            write.table(
              data.frame(
                Parameter = names(TRUE_Best_Parameters),
                Value = unlist(TRUE_Best_Parameters)
              ),
              file.path("PBPP_RESULT", "True_last_parameter_config.txt"),
              sep = "=",
              row.names = FALSE
            )
          }
          save_TRUE_new_parameters()  # 保存最新参数
          save_TRUE_new_initial_state <- function() {
            write.table(
              data.frame(
                Initial_state = names(TRUE_Best_Initial_State),
                Value = unlist(TRUE_Best_Initial_State)
              ),
              file.path("PBPP_RESULT", "True_last_initial_state_config.txt"),
              sep = "=",
              row.names = FALSE
            )
          }
          save_TRUE_new_initial_state()  # 保存最新初始状态
          if(INDEX > MAX_INDEX_L){
            MAX_INDEX_Breaker <- TRUE
          } else {
            MAX_INDEX_Breaker <- FALSE
          }
          E_Breaker <- FALSE#这里我们直接启动模型参数-初始状态协同优化。
          if(Break_Val || Breaker || E_Breaker || MAX_INDEX_Breaker){
            #cat("已达到计算极限，取当前探索参数。")
            Break_Val <- FALSE
            Breaker <- FALSE
            E_Breaker <- FALSE
            break()
          }
          RMD_GAP_BOXER_ROW <- cbind(as.data.frame(last2_GAP),as.data.frame(last2_RMD))
          RMD_GAP_BOXER <- rbind(RMD_GAP_BOXER,RMD_GAP_BOXER_ROW)
          RESET_RRO <- 1
          #这里使用lasso回归执行参数筛选。
          if(GR_Trigger){
            PIV_df_PER <- as.data.frame(bestPL2ROW)
          } else {
            PIV_df_PER <- as.data.frame(bestPL2ROW)
          }
          PIV_df <- rbind(PIV_df,PIV_df_PER)
          print(orientation_DF)
          # 查看当前打开的图形设备数量
          
          plot_view_FUNC()
        }        #12345678
        
        E_vector <- vector()
        ERROR_VEC_IS <- vector()
        best_parameters <- TRUE_Best_Parameters
        parameters <- TRUE_Best_Parameters
        initial_state <-  unlist(TRUE_Best_Initial_State)
        new_initial_state <- TRUE_Best_Initial_State
        FS <- as.data.frame(ode(
          y = unlist(TRUE_Best_Initial_State),
          times = times,
          func = function(t, y, p) TBPP_CUBE_model(t, y, p, "forward", model_type),
          parms = TRUE_Best_Parameters,
          method = "vode"
        ))
        FSL <- !any(is.na(FS)) && length(SOLT_LIST) > 0
        
        MULT_VEC <- vector()
        E_vector_IS <- vector()
        #ERROR_VEC_II_IS <- c(ERROR_VEC_II_IS,"ERROR_VEC_II_IS")
      }
      print(FSL)
      SOLT_LIST <- SOLT_LIST[sapply(SOLT_LIST, function(x) !is.null(x))]
      PARA_LIST <- PARA_LIST[sapply(PARA_LIST, function(x) !is.null(x))]
      IS_LIST <- IS_LIST[sapply(IS_LIST, function(x) !is.null(x))]
      
      if(FSL){
        Final_parameters_DF <- as.data.frame(TRUE_Best_Parameters)
        Final_initial_state_DF <- as.data.frame(as.list(TRUE_Best_Initial_State))
        # 创建包含时间的文件名
        openxlsx::write.xlsx(Final_parameters_DF, file = "PBPP_RESULT/new_parameters.xlsx")
        message("ℹ️ Parameter file generated from this optimization.")
        openxlsx::write.xlsx(Final_initial_state_DF, file = "PBPP_RESULT/new_initial_state.xlsx")
        message("ℹ️ Initial state file generated from this optimization.")
        message("ℹ️ Optimization results can generate a complete ODE solution object.")
        }
      #forget(make_gradient_matrix)
      Training_Data <- bestPL2
      #View(FS)
      new_PI_LIST <- list(
        new_parameters = TRUE_Best_Parameters,
        new_initial_state = as.list(TRUE_Best_Initial_State),
        PARA_LIST = PARA_LIST,
        IS_LIST = IS_LIST,
        SOLT_LIST = SOLT_LIST,
        Last_parameters = Last_parameters,
        Last_initial_state = Last_initial_state,
        CHANGE_PP = CHANGE_PP,
        CHANGE_IS = CHANGE_IS,
        VALUE_POINTS = VALUE_POINTS,
        OrienPP = OrienPP,
        OrienIS = OrienIS,
        PIV_df = PIV_df,
        Training_Data = Training_Data
      )
      save(new_PI_LIST,file = "PBPP_RESULT/new_PI_LIST.Rdata")
    } else {
      new_PI_LIST <- list(
        new_parameters = parameters,
        new_initial_state = initial_state,
        PARA_LIST = PARA_LIST,
        IS_LIST = IS_LIST,
        SOLT_LIST = SOLT_LIST,
        Last_parameters = Last_parameters,
        Last_initial_state = Last_initial_state,
        Last_parameters = Last_parameters,
        Last_initial_state = Last_initial_state,
        CHANGE_PP = CHANGE_PP,
        CHANGE_IS = CHANGE_IS,
        VALUE_POINTS = VALUE_POINTS,
        OrienPP = OrienPP,
        OrienIS = OrienIS,
        PIV_df = PIV_df,
        Training_Data = Training_Data
      )
    }
    # 返回结果
    if(Type == "ALL"){
      return(new_PI_LIST)
    } else {
      if(Type == "parameters"){
        return(new_PI_LIST$new_parameters)
      } else {
        return(new_PI_LIST$new_initial_state)
      }
    }
  }
  
  #--------------------- 参数组与初始状态迭代系统 ---------------------#
  #这里我们将上一次的湿实验数据贡献得到的参数与初始状态作为下次运行采用的旧参数与旧初始状态，实现随着轮次湿实验数据导入>==不断优化CFS_BHDS_AS系统，直至优化参数偏离度越来越小，小到一定程度我们则可认为CFS_BHDS_AS系统已经足够符合模拟当前湿实验数据群隶属的生物系统本身的要求。
  load_parameters <- function() {
    config_path <- file.path("PBPP_RESULT", "last_parameter_config.txt")
    if (file.exists(config_path)) {
      loaded_data <- read.table(config_path, sep = "=", header = TRUE)
      parameters <- setNames(as.list(loaded_data$Value), loaded_data$Parameter)
      assign("parameters", parameters, envir = .GlobalEnv)
    }
  }
  load_initial_state <- function() {
    config_path <- file.path("PBPP_RESULT", "last_initial_state_config.txt")
    if (file.exists(config_path)) {
      loaded_data <- read.table(config_path, sep = "=", header = TRUE)
      initial_state <- setNames(as.list(loaded_data$Value), loaded_data$Initial_state)
      assign("initial_state", initial_state, envir = .GlobalEnv)
    }
  }
  #--------------------- 参数组与初始状态初始化系统 ---------------------#
  initialization <- function(){
    load("ODE files/parameters.Rdata")
    load("ODE files/initial_state.Rdata")
    Next_Parameters <- NULL
    Next_Initial_State <- NULL
    new_parameters <- parameters
    new_initial_state <- initial_state
    new_parameters_DFAA <- as.data.frame(new_parameters)
    new_initial_state_DFAA <- as.data.frame(t(as.data.frame(new_initial_state)))
    write.xlsx(new_parameters_DFAA,file = "PBPP_RESULT/new_parameters.xlsx")
    write.xlsx(new_initial_state_DFAA,file = "PBPP_RESULT/new_initial_state.xlsx")
    message("ℹ️Parameters and initial state have been initialized.")
    orig_result <- NULL
    message("ℹ️Initialization analysis in progress...")
    orig_result <- TBPP_CUBE(initial_state, parameters, times, model_type, Next_Parameters = Next_Parameters, Next_Initial_State = Next_Initial_State)
    final_result <- interactive_menu(orig_result,Next_Parameters = Next_Parameters, Next_Initial_State = Next_Initial_State)
  }
  #--------------------- 超参立方计算系统 ---------------------#
  load_parameters()
  load_initial_state()
  if(!is.null(Next_Parameters)){
    message("Current parameters:")
    Next_Parameters_DF_INFO <- as.data.frame(Next_Parameters)
    print(Next_Parameters_DF_INFO)
  } else {
    message("Current parameters:")
    parameters_DF_INFO <- as.data.frame(parameters)
    print(parameters_DF_INFO)
  }
  if(!is.null(Next_Initial_State)){
    message("Current initial state:")
    Next_Initial_State_DF_INFO <- as.data.frame(Next_Initial_State)
    print(Next_Initial_State_DF_INFO)
  } else {
    message("Current initial state:")
    initial_state_DF_INFO <- as.data.frame(initial_state)
    print(initial_state_DF_INFO)
  }
  
  message("ℹ️Current round of analysis in progress...")
  if(!is.null(Next_Parameters) && !is.null(Next_Initial_State)){
    orig_result <- TBPP_CUBE(initial_state, parameters, times, model_type,
                             Next_Parameters = Next_Parameters,
                             Next_Initial_State = Next_Initial_State)
  } else {
    orig_result <- TBPP_CUBE(initial_state, parameters, times, model_type,
                             Next_Parameters = NULL, 
                             Next_Initial_State = NULL)
  }
  message("✅Ordinary differential equation system simulation based on parameters to be optimized has been completed.")
  #--------------------- 判断误输处理函数 ---------------------##-----------TBPP_CUBE_NEW_INITIAL_STATE#--------------------- 判断误输处理函数 ---------------------##-----------TBPP_CUBE_NEW_INITIAL_STATE---------- 判断误输处理函数 ---------------------#
  get_valid_input <- function(prompt, validation_func, error_msg) {
    valid_input <- FALSE
    while (!valid_input) {
      input <- readline(prompt = prompt)
      if (validation_func(input)) {
        valid_input <- TRUE
      } else {
        cat(error_msg, "\n")
      }
    }
    return(input)
  }
  #--------------------- 迭代承接系统 ---------------------#
  NEXT_ROUND <- function(Auto = NULL, final_result = NULL) {
    if (!is.null(Auto)) {
      output_dir <- "Exp files"
      if (!dir.exists(output_dir)) {
        dir.create(output_dir, recursive = TRUE)
      }
      message("ℹ️Please place a file named 'Exp.xlsx' in the 'Exp files' folder. It must contain exactly two columns and at least three rows.")
      message("ℹ️The first column (with column name 'time_index') should include measurement times at equal intervals, representing the measurement order (i.e., 'time points'). The upper limit is 0~480 (total 481 rows), where time 0 refers to the value before measurement starts (e.g., medium concentration before inoculation).")
      message("ℹ️The second column must have one of the following names:")
      need_NAME_DF <- as.data.frame(final_result$predicted_solution)
      need_NAME <- colnames(need_NAME_DF)
      print(need_NAME[2:length(need_NAME)])
      message("ℹ️The second column should contain experimental measurement values corresponding to its column name (must not be all zeros).")
      message("Standard file content example (where Y_lacZ is just an example):")
      
      # Sample data (for reference only, no file will be written)
      set.seed(789)
      n <- 10
      time <- 1:n
      K <- 2.0; r <- 0.3; t0 <- 10
      base_od <- K / (1 + exp(-r * (time - t0)))
      od_data <- data.frame(time = time, base_od = base_od)
      od_data$noisy_od <- od_data$base_od * rlnorm(n, 0, 0.01)
      df <- data.frame(time_index = 1:nrow(od_data), Y_lacZ = od_data$noisy_od)
      print(df)
      
      confirm <- get_valid_input(
        prompt = "Confirm the file has been placed correctly and continue? (y/n): ",
        validation_func = function(x) tolower(x) %in% c("y", "n"),
        error_msg = "Error: Please enter 'y' or 'n'"
      )
      if (confirm == "n") {
        cat("Operation cancelled\n")
        Auto <- NULL
        return(NULL)
      }
      
      if (file.exists("Exp files/Exp.xlsx")) {
        Exp_DFO <- openxlsx::read.xlsx("Exp files/Exp.xlsx")
        Exp_DF <- na.omit(Exp_DFO[1:481, ])
        
        # 1--5 Format checks (consistent with original logic)
        format_valid <- TRUE
        if (!"time_index" %in% colnames(Exp_DF)) {
          message("❌Error: The file must contain a column named 'time_index'"); format_valid <- FALSE
        }
        if (format_valid && (!is.numeric(Exp_DF$time_index) || any(Exp_DF$time_index < 0 | Exp_DF$time_index > 480))) {
          message("❌Error: 'time_index' must be a numeric value between 0 and 480"); format_valid <- FALSE
        }
        if (format_valid && nrow(Exp_DF) > 1) {
          intervals <- diff(Exp_DF$time_index)
          if (!all(abs(intervals - intervals[1]) < 1e-6)) {
            message("❌Error: Intervals of 'time_index' must be equal"); format_valid <- FALSE
          }
        }
        other_cols <- setdiff(colnames(Exp_DF), "time_index")
        if (format_valid && length(other_cols) == 0) {
          message("❌Error: The file must contain at least one column of experimental data"); format_valid <- FALSE
        }
        if (format_valid && nrow(Exp_DF) < 3) {
          message("❌Error: The file must contain at least three rows of experimental data"); format_valid <- FALSE
        }
        if (format_valid && all(Exp_DF[, 2] == 0)) {
          message("❌Error: The file must not contain all zero values"); format_valid <- FALSE
        }
        if (format_valid && length(intersect(other_cols, need_NAME)) == 0) {
          message("❌Error: The experimental data column name must include at least one required name")
          message("   Required column names: ", paste(need_NAME, collapse = ", "))
          format_valid <- FALSE
        }
        if (format_valid) {
          non_numeric <- sapply(other_cols, function(col) !is.numeric(Exp_DF[[col]]))
          if (any(non_numeric)) {
            message("❌Error: The following columns must be numeric: ", paste(names(non_numeric)[non_numeric], collapse = ", "))
            format_valid <- FALSE
          }
        }
        if (!format_valid) {
          message("❌Incorrect file format. Please check and try again.")
          return(NULL)
        }
        
        ### Interpolation starts: Smoothly interpolate original discrete points to 0.0, 0.1, ..., 48.0
        target_time <- seq(0, 48, by = 0.1)          # 481 points
        orig_time  <- Exp_DF$time_index
        orig_val   <- Exp_DF[, 2]                    # Retain original column name
        interp     <- spline(orig_time, orig_val, xout = target_time, method = "natural")
        
        # Replace := with standard data.frame syntax
        Exp_DF <- data.frame(
          time_index = interp$x,
          interp$y                                 # Inherit column name automatically
        )
        colnames(Exp_DF) <- c("time_index", other_cols[1])
        ### Interpolation ends
        
        # Continue original logic: Attach real time (0--48 h) to row names
        TIME_VEC <- seq(0, 48, by = 0.1)
        rownames(Exp_DF) <- TIME_VEC[round(seq(1, length(TIME_VEC), length.out = nrow(Exp_DF)))]
        
        message("Confirm current measured values (preview of first 10 rows):")
        print(Exp_DF[1:10, ])
        
      } else {
        message("❌File does not exist.")
        return(NULL)
      }
    }
    Next_Parameters_DF <- openxlsx::read.xlsx("PBPP_RESULT/new_parameters.xlsx")
    Next_Parameters <- as.list(Next_Parameters_DF)
    message("ℹ️Parameters from the latest optimization are ready:")
    print(Next_Parameters_DF)
    
    Next_Initial_State_DF <- openxlsx::read.xlsx("PBPP_RESULT/new_initial_state.xlsx")
    Next_Initial_State <- as.vector(unlist(t(Next_Initial_State_DF)))
    names(Next_Initial_State) <- colnames(Next_Initial_State_DF)
    message("ℹ️Initial state from the latest optimization is ready:")
    print(Next_Initial_State_DF)
    
    orig_result <- NULL
    message("ℹ️Next round of analysis in progress...")
    orig_result <- TBPP_CUBE(initial_state, parameters, times, model_type, Next_Parameters = Next_Parameters, Next_Initial_State = Next_Initial_State)
    if (!is.null(Auto)) {
      final_result <- interactive_menu(orig_result, Next_Parameters = Next_Parameters, Next_Initial_State = Next_Initial_State, Auto = Auto, Exp_DF = Exp_DF)
    } else {
      final_result <- interactive_menu(orig_result, Next_Parameters = Next_Parameters, Next_Initial_State = Next_Initial_State)
    }
  }
  #--------------------- 交互式菜单系统 ---------------------#
  interactive_menu <- function(orig_result, Next_Parameters = NULL, Next_Initial_State = NULL, Auto = NULL, Exp_DF = NULL) {
    tbpp_result <- orig_result
    if (!is.null(Auto)) {
      ASD <- "A"
      R_user_dir <- readline(prompt = "Enter the folder name for storing iterative optimization results (press Enter to generate automatically): ")
      cuRrent_TimE <- format(Sys.time(), "%Y%m%d_%H%M%S")
      if (R_user_dir == "") {
        R_user_dir <- paste0("RE-", cuRrent_TimE)
      }
      user_dir <- paste0("PBPP_RESULT/", R_user_dir)
      if (!dir.exists(user_dir)) {
        dir.create(user_dir, recursive = TRUE)
      }
      message("ℹ️Iterative optimization in progress...")
      Exp_DF[, 1] <- rownames(Exp_DF)
      Exp_DF_ALL_NUM <- nrow(Exp_DF) * (ncol(Exp_DF) - 1)
      RE_VEC <- 0
      user_var <- colnames(Exp_DF)[2]
      picked_time_S <- Exp_DF[1, 1]
      picked_time_E <- Exp_DF[nrow(Exp_DF), 1]
      
      user_time <- paste0(picked_time_S, " to ", picked_time_E)
      user_value <- Exp_DF
      selected_var <- user_var
      
      # Handle outliers: Replace values beyond percentiles with threshold values
      upper_threshold <- quantile(user_value[, 2], 0.95, na.rm = TRUE)
      lower_threshold <- quantile(user_value[, 2], 0.05, na.rm = TRUE)
      user_value[, 2] <- ifelse(user_value[, 2] > upper_threshold, upper_threshold,
                                ifelse(user_value[, 2] < lower_threshold, lower_threshold, user_value[, 2]))
      
      # Load latest optimized parameters and initial state
      Next_Parameters_DF <- openxlsx::read.xlsx("PBPP_RESULT/new_parameters.xlsx")
      Next_Parameters <- as.list(Next_Parameters_DF)
      
      Next_Initial_State_DF <- openxlsx::read.xlsx("PBPP_RESULT/new_initial_state.xlsx")
      Next_Initial_State <- as.vector(unlist(t(Next_Initial_State_DF)))
      names(Next_Initial_State) <- names(initial_state)
      
      # Compute new PI values
      Exp_Result <- compute_new_PI(
        predicted_solution_cut = NULL,
        TBPP_CUBE_model = TBPP_CUBE_model,
        parameters = Next_Parameters,
        initial_state = Next_Initial_State,
        model_type = model_type,
        user_time = user_time,
        tbpp_result = tbpp_result,
        Auto = Auto,
        Type = "ALL",
        times = times,
        user_value = user_value,
        selected_var = selected_var
      )
      
      # Extract results from PI computation
      parameters <- Exp_Result$Last_parameters
      initial_state <- unlist(Exp_Result$Last_initial_state)
      PIV_df <- Exp_Result$PIV_df
      Training_Data <- Exp_Result$Training_Data
      
      new_parameters_group <- Exp_Result$PARA_LIST
      new_initial_state_group <- Exp_Result$IS_LIST
      new_solution_group <- Exp_Result$SOLT_LIST
      
      # Remove NULL elements from result lists
      new_solution_group <- new_solution_group[!sapply(new_solution_group, is.null)]
      names(new_solution_group) <- as.numeric(1:length(new_solution_group))
      new_initial_state_group <- new_initial_state_group[!sapply(new_initial_state_group, is.null)]
      names(new_initial_state_group) <- 1:length(new_initial_state_group)
      new_parameters_group <- new_parameters_group[!sapply(new_parameters_group, is.null)]
      names(new_parameters_group) <- 1:length(new_parameters_group)
      
      # Helper Function 1: Remove duplicate data frames and record retention indices
      get_unique_dfs_with_indices <- function(df_list) {
        if (!is.list(df_list) || !all(sapply(df_list, is.data.frame))) {
          stop("Input must be a list containing data frames")
        }
        
        unique_dfs <- list()       # List of deduplicated data frames
        keep_indices <- integer(0) # Indices of retained elements in original list
        seen_strings <- character(0)  # String representations of seen data frames
        
        for (i in seq_along(df_list)) {  # i = original position index
          df <- df_list[[i]]
          
          # Convert data frame to string representation (base function implementation)
          df_string <- paste(
            paste(names(df), collapse = "|"),  # Column names
            paste(apply(df, 1, paste, collapse = "|"), collapse = "||"),  # Data rows
            paste(rownames(df), collapse = "|"),  # Row names
            sep = "|||"
          )
          
          # Retain if new data frame, and record position
          if (!(df_string %in% seen_strings)) {
            unique_dfs <- c(unique_dfs, list(df))
            keep_indices <- c(keep_indices, i)  # Record current position index
            seen_strings <- c(seen_strings, df_string)
          }
        }
        
        # Return list containing deduplicated data frames and retained indices
        return(list(unique_dfs = unique_dfs, keep_indices = keep_indices))
      }
      
      # Helper Function 2: Synchronously clean other lists based on retained indices
      sync_clean <- function(other_list, keep_indices) {
        return(other_list[keep_indices])  # Retain only elements at corresponding positions
      }
      
      RST <- get_unique_dfs_with_indices(new_solution_group)
      
      # Extract final results
      new_PI_LIST <- Exp_Result
      SOLT_LIST <- Exp_Result$SOLT_LIST
      SOLT <- SOLT_LIST[[length(SOLT_LIST)]]
      SOLT_ORI <- SOLT_LIST[[1]]
      
      # Re-run TBPP_CUBE with latest results
      orig_result <- TBPP_CUBE(initial_state, parameters, times, model_type, 
                               Next_Parameters = Exp_Result$new_parameters, 
                               Next_Initial_State = unlist(Exp_Result$new_initial_state))
      new_initial_state <- unlist(Exp_Result$new_initial_state)
      new_parameters <- Exp_Result$new_parameters
      
      # Calculate evaluation metrics
      metrics <- calculate_metrics(
        orig_sol = SOLT_ORI, 
        pred_sol = SOLT, 
        new_parameters = parameters,
        Next_Parameters = new_parameters,
        new_initial_state = initial_state,
        Next_Initial_State = new_initial_state
      )
      
      # Organize final results into list
      final_result <- list(
        original_solution = SOLT_ORI,
        predicted_solution = SOLT,
        metrics = metrics,
        new_parameters = new_parameters,
        new_initial_state = new_initial_state,
        new_PI_LIST = new_PI_LIST
      )
      
      # Extract elements from final result
      new_PI_LIST <- final_result$new_PI_LIST
      original_solution <- final_result$original_solution
      predicted_solution <- final_result$predicted_solution
      metrics <- final_result$metrics
      new_parameters <- final_result$new_parameters
      new_parameters_DFAA <- as.data.frame(new_parameters)
      new_initial_state <- final_result$new_initial_state
      
      # Notify user of file generation
      message("ℹ️Parameter file from this optimization has been generated.")
      message("ℹ️Initial state file from this optimization has been generated.")
      
      # Generate filename for predicted solution
      predicted_solution_fname <- generate_filename(
        user_time, user_var, cuRrent_TimE, 
        "Predicted_Solution", "csv"
      )
      
      # Save predicted solution
      write.csv(
        final_result$predicted_solution,
        file.path(user_dir, predicted_solution_fname),
        row.names = FALSE
      )
      
      # Save initial state configurations
      write.table(
        initial_state,
        file.path("PBPP_RESULT", "initial_state_config.txt"),
        sep = "=",
        row.names = FALSE,
        col.names = FALSE
      )
      write.table(
        new_initial_state,
        file.path("PBPP_RESULT", "new_initial_state_config.txt"),
        sep = "=",
        row.names = FALSE,
        col.names = FALSE
      )
      
      #--- Generate log file ---
      manifest_path <- file.path(user_dir, "manifest.txt")
      
      # Define formatting function for key-value pairs
      format_key_value <- function(data, indent = 2) {
        spaces <- paste(rep(" ", indent), collapse = "")
        entries <- sapply(names(data), function(key) {
          sprintf("%s%s = %.14f", spaces, key, data[[key]])
        })
        paste(entries, collapse = "\n")
      }
      
      # Construct log content
      manifest_content <- c(
        "=== Experiment Log ===",
        paste("Time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
        paste("Time Point:", user_time, "index"),
        paste("Modified Variable:", user_var, "(", user_value, ")"),
        "\n[Parameters]",
        format_key_value(parameters),
        "\n[Initial State]",
        format_key_value(initial_state),
        "\n[Modified Parameters]",
        format_key_value(final_result$new_parameters),
        "\n[Modified Initial State]",
        format_key_value(final_result$new_initial_state),
        "\n[Generated Files]",
        predicted_solution_fname
      )
      
      # Write log to file
      writeLines(manifest_content, manifest_path)    
      
      # Helper function to append filenames to log
      appendFile <- function(filename) {
        file.append(manifest_path, paste("\n", filename, sep = ""))
      }
      
      # Calculate squared error between original and predicted solutions
      orig_solDFS <- as.data.frame(original_solution)
      orig_solDF <- orig_solDFS[, 2:ncol(orig_solDFS)]
      
      pred_solDFS <- as.data.frame(predicted_solution)
      pred_solDF <- pred_solDFS[, 2:ncol(pred_solDFS)]
      
      error_df <- (orig_solDF - pred_solDF)^2
      error_sol <- cbind(orig_solDFS$time, error_df)
      colnames(error_sol)[1] <- "time"
      
      # Update timestamp
      cuRrent_TimE <- format(Sys.time(), "%Y%m%d_%H%M%S")
      
      # Plot and save trajectories
      plot_all_trajectories(Type = "Squared_Error",
                            error_sol, 
                            paste0("iterative analysis squared error of ", user_var, "_", user_time), 
                            paste0(user_var, "_", user_time),
                            user_dir)
      appendFile(paste0(" ", user_var, "_", user_time, "_trajectories_", cuRrent_TimE, ".pdf"))
      
      plot_all_trajectories(Type = "Last",
                            final_result$original_solution, 
                            paste0("iterative analysis Last ", user_var, "_", user_time), 
                            paste0(user_var, "_", user_time),
                            user_dir)
      appendFile(paste0(" ", user_var, "_", user_time, "_trajectories_", cuRrent_TimE, ".pdf"))
      
      plot_all_trajectories(Type = "Predicted",
                            final_result$predicted_solution, 
                            paste0("iterative analysis Predicted ", user_var, "_", user_time), 
                            paste0(user_var, "_", user_time),
                            user_dir)
      appendFile(paste0(" ", user_var, "_", user_time, "_trajectories_", cuRrent_TimE, ".pdf"))
      
      # Generate additional plots if multiple solutions exist
      if (length(Exp_Result$SOLT_LIST) > 1) {
        message("importance_Parameters_Plot Creating...")
        p1 <- importance_Parameters_Plot(Exp_Result = Exp_Result)
        
        message("plot_pca_loadings Creating...")
        p2 <- plot_pca_loadings(Exp_Result = Exp_Result)
        
        message("plot_solution_MSE Creating...")
        p3 <- plot_solution_MSE(new_solution_group = new_solution_group,
                                Exp_DF = Exp_DF)
        
        cuRrent_TimE <- format(Sys.time(), "%Y%m%d_%H%M%S")
        
        message("ℹ️Generating 3D surface plot for iterative optimization predictions (may take time)...")
        plot_all_trajectories_3D(new_solution_group = new_solution_group,
                                 output_dir = paste0("PBPP_RESULT/", R_user_dir),
                                 Exp_DF = Exp_DF, user_var = user_var)
        
        # Save plots as PDF files
        ggsave(filename = paste0(user_dir, "/", user_var, "：Top 10 Parameters Driving Each State Variable ", cuRrent_TimE, ".pdf"), p1, width = 10, height = 8)
        ggsave(filename = paste0(user_dir, "/", user_var, "：PCA loading plot-top 2 PCs (all params retained) ", cuRrent_TimE, ".pdf"), p2, width = 10, height = 8)
        ggsave(filename = paste0(user_dir, "/", user_var, "：Graph of MSE Variation for Iterative Optimization Variables ", cuRrent_TimE, ".pdf"), p3, width = 10, height = 8)   
        
        # Generate additional plots if in automatic mode
        if (ASD == "A" || ASD == "a") {
          CHANGE_PP_Plot_FUN(Exp_Result$CHANGE_PP, file_name = user_dir, user_var)
          CHANGE_IS_Plot_FUN(Exp_Result$CHANGE_IS, file_name = user_dir, user_var)
          RGCCEV_plot(Exp_Result$VALUE_POINTS, file_name = user_dir, user_var)
          OrienPP_Plot <- Parameter_Drift_Change_Plot(Exp_Result$OrienPP, file_name = user_dir, user_var)
        }
      } else {
        message("")
      }
      
      # Save experimental data
      write.xlsx(Exp_DF, file = paste0(user_dir, "/iterative analysis Experiment Data ", cuRrent_TimE, ".xlsx"))
      message("\nIterative analysis completed.")
      dev.off()
    } else {
      cat("\n=== TBPP Dynamic Prediction System ===\n")
      repeat {
        cat("\nEnter the time point for the state variable value you want to query. (Within [0.1, 48] time units, with at most 1 decimal place) (Press Enter to skip preliminary steps and enter main menu directly):\n")
        user_input <- readline(prompt = "> ")
        user_time <- as.numeric(user_input)
        
        # Handle Enter key press (skip to main menu)
        if (user_input == "") {
          user_time <- 2
          EnterPass <- TRUE
        } else {
          EnterPass <- FALSE
        }
        
        # Validate time input
        if (!is.na(user_time) && 
            user_time > 0.1 && 
            user_time < 48 && 
            (user_time * 10) %% 1 == 0) {
          break
        }
        cat("Error: Please enter a number greater than 0.1, less than 48, and with at most 1 decimal place\n")
      }    
      
      # Display available state variables
      vars <- names(tbpp_result$interp_funs)
      cat("\nSelect the state variable you want to query (enter ID):\n")
      print(data.frame(
        ID = seq_along(vars),
        Variable = vars,
        Current = sapply(tbpp_result$interp_funs, function(f) round(f$forward(user_time), 14))
      ))
      
      # Handle variable selection (skip if Enter was pressed earlier)
      if (EnterPass) {
        user_var <- 1
      } else {
        repeat {
          var_id <- as.integer(readline(prompt = "> "))
          if (!is.na(var_id) && var_id %in% seq_along(vars)) break
          cat("Error: Please enter a valid ID\n")
        }
        user_var <- vars[var_id]
      }
      
      # Display current variable value
      current_val <- tbpp_result$interp_funs[[user_var]]$forward(user_time)
      cat(sprintf("\nCurrent value of %s at %g time units: %.14f\n", user_var, user_time, current_val))
      
      # Handle experimental data input (skip if Enter was pressed earlier)
      if (EnterPass) {
        user_values <- 1
      } else {
        repeat {
          cat("Enter the series of wet experiment measurement values for the queried state variable (enter at least 3 values). (The 0-time measurement is the value before the experiment starts, e.g., medium content before inoculation.)\n")
          cat("Note: Values cannot all be zero, separate multiple values with single spaces. The time interval between each value must be equal. (Entering only 1 value uses it as the initial state; entering 2 values uses them as start and end measurements): ")
          
          input <- readline(prompt = "> ")
          
          # Split input by spaces and convert to numeric vector
          user_values <- as.numeric(unlist(strsplit(input, " ")))
          
          # Validate input: No NA values, not all zeros, at least 3 values
          if (length(user_values) > 2 && !any(is.na(user_values)) && any(user_values != 0)) {
            break
          }
          
          cat("Invalid input! Values cannot all be zero, must be valid numbers, and at least 3 values are required. Please re-enter.\n")
        }
      }
      
      # Handle result folder name input (skip if Enter was pressed earlier)
      if (EnterPass) {
        user_folder <- ""
      } else {
        cat("\nEnter the result folder name (supports Chinese, English, and numbers):\n")
        user_folder <- readline(prompt = "> ")
      }
      
      # Sanitize folder name (remove special characters)
      safe_folder <- gsub("[^[:alnum:]_]", "", user_folder)
      if (nchar(safe_folder) < 1) {
        safe_folder <- format(Sys.time(), "Exp_%Y%m%d_%H%M")
      }
      
      # Create result folder
      user_dir <- file.path("PBPP_RESULT", safe_folder)
      dir.create(user_dir, showWarnings = FALSE, recursive = TRUE)
      
      # Organize user input into data frame
      user_value <- data.frame(
        time_index = 1:length(user_values),
        user_value = user_values
      )
      colnames(user_value)[2] <- user_var
      
      # Assign time vector and row names
      TIME_VEC <- seq(0, 48, by = 0.1)
      rownames(user_value) <- 1:nrow(user_value)
      picked_time <- TIME_VEC[round(seq(1, length(TIME_VEC), length.out = nrow(user_value)))]
      rownames(user_value) <- picked_time
      picked_time_S <- user_value[1, 1]
      picked_time_E <- user_value[nrow(user_value), 1]
      user_time <- paste0(picked_time_S, " to ", picked_time_E)
      
      # Handle outliers in user input
      upper_threshold <- quantile(user_value[, 2], 0.95, na.rm = TRUE)
      lower_threshold <- quantile(user_value[, 2], 0.05, na.rm = TRUE)
      user_value[, 2] <- ifelse(user_value[, 2] > upper_threshold, upper_threshold,
                                ifelse(user_value[, 2] < lower_threshold, lower_threshold, user_value[, 2]))
      
      # Prepare parameters for enhanced prediction
      tbpp_result = orig_result
      t_point = user_time
      selected_var = user_var
      new_value = user_value
      output_dir = user_dir
      
      # Handle confirmation for using input data (skip if Enter was pressed earlier)
      if (EnterPass) {
        ASD <- "ASD"
      } else {
        if (is.null(Auto)) {
          message("Please confirm the accuracy of the data you entered. Inaccurate data may corrupt previous experiment results (if any).")
          ASD <- readline(prompt = "Enter 'A' or 'a' to use the input data. Enter any other key to skip this step.")
        } else {
          ASD <- "ASD"
        }
      }
      
      # Run enhanced prediction
      final_result <- enhanced_predict(
        tbpp_result = orig_result,
        t_point = user_time,
        selected_var = user_var,
        new_value = user_value,
        output_dir = user_dir,
        Next_Parameters = Next_Parameters,
        Next_Initial_State = Next_Initial_State,
        Auto = NULL,
        Exp_DF = NULL,
        ASD = ASD,
        new_PI_LIST_TRUE = FALSE,
        Exp_RPI = NULL
      )
    }
    
    # Extract final results for output
    new_PI_LIST <- final_result$new_PI_LIST
    original_solution <- final_result$original_solution
    predicted_solution <- final_result$predicted_solution
    metrics <- final_result$metrics
    new_parameters <- final_result$new_parameters
    new_parameters_DFAA <- as.data.frame(new_parameters)
    new_initial_state <- final_result$new_initial_state
    new_initial_state_DFAA <- as.data.frame(t(as.data.frame(new_initial_state)))
    
    # Save optimized parameters and initial state
    openxlsx::write.xlsx(new_parameters_DFAA, file = "PBPP_RESULT/new_parameters.xlsx")
    message("ℹ️Parameter file from this optimization has been generated.")
    openxlsx::write.xlsx(new_initial_state_DFAA, file = "PBPP_RESULT/new_initial_state.xlsx")
    message("ℹ️Initial state file from this optimization has been generated.")
    
    #--- New code: Save predicted results ---
    cuRrent_TimE <- format(Sys.time(), "%Y%m%d_%H%M%S")
    
    # Generate filename for predicted solution
    predicted_solution_fname <- generate_filename(
      user_time, user_var, cuRrent_TimE, 
      "Predicted_Solution", "csv"
    )
    
    # Save predicted solution to CSV
    write.csv(
      final_result$predicted_solution,
      file.path(user_dir, predicted_solution_fname),
      row.names = FALSE
    )
    
    # Save initial state configurations
    write.table(
      initial_state,
      file.path("PBPP_RESULT", "initial_state_config.txt"),
      sep = "=",
      row.names = FALSE,
      col.names = FALSE
    )
    write.table(
      new_initial_state,
      file.path("PBPP_RESULT", "new_initial_state_config.txt"),
      sep = "=",
      row.names = FALSE,
      col.names = FALSE
    )
    
    #--- Generate log file ---
    manifest_path <- file.path(user_dir, "manifest.txt")
    
    # Define formatting function for key-value pairs
    format_key_value <- function(data, indent = 2) {
      spaces <- paste(rep(" ", indent), collapse = "")
      entries <- sapply(names(data), function(key) {
        sprintf("%s%s = %.14f", spaces, key, data[[key]])
      })
      paste(entries, collapse = "\n")
    }
    
    # Construct log content
    manifest_content <- c(
      "=== Experiment Log ===",
      paste("Time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
      paste("Time Point:", user_time, "index"),
      paste("Modified Variable:", user_var, "(", user_value, ")"),
      "\n[Parameters]",
      format_key_value(parameters),
      "\n[Initial State]",
      format_key_value(initial_state),
      "\n[Modified Parameters]",
      format_key_value(final_result$new_parameters),
      "\n[Modified Initial State]",
      format_key_value(final_result$new_initial_state),
      "\n[Generated Files]",
      predicted_solution_fname
    )
    
    # Write log to file
    writeLines(manifest_content, manifest_path)    
    
    # Helper function to append filenames to log
    appendFile <- function(filename) {
      file.append(manifest_path, paste("\n", filename, sep = ""))
    }
    
    # Nested function for main menu loop
    REPEAT <- function() {
      repeat {
        # Stop parallel clusters if they exist
        if (requireNamespace("BiocParallel", quietly = TRUE)) {
          BiocParallel::bpstop()
        }
        disableWGCNAThreads()
        
        # Display model information and evaluation results
        cat(model_type, "model prediction completed.\n")
        cat(model_type, "is the currently used model type.\n")
        cat("================ Evaluation Results ================\n")
        cat(sprintf("Advantage Score: %.14f \n", final_result$metrics$advantage_score))
        message(
          "==== Score Interpretation ====\n",
          "1. Calculation Logic: Average of reciprocals of standardized Mean Squared Error (MSE) for each biomass variable;\n",
          "2. Value Meaning: Higher score → smaller deviation between model predictions and original solutions (better fitting effect);\n",
          "3. Standardization Method: MSE divided by the square of the maximum value of the original variable to eliminate differences in biomass magnitude;\n",
          "4. Objectivity Guarantee: Equal-weight averaging avoids false advantages caused by subjective weight assignment;\n",
          "5. Dynamic Characteristic: No full-score restriction; score can be infinitely improved as error decreases, accurately reflecting optimization progress."
        )
        cat(sprintf("Parameter Shift: %.14f (Euclidean Distance)\n", final_result$metrics$parameter_shift))
        cat(sprintf("Initial State Shift: %.14f (Euclidean Distance)\n", final_result$metrics$initial_state_shift))
        
        # Display main menu options
        cat("\nPlease select an operation:\n",
            "1. Save key files of analysis progress\n",
            "2. Import wet experiment data table for iterative optimization\n",
            "3. Proceed to next round of CFS_BHDS_AS optimization\n",
            "4. Exit\n",
            "5. Parameter equation explanation\n",
            "6. Export validation data\n",
            "7. Generate model parameter optimization history curve plot\n",
            "8. Generate initial state optimization history curve plot\n",
            "9. Switch model type\n",
            "10. Generate relative error iteration curve plot between predictions and measurements\n")
        choice <- readline(prompt = "> ")
        
        # Handle menu selection
        switch(choice,
               "1" = {
                 # Save trajectory plots if in automatic mode
                 if (ASD == "A" || ASD == "a") {
                   orig_sol <- final_result$original_solution
                   pred_sol <- final_result$predicted_solution
                   
                   # Calculate squared error
                   orig_solDFS <- as.data.frame(orig_sol)
                   orig_solDF <- orig_solDFS[, 2:ncol(orig_solDFS)]
                   
                   pred_solDFS <- as.data.frame(pred_sol)
                   pred_solDF <- pred_solDFS[, 2:ncol(pred_solDFS)]
                   
                   error_df <- (orig_solDF - pred_solDF)^2
                   error_sol <- cbind(orig_solDFS$time, error_df)
                   colnames(error_sol)[1] <- "time"
                   
                   cuRrent_TimE <- format(Sys.time(), "%Y%m%d_%H%M%S")
                   
                   # Plot and save squared error trajectory
                   plot_all_trajectories(Type = paste0("Squared_Error ", user_var),
                                         error_sol, 
                                         paste0("squared error of ", user_var, "_", user_time), 
                                         paste0(user_var, "_", user_time),
                                         user_dir)
                   appendFile(paste0(" ", user_var, "_", user_time, "_trajectories_", cuRrent_TimE, ".pdf"))
                   
                   # Plot and save original solution trajectory
                   plot_all_trajectories(Type = paste0("Last ", user_var),
                                         final_result$original_solution, 
                                         paste0("Last ", user_var, "_", user_time), 
                                         paste0(user_var, "_", user_time),
                                         user_dir)
                   appendFile(paste0(" ", user_var, "_", user_time, "_trajectories_", cuRrent_TimE, ".pdf"))
                   
                   # Plot and save predicted solution trajectory
                   plot_all_trajectories(Type = paste0("Predicted", user_var),
                                         final_result$predicted_solution, 
                                         paste0("Predicted ", user_var, "_", user_time), 
                                         paste0(user_var, "_", user_time),
                                         user_dir)
                   appendFile(paste0(" ", user_var, "_", user_time, "_trajectories_", cuRrent_TimE, ".pdf"))
                 } else {
                   message("No objects available for saving.")
                 }
               },
               "10" = {
                 # Generate relative error iteration plot if data exists
                 if (is.null(new_PI_LIST)) {
                   message("No objects available for saving.")
                 } else {
                   if (ASD == "A" || ASD == "a") {
                     RGCCEV_plot(new_PI_LIST$VALUE_POINTS, user_dir, user_var)
                   } else {
                     message("No objects available for saving.")
                   }
                 }
               },
               "3" = return(NEXT_ROUND(Auto = NULL, final_result = NULL)),
               "4" = return(quit(save = "default")),
               "5" = {
                 # Load and run equation explanation function
                 load("ODE files/eq_explanations_FUN.Rdata")
                 eq_explanations_FUN()
               },     
               "6" = {
                 # Export validation data if in valid mode
                 if (ASD == "A" || ASD == "a" || ASD == "ASD") {
                   cat("\n=== Export Validation Data ===\n")
                   cat("Select the type of data to export (enter ID):\n",
                       "1. Original data\n",
                       "2. Predicted data\n",
                       "3. Return to main menu\n")
                   export_choice <- readline(prompt = "> ")
                   
                   switch(export_choice,
                          "1" = {
                            # Generate standardized filename for original data
                            fname <- generate_filename(
                              t_point = user_time,
                              selected_var = user_var,
                              new_value = user_value,
                              description = "Validation_Original_Data",
                              ext = "csv"
                            )
                            fname <- fname[2]
                            fname <- paste(fname, collapse = "_")
                            
                            # Save original data to CSV
                            write.csv(final_result$original_solution, 
                                      file.path(user_dir, fname),
                                      row.names = FALSE)
                            cat("Original data exported successfully\n")
                            appendFile(fname)
                          },
                          "2" = {
                            # Generate standardized filename for predicted data
                            fname <- generate_filename(
                              t_point = user_time,
                              selected_var = user_var,
                              new_value = user_value,
                              description = "Validation_Predicted_Data",
                              ext = "csv"
                            )
                            fname <- fname[2]
                            fname <- paste(fname, collapse = "_")
                            
                            # Save predicted data to CSV
                            write.csv(final_result$predicted_solution, 
                                      file.path(user_dir, fname),
                                      row.names = FALSE)
                            cat("Predicted data exported successfully\n")
                            appendFile(fname)
                          },
                          "3" = return(break)
                   )
                 } else {
                   message("No objects available for saving.")
                 }
               },
               "7" = {
                 # Generate parameter optimization history plot if data exists
                 if (is.null(new_PI_LIST)) {
                   message("No objects available for saving.")
                 } else {
                   if (ASD == "A" || ASD == "a" || ASD == "ASD") {
                     CHANGE_PP_Plot_FUN(new_PI_LIST$CHANGE_PP, user_dir, user_var)
                   } else {
                     message("No objects available for saving.")
                   }
                 }
               },
               "8" = {
                 # Generate initial state optimization history plot if data exists
                 if (is.null(new_PI_LIST)) {
                   message("No objects available for saving.")
                 } else {
                   if (ASD == "A" || ASD == "a" || ASD == "ASD") {
                     CHANGE_IS_Plot_FUN(new_PI_LIST$CHANGE_IS, user_dir, user_var)
                   } else if (is.null(new_PI_LIST)) {
                     message("No objects available for saving.")
                   }
                 }
               },
               "9" = {
                 # Switch model type (biochemical/physical)
                 cat("\nPlease select model type:\n",
                     "1. Biochemical model (recommended for biological systems)\n",
                     "2. Physical model (time reversal experiments)\n")
                 
                 repeat {
                   model_choice <- readline(prompt = "> ")
                   if (model_choice %in% c("1", "2")) {
                     new_model_type <- ifelse(model_choice == "1", "biochemical", "physical")
                     if (new_model_type != model_type) {
                       model_type <- new_model_type
                       cat("Model type switched to:", model_type, "\n")
                       # Re-initialize simulation with new model type
                       cat("Re-initializing simulation...\n")
                       tbpp_result <- TBPP_CUBE(initial_state, parameters, times, model_type, Next_Parameters = Next_Parameters)
                     }
                     break
                   }
                   cat("Error: Please enter 1 or 2\n")
                 }
               },
               "2" = return(NEXT_ROUND(Auto = "Auto", final_result = final_result)),
               "#Redundant but potentially useful option 11" = return(initialization()),
               cat("Invalid selection\n")
        )
      }
      REPEAT()
    }
    REPEAT()
    
    # Extract final solution components
    solution <- orig_result$solution
    backward_solution <- orig_result$backward_solution
    interp_funs <- orig_result$interp_funs
    initial_state <- orig_result$initial_state
    parameters <- orig_result$parameters
    Auto = NULL
    Exp_DF = NULL
    
    # Re-enter interactive menu with updated results
    final_result <- interactive_menu(orig_result, Auto = NULL, Exp_DF = NULL)
  }
  solution <- orig_result$solution
  backward_solution <- orig_result$backward_solution
  interp_funs <- orig_result$interp_funs
  initial_state <- orig_result$initial_state
  parameters <- orig_result$parameters
  Auto = NULL
  Exp_DF = NULL
  final_result <- interactive_menu(orig_result,Auto = NULL,Exp_DF = NULL)
}

save(CFS_BHDS_AS,file = "CFS_BHDS_AS.Rdata")
CFS_BHDS_AS()

