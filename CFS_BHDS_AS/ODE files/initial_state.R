#When modifying, you must comply with:
#1, Only the content in initial_state <- c(...) can be modified.
initial_state <- c(
  P_Mini_CTX = 2, P_pBlue = 1,
  X_PqsR = 0.5, X_lacZ = 0.2, X_gus = 0.1, X_SoxR = 0.1,
  I_PQS = 0.1, I_PYO = 0.05, N = 2.5,
  oNpG_int = 0.0, MuG_int = 0.0,
  Y_lacZ = 0.0, Y_gus = 0.0,
  N_PA = 0.5, N_EC = 0.3, dActive_Y_lacZ = 0.1, dActive_Y_gus = 0.1, dActive_Y_LG = 0.1
)
save(initial_state, file = "ODE files/initial_state.Rdata")