# Observed 24-hour cumulative AAMA (mg) for subject ID
ID = 61
# 1. Verify observed value is finite and non-negative before fitting
obs_time_vik <- c(0, 24)
obs_aama_24h <- as.numeric(AAMA_in_urine_20200909[ID, 2]) *
  as.numeric(total_Urine_day1[ID, 2]) / 1e6
obs_gama_24h <- as.numeric(data_day_1[ID, 3]) *
  as.numeric(total_Urine_day1[ID, 2]) / 1e6

stopifnot(length(obs_aama_24h) == 1, is.finite(obs_aama_24h))

# 2. Residual function using par[1] (safe even if names(par) are stripped)
resid_diet_vik <- function(par) {
  log_d <- par[1]
  if (!is.finite(log_d)) return(1e4)
  
  # Clamp log_dose to a physically plausible range to prevent ODE overflow
  log_d_clamped <- max(min(log_d, log(1e4)), log(1e-9))
  dose_mg <- exp(log_d_clamped)
  
  event_df <- data.frame(
    var = "m_AA_dose",
    method = "add",
    time = 0,
    value = dose_mg
  )
  
  sol <- tryCatch(
    ode(
      y = yini,
      times = obs_time_vik,
      func = PBPKmodelAA,
      parms = params,
      events = list(data = event_df),
      method = "lsoda",
      rtol = 1e-6,
      atol = 1e-8
    ),
    error = function(e) NULL
  )
  
  if (is.null(sol) || nrow(sol) != length(obs_time_vik)) {
    return(1e4)
  }
  
  pred_aama_24h <- sol[2, "m_AAMA"]
  if (!is.finite(pred_aama_24h)) {
    return(1e4)
  }
  
  res <- pred_aama_24h - obs_aama_24h
  if (!is.finite(res)) return(1e4)
  res
}

# 3. Fit with explicit lower/upper bounds on log_dose
init_dose_mg <- 0.5 * BW / 1000
start_par <- c(log_dose = log(init_dose_mg))

fit_vik <- nls.lm(
  par = start_par,
  lower = c(log_dose = log(1e-8)),
  upper = c(log_dose = log(1e3)),
  fn = resid_diet_vik,
  control = nls.lm.control(maxiter = 200, ftol = 1e-10, ptol = 1e-10)
)

est_dose_vik_mg <- exp(fit_vik$par[1])
est_dose_vik_ug_per_kg <- (est_dose_vik_mg * 1000) / BW

cat(sprintf("ID %s - Estimated dose: %.6f mg (%.4f ug/kg BW)\n",
            as.character(ID), est_dose_vik_mg, est_dose_vik_ug_per_kg))
cat(sprintf("Final residual: %.6e | Message: %s\n",
            resid_diet_vik(fit_vik$par), fit_vik$message))

