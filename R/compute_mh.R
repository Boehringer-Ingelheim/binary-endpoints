compute_mh_sato <- function(pars) {

  # Extract arguments
  data <- pars$data
  treatment <- pars$treatment
  response <- pars$response
  covars <- pars$covars
  alpha <- pars$alpha

  # Perform analysis
  out <- RobinCar::robincar_mh(
    data,
    treatment,
    response,
    covars,
    estimand = "MH",
    ci_type = "Sato"
  )$result

  # Calculate CI
  ucl <- out$estimate + qnorm(1 - alpha / 2) * out$se
  lcl <- out$estimate - qnorm(1 - alpha / 2) * out$se

  # Prepare output
  method <- "MH (Sato)"
  converged <- separation <- sep_z <- NA
  rd_est <- out$estimate
  rd_se <- out$se
  rd_lcl <- lcl
  rd_ucl <- ucl
  rd_pval <- out$`pval (2-sided)`

  # Collect results
  get_results()
}

compute_mh_mgr <- function(pars) {

  # Extract arguments
  data <- pars$data
  treatment <- pars$treatment
  response <- pars$response
  covars <- pars$covars
  alpha <- pars$alpha

  # Perform analysis
  out <- RobinCar::robincar_mh(
    data,
    treatment,
    response,
    covars,
    estimand = "ATE",
    ci_type = "mGR"
  )$result

  # Calculate CI
  ucl <- out$estimate + qnorm(1 - alpha / 2) * out$se
  lcl <- out$estimate - qnorm(1 - alpha / 2) * out$se

  # Prepare output
  method <- "MH (mGR)"
  converged <- separation <- sep_z <- NA
  rd_est <- out$estimate
  rd_se <- out$se
  rd_lcl <- lcl
  rd_ucl <- ucl
  rd_pval <- out$`pval (2-sided)`

  # Collect results
  get_results()
}

compute_mh_klingenberg <- function(pars) {

  # Extract arguments
  data <- pars$data
  treatment <- pars$treatment
  response <- pars$response
  covars <- pars$covars
  alpha <- pars$alpha

  # Perform analysis
  arr <- criskdiff::convert_ipd_to_array(
    data = dplyr::mutate(
      data,
      "{treatment}" := dplyr::recode_factor(
        .data[[treatment]],
        "0" = "1",
        "1" = "0"
      )
    ),
    stratification = covars,
    treatment = treatment,
    endpoint = response
  )

  out <- criskdiff_mh_klingenberg_robust(arr, alpha)

  # Prepare output
  method <- "MH (Klingenberg)"
  converged <- separation <- sep_z <- NA
  rd_est <- ifelse(exists("out"), out[["est"]], NA_real_)
  rd_se <- ifelse(exists("out"), out[["se"]], NA_real_)
  rd_lcl <- ifelse(exists("out"), out[["lcl"]], NA_real_)
  rd_ucl <- ifelse(exists("out"), out[["ucl"]], NA_real_)
  rd_pval <- ifelse(exists("out"),
                    dplyr::if_else(between(0, rd_lcl, rd_ucl), 1, 0),
                    NA_real_)

  # Collect results
  get_results()
}
