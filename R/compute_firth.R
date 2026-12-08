compute_firth_sep <- function (pars) {

  # Extract arguments
  data <- pars$data
  treatment <- pars$treatment
  response <- pars$response
  covars <- pars$covars
  flic <- pars$flic
  alpha <- pars$alpha

  # Step 1: Fit LR to both arms separately
  f <- paste(response, "~ 1", paste("+", covars, collapse = " "))

  fits <- tryCatch(
    {
      fit1 <- logistf::logistf(
        formula = as.formula(f),
        data = data[data[[treatment]] == "1", ],
        flic = flic
      )

      fit0 <- logistf::logistf(
        formula = as.formula(f),
        data = data[data[[treatment]] == "0", ],
        flic = flic
      )

      list(fit1 = fit1, fit0 = fit0)
    },
    error = function(e) NULL
  )

  # If either fit failed, return unsuccessful result
  if (is.null(fits)) {

    method <- "Firth (sep)"
    converged <- FALSE
    separation <- sep_z <- NA
    rd_est <- NA_real_
    rd_se <- NA_real_
    rd_lcl <- NA_real_
    rd_ucl <- NA_real_
    rd_pval <- NA_real_

    return(get_results())
  }

  fit1 <- fits$fit1
  fit0 <- fits$fit0

  # Step 2: Counterfactual Predictions
  pt <- predict(fit1, newdata = data, type = "response")
  pc <- predict(fit0, newdata = data, type = "response")

  # Step 3: Point Estimate
  est <- sum(pt) / length(pt) - sum(pc) / length(pc)

  # Step 4a: Variance (based on Ye et al., 2023)
  pit <- mean(data[[treatment]] == "1")
  pic <- mean(data[[treatment]] == "0")
  srt <- var((data[[response]] - pt)[data[[treatment]] == "1"])
  src <- var((data[[response]] - pc)[data[[treatment]] == "0"])
  Qtt <- cov(data$y[data[[treatment]] == "1"], pt[data[[treatment]] == "1"])
  Qcc <- cov(data$y[data[[treatment]] == "0"], pc[data[[treatment]] == "0"])
  smt <- var(pt)
  smc <- var(pc)
  Qtc <- cov(data[[response]][data[[treatment]] == "1"], pc[data[[treatment]] == "1"])
  Qct <- cov(data[[response]][data[[treatment]] == "0"], pt[data[[treatment]] == "0"])
  Qmu <- cov(pt, pc)

  vtt <- 1 / pit * srt + 2 * Qtt - smt
  vcc <- 1 / pic * src + 2 * Qcc - smc
  vtc <- Qtc + Qct - Qmu

  # Step 4b: Standard error
  se <- sqrt((vtt - 2 * vtc + vcc) / nrow(data))

  # Step 5: Calculate CI
  ucl <- est + qnorm(1 - alpha / 2) * se
  lcl <- est - qnorm(1 - alpha / 2) * se

  # Step 6: Prepare output
  method <- "Firth (sep)"
  converged <- separation <- sep_z <- NA
  rd_est <- est
  rd_se <- se
  rd_lcl <- lcl
  rd_ucl <- ucl
  rd_pval <- 2 * (1 - pnorm(abs(est / se)))

  # Collect results
  get_results()
}


compute_firth_pooled <- function (pars) {

  # Extract arguments
  data <- pars$data
  treatment <- pars$treatment
  response <- pars$response
  covars <- pars$covars
  flic <- pars$flic
  alpha <- pars$alpha

  # Step 1: Fit LR
  f <- paste(response, "~", treatment, paste("+", covars, collapse = " "))
  fit <- logistf::logistf(
    formula = as.formula(f),
    data = data,
    flic = flic
  )

  # Step 2: Counterfactual Predictions
  m1 <- model.matrix(fit, data = data)
  m1[, paste0(treatment, 1)] <- 1
  pt <- t(m1 %*% coef(fit)) |> plogis() |> as.vector()
  m0 <- model.matrix(fit, data = data)
  m0[, paste0(treatment, 1)] <- 0
  pc <- t(m0 %*% coef(fit)) |> plogis() |> as.vector()

  # Step 3: Point Estimate
  est <- sum(pt) / length(pt) - sum(pc) / length(pc)

  # Step 4a: Variance (based on Ye et al., 2023)
  pit <- mean(data[[treatment]] == "1")
  pic <- mean(data[[treatment]] == "0")
  srt <- var((data[[response]] - pt)[data[[treatment]] == "1"])
  src <- var((data[[response]] - pc)[data[[treatment]] == "0"])
  Qtt <- cov(data$y[data[[treatment]] == "1"], pt[data[[treatment]] == "1"])
  Qcc <- cov(data$y[data[[treatment]] == "0"], pc[data[[treatment]] == "0"])
  smt <- var(pt)
  smc <- var(pc)
  Qtc <- cov(data[[response]][data[[treatment]] == "1"], pc[data[[treatment]] == "1"])
  Qct <- cov(data[[response]][data[[treatment]] == "0"], pt[data[[treatment]] == "0"])
  Qmu <- cov(pt, pc)

  vtt <- 1 / pit * srt + 2 * Qtt - smt
  vcc <- 1 / pic * src + 2 * Qcc - smc
  vtc <- Qtc + Qct - Qmu

  # Step 4b: Standard error
  se <- sqrt((vtt - 2 * vtc + vcc) / nrow(data))

  # Step 5: Calculate CI
  ucl <- est + qnorm(1 - alpha / 2) * se
  lcl <- est - qnorm(1 - alpha / 2) * se

  # Step 6: Prepare output
  method <- "Firth (pooled)"
  converged <- separation <- sep_z <- NA
  rd_est <- est
  rd_se <- se
  rd_lcl <- lcl
  rd_ucl <- ucl
  rd_pval <- 2 * (1 - pnorm(abs(est / se)))

  # Collect results
  get_results()
}
