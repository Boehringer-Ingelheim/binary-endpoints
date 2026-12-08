compute_suissa_shuster <- function(pars) {

  # Extract arguments
  data <- pars$data
  treatment <- pars$treatment
  response <- pars$response
  alpha <- pars$alpha

  # Perform test
  sst_data <- data |>
    mutate(across({{ response }}, \(x) factor(x, levels = c(0,1)))) |>
    dplyr::select({{ treatment }}, {{ response }}) |>
    table()
  sst <- Exact::exact.test(
    sst_data,
    model = "Binomial",
    method = "z-pooled",
    alternative = "two.sided",
    to.plot = FALSE,
    conf.int = TRUE,
    conf.level = (1 - alpha),
    tsmethod = "square"
  )

  # Prepare output
  method <- "suissa-shuster"
  converged <- separation <- sep_z <- NA
  rd_est = ifelse(exists("sst"), sst$estimate, NA_real_)
  rd_se <- NA_real_
  rd_lcl <- ifelse(exists("sst"), sst$conf.int[[1]], NA_real_)
  rd_ucl <- ifelse(exists("sst"), sst$conf.int[[2]], NA_real_)
  rd_pval = ifelse(exists("sst"), sst$p.value, NA_real_)

  # Collect results
  get_results()

}
