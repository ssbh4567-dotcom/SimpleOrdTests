#' Mean-Based Test for Simple Ordered Alternatives
#'
#' Implements a parametric bootstrap mean-based test for detecting
#' monotone increasing alternatives in a heteroscedastic one-way
#' ANOVA model. The test statistic is constructed as the average of
#' standardized adjacent mean differences.
#'
#' @export
#' @param num_datasets Integer specifying the number of groups.
#' @param n A numeric vector of sample sizes for each group.
#' @param mu A numeric vector of group sample means.
#' @param sddv A numeric vector of group sample standard deviations.
#' @param significance_level A numeric value between 0 and 1 specifying
#'   the significance level (e.g., \code{0.05}).
#' @param num_boot Number of bootstrap replications used to estimate
#'   the critical value (default = \code{100000}).
#' @param seed Optional random seed for reproducibility.
#'
#' @return A character string containing:
#' \itemize{
#'   \item Bootstrap critical value
#'   \item Observed mean-based test statistic
#'   \item Bootstrap-based p-value
#'   \item Test decision
#' }
#'
#' @details
#' The hypotheses are defined as
#' \deqn{
#' H_0: \mu_1 = \mu_2 = \cdots = \mu_k
#' \quad \text{versus} \quad
#' H_1: \mu_1 \le \mu_2 \le \cdots \le \mu_k,
#' }
#' with at least one strict inequality under the alternative.
#'
#' The test statistic is defined as
#' \deqn{
#' T_{Mean} = \frac{1}{k-1}\sum_{i=1}^{k-1}
#' \frac{\bar X_{i+1}-\bar X_i}
#' {\sqrt{S_{i+1}^2/n_{i+1}+S_i^2/n_i}}.
#' }
#'
#' Bootstrap samples are generated from
#' \eqn{N(0,S_i^2)} independently for each group, and
#' critical values are obtained from the empirical distribution
#' of the bootstrap test statistic.
#'
#' @importFrom stats rnorm var quantile qchisq
#' @importFrom Iso pava
#' @author Subha Halder
#'
#' @examples
#' n <- c(20, 20, 20)
#' mu <- c(0, 0.5, 1)
#' sddv <- c(1, 1.2, 1.5)
#'
#' # Quick illustration (small bootstrap size)
#' Mean_Simp_Ord_test(
#'   num_datasets = 3,
#'   n = n,
#'   mu = mu,
#'   sddv = sddv,
#'   significance_level = 0.05,
#'   num_boot = 1000
#' )
#'
#' \donttest{
#' Mean_Simp_Ord_test(
#'   num_datasets = 3,
#'   n = n,
#'   mu = mu,
#'   sddv = sddv,
#'   significance_level = 0.05,
#'   num_boot = 100000
#' )
#' }



Mean_Simp_Ord_test <- function(num_datasets, n, mu, sddv,
                               significance_level,
                               num_boot = 100000,
                               seed = 123) {

  set.seed(seed)

  obs_means <- mu
  obs_vars  <- sddv^2

  ## Observed test statistic
  D_obs_vec <- sapply(1:(num_datasets - 1), function(i) {
    (obs_means[i + 1] - obs_means[i]) /
      sqrt((obs_vars[i + 1] / n[i + 1]) + (obs_vars[i] / n[i]))
  })
  D_obs <- mean(D_obs_vec)

  ## Bootstrap distribution
  D_star <- numeric(num_boot)

  for (b in 1:num_boot) {

    boot_means <- numeric(num_datasets)
    boot_vars  <- numeric(num_datasets)

    for (j in 1:num_datasets) {
      xstar <- rnorm(n = n[j], mean = 0, sd = sqrt(obs_vars[j]))
      b_mean <- sum(xstar) / n[j]
      boot_means[j] <- b_mean
      boot_vars[j]  <- sum((xstar - b_mean)^2) / (n[j] - 1)
    }

    adj_stats <- sapply(1:(num_datasets - 1), function(i) {
      (boot_means[i + 1] - boot_means[i]) /
        sqrt((boot_vars[i + 1] / n[i + 1]) + (boot_vars[i] / n[i]))
    })

    D_star[b] <- mean(adj_stats)
  }

  ## Critical value and p-value
  critical_value <- quantile(D_star, probs = 1 - significance_level)
  p_value <- mean(D_star >= D_obs)

  reject <- (p_value <= significance_level)
  result <- ifelse(reject, "Reject H0", "Do not reject H0")

  return(paste(
    "Critical value:", as.numeric(critical_value),
    "; Mean-Based Test statistic:", D_obs,
    "; p-value:", p_value,
    "; Result:", result
  ))
}


#' Trend-Based Test for Simple Ordered Alternatives
#'
#' Implements a parametric bootstrap trend-based test for detecting
#' monotone increasing alternatives in a heteroscedastic one-way
#' ANOVA model. The test statistic is constructed using a linear
#' contrast of group means with increasing weights.
#'
#' @export
#' @param num_datasets Integer specifying the number of groups.
#' @param n A numeric vector of sample sizes for each group.
#' @param mu A numeric vector of group means.
#' @param sddv A numeric vector of group standard deviations.
#' @param significance_level A numeric value between 0 and 1 specifying
#'   the significance level (e.g., \code{0.05}).
#' @param num_boot Number of bootstrap replications used to estimate
#'   the critical value (default = \code{100000}).
#' @param seed Optional random seed for reproducibility.
#'
#' @return A character string containing:
#' \itemize{
#'   \item Bootstrap critical value
#'   \item Observed trend-based test statistic
#'   \item Bootstrap-based p-value
#'   \item Test decision
#' }
#'
#' @details
#' The hypotheses are defined as
#' \deqn{
#' H_0: \mu_1 = \mu_2 = \cdots = \mu_k
#' \quad \text{versus} \quad
#' H_1: \mu_1 \le \mu_2 \le \cdots \le \mu_k,
#' }
#' with at least one strict inequality under the alternative.
#'
#' The trend-based test statistic is defined as
#' \deqn{
#' T_{Trend} =
#' \frac{\sum_{i=1}^k c_i \bar X_i}
#' {\sqrt{\sum_{i=1}^k c_i^2 S_i^2 / n_i}},
#' }
#' where c_i = 2i - (k+1) for i = 1,\ldots,k.
#'
#' Bootstrap samples are generated from
#' \eqn{N(0,S_i^2)} independently for each group, and
#' critical values are obtained from the empirical distribution
#' of the bootstrap test statistic.
#'
#' @importFrom stats rnorm var quantile qchisq
#' @importFrom Iso pava
#'
#' @author Subha Halder
#'
#' @examples
#' n <- c(20, 20, 20)
#' mu <- c(0, 0.5, 1)
#' sddv <- c(1, 1.2, 1.5)
#'
#' # Quick illustration (small bootstrap size)
#' Trend_Simp_Ord_test(
#'   num_datasets = 3,
#'   n = n,
#'   mu = mu,
#'   sddv = sddv,
#'   significance_level = 0.05,
#'   num_boot = 1000
#' )
#'
#' \donttest{
#' Trend_Simp_Ord_test(
#'   num_datasets = 3,
#'   n = n,
#'   mu = mu,
#'   sddv = sddv,
#'   significance_level = 0.05,
#'   num_boot = 100000
#' )
#' }

Trend_Simp_Ord_test <- function(num_datasets, n, mu, sddv,
                                significance_level,
                                num_boot = 100000,
                                seed = 123) {

  set.seed(seed)

  ## ---- Linear contrast coefficients ----
  k <- num_datasets
  cvec <- seq(-(k - 1), (k - 1), by = 2)

  ## ---- Observed quantities (from sample) ----
  obs_means <- mu
  obs_vars  <- sddv^2
  obs_vars[obs_vars <= 0] <- 1e-8

  denom_obs <- sqrt(sum(cvec^2 * obs_vars / n))
  T_obs <- sum(cvec * obs_means) / denom_obs

  ## ---- Bootstrap distribution ----
  T_star <- numeric(num_boot)

  for (b in 1:num_boot) {

    boot_means <- numeric(k)
    boot_vars  <- numeric(k)

    for (j in 1:k) {
      xstar <- rnorm(n = n[j], mean = 0, sd = sqrt(obs_vars[j]))
      b_mean <- sum(xstar) / n[j]
      boot_means[j] <- b_mean
      boot_vars[j]  <- sum((xstar - b_mean)^2) / (n[j] - 1)
    }

    boot_vars[boot_vars <= 0] <- 1e-8

    denom_star <- sqrt(sum(cvec^2 * boot_vars / n))
    T_star[b] <- sum(cvec * boot_means) / denom_star
  }

  ## ---- Critical value and p-value ----
  critical_value <- quantile(T_star, probs = 1 - significance_level)
  p_value <- mean(T_star >= T_obs)

  ## ---- Decision ----
  reject <- (p_value <= significance_level)
  result <- ifelse(reject, "Reject H0", "Do not reject H0")

  return(paste(
    "Critical value:", as.numeric(critical_value),
    "; Trend-Based Test statistic:", T_obs,
    "; p-value:", p_value,
    "; Result:", result
  ))
}



#' Modified Mean-Based Test for Simple Ordered Alternatives
#'
#' Implements a parametric bootstrap modified mean-based test for detecting
#' monotone increasing alternatives in a heteroscedastic one-way
#' ANOVA model. The test statistic is constructed as the average of
#' standardized adjacent mean differences using Restricted Maximum Likelihood
#' Estimates (RMLE) rather than raw sample estimates.
#'
#' @export
#' @param num_datasets Integer specifying the number of groups.
#' @param n A numeric vector of sample sizes for each group.
#' @param mean A numeric vector of group sample means.
#' @param sd A numeric vector of group sample standard deviations.
#' @param num_boot Number of bootstrap replications used to estimate
#'   the critical value (default = \code{100000}).
#' @param alpha A numeric value between 0 and 1 specifying
#'   the significance level (default = \code{0.05}).
#' @param seed Optional random seed for reproducibility (default = \code{123}).
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{test_statistic}: The observed modified mean-based test statistic.
#'   \item \code{critical_value}: The bootstrap critical value.
#'   \item \code{p_value}: The bootstrap-based p-value.
#'   \item \code{reject}: A logical value indicating whether the null hypothesis is rejected.
#' }
#'
#' @details
#' The hypotheses are defined as
#' \deqn{
#' H_0: \mu_1 = \mu_2 = \cdots = \mu_k
#' \quad \text{versus} \quad
#' H_1: \mu_1 \le \mu_2 \le \cdots \le \mu_k,
#' }
#' with at least one strict inequality under the alternative.
#'
#' Unlike the standard mean-based test, this modified test statistic utilizes
#' Restricted Maximum Likelihood Estimates (RMLE) obtained under the alternative
#' hypothesis space. The test statistic is defined as
#' \deqn{
#' T_{ModMean} = \frac{1}{k-1}\sum_{i=1}^{k-1}
#' \frac{\tilde{\mu}_{i+1}-\tilde{\mu}_i}
#' {\sqrt{\tilde{\sigma}_{i+1}^2/n_{i+1}+\tilde{\sigma}_i^2/n_i}}.
#' }
#' where \eqn{\tilde{\mu}_i} and \eqn{\tilde{\sigma}_i^2} denote the RMLEs for the
#' \eqn{i}-th group mean and variance, respectively.
#'
#' Bootstrap samples are generated from \eqn{N(0,\sigma_i^2)} independently for
#' each group, and critical values are obtained from the empirical distribution
#' of the bootstrap test statistic.
#'
#' \emph{Note:} This function relies on the external helper function
#' \code{LRT_H1_new_summary()} to compute the restricted maximum likelihood estimates.
#'
#' @importFrom stats rnorm var quantile qchisq
#' @importFrom Iso pava
#'
#' @author Subha Halder
#'
#' @examples
#' \dontrun{
#' n <- c(20, 20, 20)
#' mean <- c(0, 0.5, 1)
#' sd <- c(1, 1.2, 1.5)
#'
#' # Quick illustration (small bootstrap size)
#' Mod_Mean_Simp_Ord_test(
#'   num_datasets = 3,
#'   n = n,
#'   mean = mean,
#'   sd = sd,
#'   num_boot = 1000,
#'   alpha = 0.05
#' )
#'
#' # Full precision
#' Mod_Mean_Simp_Ord_test(
#'   num_datasets = 3,
#'   n = n,
#'   mean = mean,
#'   sd = sd,
#'   num_boot = 100000,
#'   alpha = 0.05
#' )
#' }

Mod_Mean_Simp_Ord_test <- function(num_datasets, n, mu, sddv,
                                   significance_level,
                                   num_boot = 100000,
                                   seed = 123) {

  ## Helper function for Restricted Maximum Likelihood Estimates
  LRT_H1_new_summary <- function(n, initial_mu, initial_var) {
    mu0 <- initial_mu
    var0 <- initial_var
    w0 <- n / var0

    repeat {
      new_mu0 <- pava(initial_mu, w0)

      new_var0 <- initial_var + (initial_mu - new_mu0)^2
      new_w0 <- n / new_var0

      if (max(abs(new_mu0 - mu0)) <= 0.0000001) {
        mu0 <- new_mu0
        var0 <- new_var0
        break
      }

      w0 <- new_w0
      mu0 <- new_mu0
      var0 <- new_var0
    }

    return(list(mu0, var0))
  }

  set.seed(seed)

  obs_mu <- mu
  obs_var <- (sddv^2) * (n - 1) / n

  ## Observed RMLE parameters
  RMLE_Simple <- LRT_H1_new_summary(n = n, initial_mu = obs_mu, initial_var = obs_var)
  RMLE_Simple_mu <- RMLE_Simple[[1]]
  RMLE_Simple_var <- RMLE_Simple[[2]]

  ## Observed test statistic
  D_obs_vec <- sapply(1:(num_datasets - 1), function(i) {
    (RMLE_Simple_mu[i + 1] - RMLE_Simple_mu[i]) /
      sqrt((RMLE_Simple_var[i + 1] / n[i + 1]) + (RMLE_Simple_var[i] / n[i]))
  })
  D_obs <- mean(D_obs_vec)

  ## Bootstrap distribution
  D_star <- numeric(num_boot)

  for (b in 1:num_boot) {

    boot_mu <- numeric(num_datasets)
    boot_var <- numeric(num_datasets)

    for (j in 1:num_datasets) {
      xstar <- rnorm(n = n[j], mean = 0, sd = sddv[j])
      boot_mu[j] <- mean(xstar)
      boot_var[j] <- sum((xstar - boot_mu[j])^2) / n[j]
    }

    # Pass the summaries to the LRT function
    boot_RMLES <- LRT_H1_new_summary(n = n, initial_mu = boot_mu, initial_var = boot_var)
    boot_RMLES_mu <- boot_RMLES[[1]]
    boot_RMLES_var <- boot_RMLES[[2]]

    adj_stats <- sapply(1:(num_datasets - 1), function(i) {
      (boot_RMLES_mu[i + 1] - boot_RMLES_mu[i]) /
        sqrt((boot_RMLES_var[i + 1] / n[i + 1]) + (boot_RMLES_var[i] / n[i]))
    })

    D_star[b] <- mean(adj_stats)
  }

  ## Critical value and p-value
  critical_value <- quantile(D_star, probs = 1 - significance_level)
  p_value <- mean(D_star >= D_obs)

  reject <- (p_value <= significance_level)
  result <- ifelse(reject, "Reject H0", "Do not reject H0")

  return(paste(
    "Critical value:", as.numeric(critical_value),
    "; Modified Mean-Based Test statistic:", D_obs,
    "; p-value:", p_value,
    "; Result:", result
  ))
}

#' Modified Trend-Based Test for Simple Ordered Alternatives
#'
#' Implements a parametric bootstrap modified trend-based test for detecting
#' monotone increasing alternatives in a heteroscedastic one-way
#' ANOVA model. The test statistic is constructed using a linear
#' contrast of group means with increasing weights, utilizing Restricted
#' Maximum Likelihood Estimates (RMLE) rather than raw sample estimates.
#'
#' @export
#' @param num_datasets Integer specifying the number of groups.
#' @param n A numeric vector of sample sizes for each group.
#' @param mean A numeric vector of group sample means.
#' @param sd A numeric vector of group sample standard deviations.
#' @param num_boot Number of bootstrap replications used to estimate
#'   the critical value (default = \code{100000}).
#' @param alpha A numeric value between 0 and 1 specifying
#'   the significance level (default = \code{0.05}).
#' @param seed Optional random seed for reproducibility (default = \code{123}).
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{test_statistic}: The observed modified trend-based test statistic.
#'   \item \code{critical_value}: The bootstrap critical value.
#'   \item \code{p_value}: The bootstrap-based p-value.
#'   \item \code{reject}: A logical value indicating whether the null hypothesis is rejected.
#' }
#'
#' @details
#' The hypotheses are defined as
#' \deqn{
#' H_0: \mu_1 = \mu_2 = \cdots = \mu_k
#' \quad \text{versus} \quad
#' H_1: \mu_1 \le \mu_2 \le \cdots \le \mu_k,
#' }
#' with at least one strict inequality under the alternative.
#'
#' Unlike the standard trend-based test, this modified test statistic utilizes
#' Restricted Maximum Likelihood Estimates (RMLE) obtained under the alternative
#' hypothesis space. The modified trend-based test statistic is defined as
#' \deqn{
#' T_{ModTrend} =
#' \frac{\sum_{i=1}^k c_i \tilde{\mu}_i}
#' {\sqrt{\sum_{i=1}^k c_i^2 \tilde{\sigma}_i^2 / n_i}},
#' }
#' where \eqn{c_i = 2i - (k+1)} for \eqn{i = 1,\ldots,k}, and \eqn{\tilde{\mu}_i}
#' and \eqn{\tilde{\sigma}_i^2} denote the RMLEs for the \eqn{i}-th group mean
#' and variance, respectively.
#'
#' Bootstrap samples are generated from \eqn{N(0,\tilde{\sigma}_i^2)} independently
#' for each group, using the restricted variance estimates. Critical values are
#' obtained from the empirical distribution of the bootstrap test statistic.
#'
#' \emph{Note:} This function relies on the external helper function
#' \code{LRT_H1_new_summary()} to compute the restricted maximum likelihood estimates.
#'
#' @importFrom stats rnorm var quantile qchisq
#' @importFrom Iso pava
#'
#' @author Subha Halder
#'
#' @examples
#' \dontrun{
#' n <- c(20, 20, 20)
#' mean <- c(0, 0.5, 1)
#' sd <- c(1, 1.2, 1.5)
#'
#' # Quick illustration (small bootstrap size)
#' Mod_Trend_Simp_Ord_test(
#'   num_datasets = 3,
#'   n = n,
#'   mean = mean,
#'   sd = sd,
#'   num_boot = 1000,
#'   alpha = 0.05
#' )
#'
#' # Full precision
#' Mod_Trend_Simp_Ord_test(
#'   num_datasets = 3,
#'   n = n,
#'   mean = mean,
#'   sd = sd,
#'   num_boot = 100000,
#'   alpha = 0.05
#' )
#' }


Mod_Trend_Simp_Ord_test <- function(num_datasets, n, mu, sddv,
                                    significance_level,
                                    num_boot = 100000,
                                    seed = 123) {

  ## Helper function for Restricted Maximum Likelihood Estimates
  LRT_H1_new_summary <- function(n, initial_mu, initial_var) {
    # Initialize using the provided summary statistics
    mu0 <- initial_mu
    var0 <- initial_var
    w0 <- n / var0

    repeat {
      new_mu0 <- pava(initial_mu, w0)

      new_var0 <- initial_var + (initial_mu - new_mu0)^2
      new_w0 <- n / new_var0

      if (max(abs(new_mu0 - mu0)) <= 0.0000001) {
        mu0 <- new_mu0
        var0 <- new_var0
        break  # Exit the loop
      }

      w0 <- new_w0
      mu0 <- new_mu0
      var0 <- new_var0
    }

    return(list(mu0, var0))
  }

  set.seed(seed)

  obs_mu <- mu
  obs_var <- (sddv^2) * (n - 1) / n  # Match the n-denominator logic for the LRT function

  k <- num_datasets

  ## ---- Linear contrast coefficients ----
  cvec <- seq(-(k - 1), (k - 1), by = 2)

  ## ---- Calculate observed RMLE parameters ----
  RMLE_Trend <- LRT_H1_new_summary(n = n, initial_mu = obs_mu, initial_var = obs_var)
  xbar_obs <- RMLE_Trend[[1]]
  s2_obs <- RMLE_Trend[[2]]

  ## ---- Variance guard and observed test statistic ----
  s2_obs[s2_obs <= 0] <- 1e-8

  denom_obs <- sqrt(sum(cvec^2 * s2_obs / n))
  T_obs <- sum(cvec * xbar_obs) / denom_obs

  ## ---- Bootstrap distribution ----
  T_star <- numeric(num_boot)

  for (b in 1:num_boot) {

    boot_mu <- numeric(k)
    boot_var <- numeric(k)

    for (j in 1:k) {
      # Note: alpha_Trend_sim_ord_robust used the restricted variance (s2_obs)
      # to generate the bootstrap sample, so we mirror that exactly here.
      xstar <- rnorm(n = n[j], mean = 0, sd = sqrt(s2_obs[j]))

      boot_mu[j] <- mean(xstar)
      boot_var[j] <- sum((xstar - boot_mu[j])^2) / n[j]
    }

    # Pass the summaries to the LRT function
    boot_RMLE <- LRT_H1_new_summary(n = n, initial_mu = boot_mu, initial_var = boot_var)
    boot_RMLE_mu <- boot_RMLE[[1]]
    boot_RMLE_var <- boot_RMLE[[2]]

    # Variance guard for bootstrap
    boot_RMLE_var[boot_RMLE_var <= 0] <- 1e-8

    # Calculate the restricted test statistic for this bootstrap iteration
    denom_star <- sqrt(sum(cvec^2 * boot_RMLE_var / n))
    T_star[b] <- sum(cvec * boot_RMLE_mu) / denom_star
  }

  ## ---- Critical value and p-value ----
  critical_value <- quantile(T_star, probs = 1 - significance_level)
  p_value <- mean(T_star >= T_obs)

  ## ---- Decision ----
  reject <- (p_value <= significance_level)
  result <- ifelse(reject, "Reject H0", "Do not reject H0")

  return(paste(
    "Critical value:", as.numeric(critical_value),
    "; Modified Trend-Based Test statistic:", T_obs,
    "; p-value:", p_value,
    "; Result:", result
  ))
}




















