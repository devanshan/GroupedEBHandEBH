set.seed(5)

#### e-BH setup
K = 600
theta = 0.5
delta = 1
n = 50
alpha = 0.05
alpha2 = uniroot(function(y){ y*(1 + log(1/y)) - alpha }, lower=0.00001, upper=alpha)$root
penalty = sum(1 / (1:K))
alpha3 = alpha / penalty

N = 30
GG <- matrix(0, nrow = 4, ncol = 4)
AN <- 0
MFDP <- rep(0, 4)

for (h in 1:N) {
  # Generate null/alt vector
  n_groups <- 20
  experiments_per_group <- 30
  obs_per_experiment <- 50
  total_experiments <- n_groups * experiments_per_group

  is_alt_vector <- rep(0, total_experiments)
  for (g in 11:20) {
    start <- (g - 1) * experiments_per_group + 1
    alt_indices <- sample(start:(start + experiments_per_group - 1), 15)
    is_alt_vector[alt_indices] <- 1
  }

  experiment_matrix <- matrix(NA, nrow = total_experiments, ncol = obs_per_experiment)
  for (i in seq_len(total_experiments)) {
    if (is_alt_vector[i] == 0) {
      experiment_matrix[i, ] <- rnorm(obs_per_experiment, 0, 1)
    } else {
      is_alt_obs <- sample(c(TRUE, FALSE), obs_per_experiment, replace = TRUE)
      experiment_matrix[i, ] <- rnorm(obs_per_experiment, ifelse(is_alt_obs, 1, 0), 1)
    }
  }

  Y <- exp(experiment_matrix * delta - delta^2 / 2)
  B <- is_alt_vector
  pi<-c(rep(1,300),rep(.5,300))
  nonnulls <- sum(B)

  # ReBH function
  ReBH <- function(TE, alpha) {
    TEsort <- sort(TE, decreasing = FALSE)
    for (k in 1:K) {
      if (TEsort[k] >= K / (alpha * (K - k + 1))) {
        return(K - k + 1)
      }
    }
    return(0)
  }

  # Truedis function
  Truedis <- function(TE, alpha, B) {
    TEnB <- rbind(TE, B)
    TEnBsort <- TEnB[, order(TEnB[1, ], decreasing = TRUE)]
    r <- ReBH(TE, alpha)
    if (r == 0) return(0)
    return(sum(TEnBsort[2, 1:r]))
  }

  SC <- matrix(0, K, n)
  RM <- matrix(0, K, n)
  for (j in 1:K) {
    S <- 1
    Sr <- numeric(n)
    for (i in 1:n) {
      S <- S * Y[j, i]
      Sr[i] <- S
      SC[j, i] <- S
      RM[j, i] <- max(Sr[1:i])
    }
  }

  RE <- 0; TE <- rep(0, K); CE <- rep(0, K)
  RH <- 0; TH <- rep(0, K); CH <- rep(0, K)
  RB <- 0; TB <- rep(0, K); CB <- rep(0, K)
  RcB <- 0; TcB <- rep(0, K); CcB <- rep(0, K)

  for (j in 1:K) {
    for (i in 1:n) {
      TE[j] <- SC[j, i]
      CE[j] <- i
      r <- ReBH(TE, alpha)
      if (RE < r) {
        RE <- r
        break
      }
    }
    for (i in 1:n) {
      TH[j] <- SC[j, i] / pi[j]
      CH[j] <- i
      r <- ReBH(TH, alpha)
      if (RH < r) {
        RH <- r
        break
      }
    }
  }

  sCE <- (1 - sum(CE) / (n * K)) * 100
  sCH <- (1 - sum(CH) / (n * K)) * 100

  tdE <- Truedis(TE, alpha, B)
  tdH <- Truedis(TH, alpha, B)

  G <- t(matrix(c(
    RE, sCE, tdE, ((RE - tdE) / max(RE, 1)) * 100,
    RH, sCH, tdH, ((RH - tdH) / max(RH, 1)) * 100,
    RB, 0, 0, 0,
    RcB, 0, 0, 0
  ), nrow = 4))

  colnames(G) <- c("#dis", "RB%", "true", "FDP%")
  rownames(G) <- c("e-BH", "GEBH", "BY", "cBH")

  GG <- GG + G
  AN <- AN + nonnulls
  MFDP <- pmax(MFDP, G[, 4])

  print(h)
}

GG <- t(round(t(GG / N), digits = c(1, 2, 1, 2)))
AN <- AN / N
Para <- t(matrix(t(c("#NN", "K", "n", "N", "mu", "alpha", AN, K, n, N, mu, alpha)), nrow = 6))

GG
library(xtable)
xtable(GG)







