# MTH1077 Group Assignment - Up-and-out put - Eoghan Scanlan and Emma Hopkins
# Group number = 6 -> a = 8

# set.seed(2026)
# Defining all variables
S0 <- 110
V0 <- 0.3
r <- 0.04
xi <- 0.5
theta <- 0.06
kappa <- 1.8
rho <- -0.2

K <- 110

BU <- 130

maturity <- 2

# Brownian motion function
BM <- function(rho, maturity, N, M, antithetic = FALSE) {
  # Define step size
  h <- maturity / N
    
  if (antithetic) {
    # Generate half the number of standard normal random variables needed
    Z1_half <- rnorm(N*M/2)
    Z2_half <- rnorm(N*M/2)
    # Create antithetic pairs
    Z1 <- c(Z1_half, -Z1_half)
    Z2 <- c(Z2_half, -Z2_half)
  } else {
    # Generate 2 vectors of standard normal random variables
    Z1 <- rnorm(N*M)
    Z2 <- rnorm(N*M)
  }

  # Correlated Brownian increments
  W_v <- sqrt(h) * Z1
  W_s <- sqrt(h) * (rho * Z1 + sqrt(1 - rho^2) * Z2)
  # Return brownian increments
  list(W_v = W_v, W_s = W_s)

}

# Euler-Maruyama scheme
# Defining SVEM function to calculate V_t and then S_t within itself.
SVEM <- function(S0, V0, r, xi, theta, kappa, rho, M, N, maturity, antithetic = FALSE) {
  h <- maturity / N

  # Create S and V to calculate concurrently, since the V_t value is needed to
  # Calculate the S_t+1 value
  S_mat <- matrix(NA, nrow = N+1, ncol = M)
  V_mat <- matrix(NA, nrow = N+1, ncol = M)

  S_mat[1, ] <- S0
  V_mat[1, ] <- V0

  # Correlated Brownian increments
  dW <- BM(rho, maturity, N, M, antithetic)
  dWv <- matrix(dW$W_v, nrow = N, ncol = M)
  dWs <- matrix(dW$W_s, nrow = N, ncol = M)

  for (i in 1:N) {
    
    V_i <- V_mat[i, ]
    S_i <- S_mat[i, ]

    # V_pos is V_i if V_i is non-negative, and is 0 if negative
    V_pos <- pmax(V_i, 0)

    V_mat[i+1, ] <- V_i + kappa * (theta - V_i) * h + xi * (V_i^2) * dWv[i, ]

    S_mat[i+1, ] <- S_i + r * S_i * h + sqrt(V_pos) * S_i * dWs[i, ]

  }
  return(S_mat)

}

# Adjustments to Euler-Maruyama function: since sqrt(V_t) is not defined for V_t<0
# For the calculation of S_t, sqrt(max(V_t, 0)) is used instead.

# Milstein scheme function
SVMil <- function(S0, V0, r, xi, theta, kappa, rho, M, N, maturity, antithetic = FALSE) {
  h <- maturity / N

  #Create S and V to calculate concurrently, since the V_t value is needed to
  #calculate the S_t value
  S_mat <- matrix(NA, nrow = N+1, ncol = M)
  V_mat <- matrix(NA, nrow = N+1, ncol = M)

  S_mat[1, ] <- S0
  V_mat[1, ] <- V0

  # Correlated Brownian increments
  dW <- BM(rho, maturity, N, M, antithetic)
  dWv <- matrix(dW$W_v, nrow = N, ncol = M)
  dWs <- matrix(dW$W_s, nrow = N, ncol = M)

  for (i in 1:N) {
    
    V_i <- V_mat[i, ]
    S_i <- S_mat[i, ]

    V_pos <- pmax(V_i, 0)

    # Milstein addition to V
    V_mat[i+1, ] <- V_i + kappa * (theta - V_i) * h + xi * (V_i^2) * dWv[i, ] + xi^2 * (V_i^3) * (dWv[i, ]^2 - h)

    # Milstein addition to S
    S_mat[i+1, ] <- S_i + r * S_i * h + sqrt(V_pos) * S_i * dWs[i, ] + 0.5 * V_i * S_i * (dWs[i, ]^2 - h)

  }
  return(S_mat)

}

# Similarly to EM scheme, adjustments to Milstein function: since sqrt(V_t) is not defined for V_t<0
# V_pos = max(V_t, 0) is used for the calculation of S_t instead.


# (b) (i)

# Sample size sets for N and M
N_b <- c(5, 10, 100, 1000)
len_N_b <- length(N_b)
M_b <- c(10, 100, 1000, 5000, 10000)
len_M_b <- length(M_b)

price_b_EM <- matrix(data = NA, nrow = len_N_b, ncol = len_M_b)
price_b_Mil <- matrix(data = NA, nrow = len_N_b, ncol = len_M_b)

for (i in 1:len_N_b) {
  for (j in 1:len_M_b) {
    mat_b_EM <- SVEM(S0, V0, r, xi, theta, kappa, rho, M_b[j], N_b[i], maturity)
    mat_b_Mil <- SVMil(S0, V0, r, xi, theta, kappa, rho, M_b[j], N_b[i], maturity)

    S_T_b_EM <- mat_b_EM[nrow(mat_b_EM), ]
    S_T_b_Mil <- mat_b_Mil[nrow(mat_b_Mil), ]

    payoff_b_EM <- pmax(K - S_T_b_EM, 0)
    payoff_b_Mil <- pmax(K - S_T_b_Mil, 0)
    
    # Discounted payoff:
    price_b_EM[i, j] <- exp(-r * maturity) * mean(payoff_b_EM)
    price_b_Mil[i, j] <- exp(-r * maturity) * mean(payoff_b_Mil)

  }
}

# Making data frame of results for cleaner tabulation
results_b_i_EM <- as.data.frame(price_b_EM)
rownames(results_b_i_EM) <- c("5 steps", "10 steps", "100 steps", "1000 steps")
colnames(results_b_i_EM) <- c("10 paths", "100 paths", "1000 paths", "5000 paths", "10000 paths")

results_b_i_Mil <- as.data.frame(price_b_Mil)
rownames(results_b_i_Mil) <- c("5 steps", "10 steps", "100 steps", "1000 steps")
colnames(results_b_i_Mil) <- c("10 paths", "100 paths", "1000 paths", "5000 paths", "10000 paths")

print(results_b_i_EM)
print(results_b_i_Mil)

# There is a higher prevalence of results = 0 for the 10 paths

# There is overall agreement of results around 16-18 in both methods at the larger sample sizes.


# (b) (ii)

# Black-Scholes version calculation (sigma = sqrt(V_t) = sqrt(theta))
d1 <- (log(S0/K) + maturity * (r + theta / 2)) / (sqrt(theta) * sqrt(maturity))
d2 <- d1 - sqrt(theta) * sqrt(maturity)
# European Put option in the Black-Scholes market
price_BS <- pnorm(-d2) * K * exp(-r * maturity) - pnorm(-d1) * S0
cat("European put price for the Black-Scholes model is ", price_BS, "\n")

# b (ii) vs b (i):
# In the Black-Scholes model volatility is set at sqrt(0.06), compared to a much higher
# initial volatility of sqrt(0.3) in the Monte Carlo simulation in (i). 
# This leads to the put price for Black-Scholes being significantly lower
# than the Monte Carlo simulations (~16.8 vs ~10.7)


# Payoff function defined for parts (c) and (d)
payoff_mat <- function(S_t, K = 110, BU = 130, r = 0.04, maturity = 2) {
  M_T <- apply(S_t, 2, max)
  S_T <- S_t[nrow(S_t), ]
  pay <- exp(-r * maturity) * pmax(K - S_T, 0) * as.numeric(M_T < BU)
  return(pay)
}

# (c) (i)

M_c <- 10000
N_c <- 1000

# Matrices of M paths of length N+1 using EM and Mil
mat_c_EM <- SVEM(S0, V0, r, xi, theta, kappa, rho, M_c, N_c, maturity)
mat_c_Mil <- SVMil(S0, V0, r, xi, theta, kappa, rho, M_c, N_c, maturity)

payoff_c_EM <- payoff_mat(mat_c_EM, K, BU, r, maturity)
payoff_c_Mil <- payoff_mat(mat_c_Mil, K, BU, r, maturity)

price_c_EM <- mean(payoff_c_EM)
price_c_Mil <- mean(payoff_c_Mil)

results_c_i <- as.data.frame(c(price_c_EM, price_c_Mil))
colnames(results_c_i) <- c("Monte Carlo Price Estimation")
rownames(results_c_i) <- c("Euler-Maruyama", "Milstein")

print(results_c_i)

# The average result of the up-and-out put reflects a large quantity of zeroes and several more higher
# values, since the Monte Carlo estimation is done with a mean, this reduces the
# final result.

results_b_i <- c(results_b_i_EM[4, 5], results_b_i_Mil[4, 5])
price_c_i <- c(price_c_EM, price_c_Mil)
mc_bc_compare <- as.data.frame(matrix(data = c(price_c_i, results_b_i), nrow = 2, ncol = 2, byrow = FALSE))
colnames(mc_bc_compare) <- c("Up-and-out put", "Conventional put")
rownames(mc_bc_compare) <- c("Euler-Maruyama", "Milstein")
print(mc_bc_compare)

# The average result from the Up-and-out put is notably lower because more zeros
# occur in the dataset due to the indicator function (1_{M_T < B_U})

# (c) (ii)

# Standard Error: se = sd / sqrt(n)
# CI = mean +- z_alpha * sd/sqrt(n)

se_c_EM <- sd(payoff_c_EM) / sqrt(M_c)
se_c_Mil <- sd(payoff_c_Mil) / sqrt(M_c)
z <- qnorm(0.975)

CI_c_EM <- c(price_c_EM - z * se_c_EM, price_c_EM + z * se_c_EM)
CI_c_Mil <- c(price_c_Mil - z * se_c_Mil, price_c_Mil + z * se_c_Mil)

results_c_ii <- data.frame(
  Price = c(price_c_EM, price_c_Mil),
  SE = c(se_c_EM, se_c_Mil),
  CI_Lower = c(CI_c_EM[1], CI_c_Mil[1]),
  CI_Upper = c(CI_c_EM[2], CI_c_Mil[2]),
  row.names = c("Euler-Maruyama", "Milstein")
)

print(results_c_ii)


# (c) (iii)

# Taking fixed M, we explore the pricing estimate with a variety of N

# Use the same varialbe M_c from (c) (i)

N_c_iii <- c(10, 50, 100, 500, 1000, 2000)

price_c_iii <- matrix(NA, ncol = length(N_c_iii), nrow = 2)

for (i in 1:length(N_c_iii)) {
  mat_c_iii_EM <- SVEM(S0, V0, r, xi, theta, kappa, rho, M_c, N_c_iii[i], maturity)
  mat_c_iii_Mil <- SVMil(S0, V0, r, xi, theta, kappa, rho, M_c, N_c_iii[i], maturity)

  payoff_c_iii_EM <- payoff_mat(mat_c_iii_EM, K, BU, r, maturity)
  payoff_c_iii_Mil <- payoff_mat(mat_c_iii_Mil, K, BU, r, maturity)

  price_c_iii[1, i] <- mean(payoff_c_iii_EM)
  price_c_iii[2,i] <- mean(payoff_c_iii_Mil)
}

results_c_iii <- as.data.frame(price_c_iii)
rownames(results_c_iii) <- c("Euler-Maruyama", "Milstein")
colnames(results_c_iii) <- c("N = 10", "N = 50", "N = 100", "N = 500", "N = 1000", "N = 2000")


print(results_c_iii)

# Notably, the results were higher for the smallest N (14-15) and for the larger
# values of N, the results decrease before settling between 10.5-11.5 for all values
# of N 500 and above

# (d) (i)

# Pilot simulation sample sizes
N_pilot <- 1000
M_pilot <- 5000

mat_pilot_EM <- SVEM(S0, V0, r, xi, theta, kappa, rho, M_pilot, N_pilot, maturity)
mat_pilot_Mil <- SVMil(S0, V0, r, xi, theta, kappa, rho, M_pilot, N_pilot, maturity)

S_T_pilot_EM <- mat_pilot_EM[nrow(mat_pilot_EM), ]
S_T_pilot_Mil <- mat_pilot_Mil[nrow(mat_pilot_Mil), ]

Y_pilot_EM <- payoff_mat(mat_pilot_EM, K, BU, r, maturity)
Y_pilot_Mil <- payoff_mat(mat_pilot_Mil, K, BU, r, maturity)

# Estimated optimal control coefficient: b* = Cov(Y, S_T) / Var(S_T)
b_star_EM <- cov(Y_pilot_EM, S_T_pilot_EM) / var(S_T_pilot_EM)
b_star_Mil <- cov(Y_pilot_Mil, S_T_pilot_Mil) / var(S_T_pilot_Mil)

cat("Estimated optimal control coefficient for the Euler-Maruyama approach is ", b_star_EM, "\n")
cat("Estimated optimal control coefficient for the Milstein approach is ", b_star_Mil, "\n")

# (d) (ii)

M_d <- 10000
N_d <- 1000

mat_d_EM <- SVEM(S0, V0, r, xi, theta, kappa, rho, M_d, N_d, maturity)
mat_d_Mil <- SVMil(S0, V0, r, xi, theta, kappa, rho, M_d, N_d, maturity)

S_T_d_EM <- mat_d_EM[nrow(mat_d_EM), ]
S_T_d_Mil <- mat_d_Mil[nrow(mat_d_Mil), ]

Y_d_EM <- payoff_mat(mat_d_EM, K, BU, r, maturity)
Y_d_Mil <- payoff_mat(mat_d_Mil, K, BU, r, maturity)

# Payoffs using coefficients b* from (d)(i)
E_ST <- S0 * exp(r * maturity)
Y_CV_EM <- Y_d_EM - b_star_EM * (S_T_d_EM - E_ST)
Y_CV_Mil <- Y_d_Mil - b_star_Mil * (S_T_d_Mil - E_ST)

price_CV_EM <- mean(Y_CV_EM)
price_CV_Mil <- mean(Y_CV_Mil)

se_CV_EM <- sd(Y_CV_EM) / sqrt(M_d)
se_CV_Mil <- sd(Y_CV_Mil) / sqrt(M_d)
z <- qnorm(0.975)

CI_CV_EM <- c(price_CV_EM - z * se_CV_EM, price_CV_EM + z * se_CV_EM)
CI_CV_Mil <- c(price_CV_Mil - z * se_CV_Mil, price_CV_Mil + z * se_CV_Mil)

# Variance Reduction Factor (VRF)
VRF_CV_EM <- var(Y_d_EM) / var(Y_CV_EM)
VRF_CV_Mil <- var(Y_d_Mil) / var(Y_CV_Mil)

results_d_ii <- data.frame(
  Price = c(price_CV_EM, price_CV_Mil),
  SE = c(se_CV_EM, se_CV_Mil),
  CI_Lower = c(CI_CV_EM[1], CI_CV_Mil[1]),
  CI_Upper = c(CI_CV_EM[2], CI_CV_Mil[2]),
  VRF = c(VRF_CV_EM, VRF_CV_Mil),
  row.names = c("Euler-Maruyama", "Milstein")
)

print(results_d_ii)

# VRF was approximately 1.4 for both schemes, meaning a variance reduction
# of around 29% was achieved using the control variate method. 
# This implies that the sample size would need to be increased by 40% 
# to achieve the same variance without the control variate method.
# Both schemes achieved similar results, so how well the control variate method 
# works is not dependent on the scheme used to simulate the paths.
# The payoff being 0 whenever the stock price exceeds the barrier reduces
# the benefit of the control variate method, which is why the VRF isn't higher.

# (d) (iii)

mat_pilot_anti_EM <- SVEM(S0, V0, r, xi, theta, kappa, rho, M_pilot, N_pilot, maturity, antithetic = TRUE)
mat_pilot_anti_Mil <- SVMil(S0, V0, r, xi, theta, kappa, rho, M_pilot, N_pilot, maturity, antithetic = TRUE)

S_T_pilot_raw_EM <- mat_pilot_anti_EM[nrow(mat_pilot_anti_EM), ]
S_T_pilot_raw_Mil <- mat_pilot_anti_Mil[nrow(mat_pilot_anti_Mil), ]

S_T_pilot_anti_EM <- (S_T_pilot_raw_EM[1:(M_pilot / 2)] + S_T_pilot_raw_EM[(M_pilot / 2 + 1):M_pilot]) / 2
S_T_pilot_anti_Mil <- (S_T_pilot_raw_Mil[1:(M_pilot / 2)] + S_T_pilot_raw_Mil[(M_pilot / 2 + 1):M_pilot]) / 2

Y_pilot_raw_EM <- payoff_mat(mat_pilot_anti_EM, K, BU, r, maturity)
Y_pilot_raw_Mil <- payoff_mat(mat_pilot_anti_Mil, K, BU, r, maturity)

Y_pilot_anti_EM <- (Y_pilot_raw_EM[1:(M_pilot / 2)] + Y_pilot_raw_EM[(M_pilot / 2 + 1):M_pilot]) / 2
Y_pilot_anti_Mil <- (Y_pilot_raw_Mil[1:(M_pilot / 2)] + Y_pilot_raw_Mil[(M_pilot / 2 + 1):M_pilot]) / 2

b_star_anti_EM <- cov(Y_pilot_anti_EM, S_T_pilot_anti_EM) / var(S_T_pilot_anti_EM)
b_star_anti_Mil <- cov(Y_pilot_anti_Mil, S_T_pilot_anti_Mil) / var(S_T_pilot_anti_Mil)

cat("Estimated antithetic control coefficient for the Euler-Maruyama approach is ", b_star_anti_EM, "\n")
cat("Estimated antithetic control coefficient for the Milstein approach is ", b_star_anti_Mil, "\n")

mat_d_anti_EM <- SVEM(S0, V0, r, xi, theta, kappa, rho, M_d, N_d, maturity, antithetic = TRUE)
mat_d_anti_Mil <- SVMil(S0, V0, r, xi, theta, kappa, rho, M_d, N_d, maturity, antithetic = TRUE)

S_T_d_raw_EM <- mat_d_anti_EM[nrow(mat_d_anti_EM), ]
S_T_d_raw_Mil <- mat_d_anti_Mil[nrow(mat_d_anti_Mil), ]

S_T_d_anti_EM <- (S_T_d_raw_EM[1:(M_d / 2)] + S_T_d_raw_EM[(M_d / 2 + 1):M_d]) / 2
S_T_d_anti_Mil <- (S_T_d_raw_Mil[1:(M_d / 2)] + S_T_d_raw_Mil[(M_d / 2 + 1):M_d]) / 2

Y_d_raw_EM <- payoff_mat(mat_d_anti_EM, K, BU, r, maturity)
Y_d_raw_Mil <- payoff_mat(mat_d_anti_Mil, K, BU, r, maturity)

Y_d_anti_EM <- (Y_d_raw_EM[1:(M_d / 2)] + Y_d_raw_EM[(M_d / 2 + 1):M_d]) / 2
Y_d_anti_Mil <- (Y_d_raw_Mil[1:(M_d / 2)] + Y_d_raw_Mil[(M_d / 2 + 1):M_d]) / 2

# Combined antithetic + Control-Variate adjusted payoffs
E_ST <- S0 * exp(r * maturity)
Y_ACV_EM <- Y_d_anti_EM - b_star_anti_EM * (S_T_d_anti_EM - E_ST)
Y_ACV_Mil <- Y_d_anti_Mil - b_star_anti_Mil * (S_T_d_anti_Mil - E_ST)

price_ACV_EM <- mean(Y_ACV_EM)
price_ACV_Mil <- mean(Y_ACV_Mil)

se_ACV_EM <- sd(Y_ACV_EM) / sqrt(M_d / 2)
se_ACV_Mil <- sd(Y_ACV_Mil) / sqrt(M_d / 2)

CI_ACV_EM <- c(price_ACV_EM - z * se_ACV_EM, price_ACV_EM + z * se_ACV_EM)
CI_ACV_Mil <- c(price_ACV_Mil - z * se_ACV_Mil, price_ACV_Mil + z * se_ACV_Mil)

se_crude_EM <- sd(Y_d_EM) / sqrt(M_d)
se_crude_Mil <- sd(Y_d_Mil) / sqrt(M_d)

VRF_ACV_EM <- (se_crude_EM^2) / (se_ACV_EM^2)
VRF_ACV_Mil <- (se_crude_Mil^2) / (se_ACV_Mil^2)

results_d_iii <- data.frame(
  Price = c(price_ACV_EM, price_ACV_Mil),
  SE = c(se_ACV_EM, se_ACV_Mil),
  CI_Lower = c(CI_ACV_EM[1], CI_ACV_Mil[1]),
  CI_Upper = c(CI_ACV_EM[2], CI_ACV_Mil[2]),
  VRF = c(VRF_ACV_EM, VRF_ACV_Mil),
  row.names = c("Euler-Maruyama", "Milstein")
)

print(results_d_iii)

# Combining the antithetic variates method with the control variates method nearly 
# doubles the VRF, with values of approximately 2.4-2.5 for both schemes. 
# For this type of option, these two variance reduction methods work 
# well together because they reduce variance in different ways.
# This produces strong results, with both schemes giving almost identical prices.
