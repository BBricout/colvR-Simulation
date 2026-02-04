##==============================================================================
## Example using the package colvR on a real monitoring dataset
##==============================================================================

setwd("colvR-Simulation")
library(colvR)

##--------- Data -----------

## Counts
load("Data/SpeciesA.Rdata")
n <- nrow(Y) ; p <- ncol(Y)

## Missing data
R <- matrix(rbinom(n*p, 1, 0.3), n, p)
Y.na <- ifelse(R == 1, NA, Y)

## Covariates
load("Data/Site_year_covariates.Rdata")

sites <- diag(1, n, n);  sites <- sites[, -1, drop = FALSE]
years <- diag(1, p, p);  years <- years[, -1, drop = FALSE]

Site_year_cov <- Site_year_cov[rownames(Site_year_cov) %in% rownames(Y), ]
Site_year_cov <- Site_year_cov[match(rownames(Y), rownames(Site_year_cov)), ]
E <- scale(as.matrix(MatrixToVector(Site_year_cov)))

X <- cbind(rep(1, n * p), covmat(n, p, sites, years, E))
d <- ncol(X)

##----------- Latent Dimension q ------------

qmax <- p

fits <- pblapply(1:qmax, function(j) {
  cat("==> q =", j, "\n")
  Miss.ZIPLNPCA(Y = Y.na, X = X, q = j)
})

bic <- unlist(lapply(1:qmax, function(j) BIC(Y.na, X, fits[[j]], j)))
plot(bic)

q <- which.max(bic)

##----------- Imputations ------------
fit <- fits[[q]]
plot(log(1 + Y), log(1 + fit$pred$predicted)) ; abline(0, 1)

##----------- Variance -------------
var <- V_theta(Y.na, X, fit)

##----------- Trends --------------

time <- 1:(p - 1)

## Abundance
beta <- fit$mStep$beta
beta.time <- beta[(n + 1):(n + p - 1)]
var.beta.time  <- var[(d + n + 1):(d + n + p - 1), (d + n + 1):(d + n + p - 1)]

Xlin <- cbind(1, time)
mat_lin <- solve(t(Xlin) %*% Xlin) %*% t(Xlin)

coefs_beta_lin <- mat_lin %*% beta.time                 # (a,b)
var_trend_beta_lin <- mat_lin %*% var.beta.time %*% t(mat_lin)  # Var(a,b)

z_beta_lin <- coefs_beta_lin[2] / sqrt(diag(var_trend_beta_lin))[2]
p_beta_lin <- 2 * (1 - pnorm(abs(z_beta_lin)))

## Presence
gamma <- fit$mStep$gamma
gamma.time <- gamma[(n + 1):(n + p - 1)]
var.gamma.time <- var[(n + 1):(n + p - 1), (n + 1):(n + p - 1)]

coefs_gamma_lin <- mat_lin %*% gamma.time
var_trend_gamma_lin <- mat_lin %*% var.gamma.time %*% t(mat_lin)

z_gamma_lin <- coefs_gamma_lin[2] / sqrt(diag(var_trend_gamma_lin))[2]
p_gamma_lin <- 2 * (1 - pnorm(abs(z_gamma_lin)))

cat("\n=== Linear trend ===\n")
cat("beta:  slope =", coefs_beta_lin[2], " p-value =", p_beta_lin, "\n")
cat("gamma: slope =", coefs_gamma_lin[2], " p-value =", p_gamma_lin, "\n")

##------------- Prediction Intervals ----------------
MC <- 10
IP <- Predictions(Y.na, X, fit, MC)



