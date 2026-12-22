
# Companion code for the paper "Möbius transport on spheres"
# (https://arxiv.org/abs/2607.29280). Companion tests: mobius_OT_app_tests.R.
# Author: Eduardo García-Portugués.

# Libraries
library(rotasym)
library(polykde)
library(DirStats)
library(PmagDiR) # pak::pak("edoardo-paleomag/PmagDiR")
library(sphunif)

## Functions
{

## Geometry and transports
{

# Convert p - 1 angles to a unit vector on S^{p-1}, for p >= 3
sph <- function(angles) {
  m <- length(angles)
  drop(polykde::angles_to_sph(angles))[c(2:(m + 1), 1)]
}

# Convert a unit vector on S^{p-1} to the p - 1 angles that sph() inverts. The
# azimuth is overwritten with atan2(), in (-pi, pi], as polykde::sph_to_angles()
# wraps it to [0, 2*pi).
sph_angles <- function(mu) {
  p <- length(mu)
  theta <- drop(polykde::sph_to_angles(mu[c(p, seq_len(p - 1))]))
  theta[p - 1] <- atan2(mu[p - 1], mu[p - 2])
  theta
}

# Convert declination and inclination angles, in degrees, to unit vectors
dec_inc_to_sph <- function(declination, inclination) {
  declination <- declination * pi / 180
  inclination <- inclination * pi / 180
  cbind(cos(inclination) * cos(declination),
        cos(inclination) * sin(declination), sin(inclination))
}

# Convert unit vectors to declination and inclination angles, in degrees, with
# declinations in [0, 360)
sph_to_dec_inc <- function(x) {
  x <- rbind(x)
  drop(cbind((atan2(x[, 2], x[, 1]) * 180 / pi) %% 360,
             atan2(x[, 3], sqrt(x[, 1]^2 + x[, 2]^2)) * 180 / pi))
}

# Clamp to [-1, 1]; useful for acos() to avoid NaN from floating-point errors
clamp_one <- function(t) {
  pmin(pmax(t, -1), 1)
}

# Angle in degrees between two unit vectors
angle_deg <- function(x, y) {
  acos(clamp_one(sum(x * y))) * 180 / pi
}

# Möbius transformation M_phi on S^d
mobius <- function(x, phi) {
  x <- rbind(x)
  x_phi <- t(t(x) + phi)
  t(t((1 - sum(phi^2)) / rowSums(x_phi^2) * x_phi) + phi)
}

# Inverse Möbius transformation M_phi^{-1}
mobius_inv <- function(y, phi) {
  mobius(y, -phi)
}

# Rearrange a cosine coordinate while preserving the tangent direction.
# x is a matrix of points on S^{p-1}, mu is the axis of rotation, and
# map is a function [-1, 1] -> [-1, 1].
cosine_map <- function(x, mu, map) {
  x <- rbind(x)
  Gamma <- rotasym::Gamma_theta(mu)
  t <- clamp_one(rotasym::cosines(x, mu))
  u <- rotasym::signs(x, mu, Gamma = Gamma)
  u[!is.finite(u)] <- 0
  s <- clamp_one(map(t))
  DirStats::normalize(
    tcrossprod(s, mu) + sqrt(pmax(1 - s^2, 0)) * tcrossprod(u, Gamma)
  )
}

# Rotate the tangent basis at mu by an angle psi, as a p x (p - 1) matrix
tangent_frame <- function(mu, psi) {
  Gamma <- rotasym::Gamma_theta(mu)
  cbind(cos(psi) * Gamma[, 1] + sin(psi) * Gamma[, 2],
        -sin(psi) * Gamma[, 1] + cos(psi) * Gamma[, 2])
}

# Construct points with cosine s and azimuth phi around mu
transport_point <- function(mu, Gamma, s, phi) {
  n <- max(length(s), length(phi))
  s <- rep_len(s, n)
  phi <- rep_len(phi, n)
  radius <- sqrt(pmax(1 - s^2, 0))
  drop(outer(s, mu) + outer(radius * cos(phi), Gamma[, 1]) +
       outer(radius * sin(phi), Gamma[, 2]))
}

}

## Angular functions
{

# A rotationally symmetric density on S^{p-1} depends on x only through the
# cosine t = x'mu, and the angular function g is what it equals as a function of
# t. The convention is rotasym's scaled one, which absorbs the normalizing
# constant into g. Each g_*() below returns such a g, so g(t) is already the
# density at any x with x'mu = t, and the cosine t itself has the projected
# density w_p(p - 1) * (1 - t^2)^{(p - 3)/2} * g(t) returned by d_proj(). The
# projected cdf and quantile of t are not stored, but built on demand by
# cdf_proj() and q_proj(): they cost a Gauss-Legendre quadrature that likelihood
# evaluations, which only ever need g, must not pay for.

# Von Mises-Fisher angular function, in the closed form of log_vmf_s2() on S^2
g_vmf <- function(kappa, p = 3) {
  if (p == 3) {
    return(function(t) exp(log_vmf_s2(t, kappa)))
  }
  function(t) rotasym::g_vMF(t, p = p, kappa = kappa, scaled = TRUE)
}

# Poisson-kernel angular function
g_poisson <- function(r, p = 3) {
  function(t) (1 - r^2) / (1 + r^2 - 2 * r * t)^(p / 2) / rotasym::w_p(p = p)
}

# Spherical Cauchy angular function
g_cauchy <- function(rho, p = 3) {
  function(t) {
    ((1 - rho^2) / (1 + rho^2 - 2 * rho * t))^(p - 1) / rotasym::w_p(p = p)
  }
}

# Order-k cardioid angular function
g_cardioid <- function(gamma, k, p = 3) {
  function(t) {
    gegenbauer <- sphunif::Gegen_polyn(theta = acos(clamp_one(t)), k = k, p = p)
    (1 + gamma * drop(gegenbauer)) / rotasym::w_p(p = p)
  }
}

# Angular central Gaussian angular function of the target G_a of Proposition 4
g_acg <- function(a, p = 3) {
  function(t) a * (1 - (1 - a^2) * t^2)^(-p / 2) / rotasym::w_p(p = p)
}

# Closed-form projected cdfs on S^2 of the von Mises-Fisher, Poisson-kernel
# (Proposition 3), and angular central Gaussian targets. The last is
# (1 + tau_{1/a}(s)) / 2, as M_{G_a}^{-1} = S_{1/a} acts on the cosine by
# tau_{1/a} (Proposition 4) and on S^2 by s -> 2 * F(s) - 1. The von
# Mises-Fisher cdf is written to avoid overflow for large kappa, and the
# Poisson-kernel cdf of Proposition 3, with u = (1 + r^2 - 2 * r * s)^(1/2), as
#   (1 - r^2) / (2 * r) * {1 / u - 1 / (1 + r)}
#     = (1 - r) * (1 + s) / {u * (1 + r + u)},
# to avoid the cancellation of the first form for small r, which a fit reaches.
cdf_vmf_s2 <- function(kappa) {
  function(s) {
    exp(kappa * (s - 1)) * expm1(-kappa * (s + 1)) / expm1(-2 * kappa)
  }
}

cdf_poisson_s2 <- function(r) {
  function(s) {
    u <- sqrt(1 + r^2 - 2 * r * s)
    (1 - r) * (1 + s) / (u * (1 + r + u))
  }
}

cdf_acg_s2 <- function(a) {
  function(s) (1 + a * s / sqrt(1 - (1 - a^2) * s^2)) / 2
}

# Build the projected cdf of an angular function
cdf_proj <- function(g, p = 3, grid_size = 5000, tol = 1e-10) {
  sphunif::F_from_f(f = g, p = p, K = grid_size, tol = tol)
}

# Build the projected quantile function of an angular function
q_proj <- function(g, p = 3, grid_size = 5000, tol = 1e-10) {
  sphunif::F_inv_from_f(f = g, p = p, K = grid_size, tol = tol)
}

# Evaluate the projected density of an angular function on [-1, 1]
d_proj <- function(t, g, p = 3) {
  sphunif::d_proj_unif(t, p = p) * rotasym::w_p(p = p) * g(t)
}

}

## Model densities and simulation
{

# Rotationally symmetric density from its angular function
d_rotsym <- function(y, mu, g, log = FALSE) {
  dens <- g(drop(rotasym::cosines(rbind(y), mu)))
  if (log) log(dens) else dens
}

# Log-density of vMF(mu, kappa) on S^2 at the cosine t = x'mu, in the closed
# form log(kappa) - log(2 * pi) - log(1 - exp(-2 * kappa)) + kappa * (t - 1),
# exact for every kappa >= 0. rotasym::d_vMF() is wrong at denormal kappa (off
# by 0.11 at kappa = 2.5e-323, infinite at 4.9e-324), which Nelder-Mead in
# log(kappa) reaches: 12 of 2000 bootstrap refits of the MvMF ended at that
# spurious optimum before this closed form replaced it.
log_vmf_s2 <- function(t, kappa) {
  if (kappa == 0) {
    return(rep(-log(4 * pi), length(t)))
  }
  log(kappa) - log(2 * pi) - log(-expm1(-2 * kappa)) + kappa * (t - 1)
}

# Log-density of vMF(mu, kappa), in closed form on S^2 and by rotasym::d_vMF()
# beyond, where a denormal kappa is an error
log_d_vmf <- function(x, mu, kappa) {
  if (ncol(x) == 3) {
    return(log_vmf_s2(drop(x %*% mu), kappa))
  }
  if (kappa > 0 && kappa < 1e-300) {
    stop("kappa is denormal, where rotasym::d_vMF() is wrong.")
  }
  drop(rotasym::d_vMF(x, mu = mu, kappa = kappa, log = TRUE))
}

# Möbius-von Mises-Fisher density
d_mvmf <- function(y, mu1, kappa, phi, log = FALSE) {
  y <- rbind(y)
  z <- mobius_inv(y, phi)
  log_dens <- log_d_vmf(z, mu1, kappa) +
    (ncol(y) - 1) * (log(1 - sum(phi^2)) - log(rowSums(sweep(y, 2, phi)^2)))
  if (log) log_dens else exp(log_dens)
}

# Generated Möbius-vMF density from an angular function, the transported vMF
# density of Section 4.1 of the paper, with the projected cdf of the target
# given or, if NULL, built numerically by cdf_proj() (grid_size = 5000,
# tol = 1e-10)
d_genmob_vmf <- function(y, mu1, kappa, mu2, g, cdf = NULL, log = FALSE) {
  y <- rbind(y)
  p <- ncol(y)
  cosine <- drop(rotasym::cosines(y, mu2))
  if (is.null(cdf)) {
    cdf <- cdf_proj(g, p)
  }
  z <- cosine_map(y, mu2, function(s) 2 * cdf(s) - 1)
  log_dens <- log_d_vmf(z, mu1, kappa) + log(rotasym::w_p(p = p) * g(cosine))
  if (log) log_dens else exp(log_dens)
}

# Scaled von Mises-Fisher density on S^2
d_svmf <- function(y, mu, kappa, psi, a2, a3, log = FALSE) {
  y <- rbind(y)
  p <- ncol(y)
  frame <- tangent_frame(mu, psi)
  t1 <- drop(y %*% mu)
  t2 <- drop(y %*% frame[, 1])
  t3 <- drop(y %*% frame[, 2])
  jacobian <- t1^2 + (t2 / a2)^2 + (t3 / a3)^2
  log_dens <- log_vmf_s2(clamp_one(t1 / sqrt(jacobian)), kappa) -
    log(a2 * a3) - (p / 2) * log(jacobian)
  if (log) log_dens else exp(log_dens)
}

# Skew rotationally symmetric vMF density
d_srsvmf <- function(y, mu, kappa, delta, log = FALSE) {
  y <- rbind(y)
  log_dens <- log(2) + log_d_vmf(y, mu, kappa) +
    pnorm(drop(y %*% rotasym::Gamma_theta(mu) %*% delta), log.p = TRUE)
  if (log) log_dens else exp(log_dens)
}

# Simulate from the Möbius-von Mises-Fisher model
r_mvmf <- function(n, mu1, kappa, phi) {
  mobius(rotasym::r_vMF(n = n, mu = mu1, kappa = kappa), phi)
}

# Simulate from one of the fitted rotationally symmetric models on S^2
r_fitted <- function(fit, n) {
  p <- length(fit$par$mu)
  switch(fit$model,
    "von Mises-Fisher" = rotasym::r_vMF(n, fit$par$mu, fit$par$kappa),
    "spherical Cauchy" = mobius(rotasym::r_unif_sphere(n = n, p = p),
                                fit$par$rho * fit$par$mu),
    "Poisson-kernel" = {
      stopifnot(p == 3)
      quantile_fun <- q_proj(g_poisson(fit$par$r, p), p)
      transport_point(fit$par$mu, rotasym::Gamma_theta(fit$par$mu),
                      quantile_fun(runif(n)), runif(n, 0, 2 * pi))
    },
    "isotropic scaled vMF" = {
      z <- rotasym::r_vMF(n, fit$par$mu, fit$par$kappa)
      DirStats::normalize(fit$par$a * z + (1 - fit$par$a) *
                          outer(drop(z %*% fit$par$mu), fit$par$mu))
    },
    NULL
  )
}

}

## Modes
{

# Mode of the Möbius-von Mises-Fisher density on S^d, d >= 2, for mu1 not
# collinear with phi = rho * mu2. By Proposition 5 and Corollary 3 of the paper,
# the pulled-back log-density x -> kappa * mu1'x + d * log(1 + rho^2 + 2 * rho *
# mu2'x) has its only local maximum on the arc from mu2 to mu1, where it
# increases from both ends, and M_phi maps it to the mode. optimize() searches
# the arc angle theta to a tolerance tol in radians.
mode_mvmf <- function(mu1, kappa, phi, tol = 1e-10) {
  rho <- sqrt(sum(phi^2))
  mu2 <- phi / rho
  normal <- mu1 - sum(mu1 * mu2) * mu2
  if (rho == 0 || sqrt(sum(normal^2)) < sqrt(.Machine$double.eps)) {
    stop("phi must be nonzero and not collinear with mu1.")
  }
  e <- normal / sqrt(sum(normal^2))
  alpha <- atan2(sum(mu1 * e), sum(mu1 * mu2))
  d <- length(mu1) - 1
  theta <- optimize(function(theta) {
    kappa * cos(theta - alpha) + d * log(1 + rho^2 + 2 * rho * cos(theta))
  }, interval = c(0, alpha), maximum = TRUE, tol = tol)$maximum
  drop(mobius(cos(theta) * mu2 + sin(theta) * e, phi))
}

# Profile log-likelihood of the MvMF at m * kappa, maximized over mu1, mu2, and
# rho by Nelder-Mead (reltol 1e-12, maxit 5000, no cap on rho) from the point
# reached by moving a fit (par) along the ridge towards the boundary
# kappa -> Inf, rho -> 1, mu1 -> -mu2 of the model. In stereographic
# coordinates from mu2, M_phi is the dilation by c = (1 + rho) / (1 - rho)
# about -mu2 and a concentrated base is nearly Gaussian about the image w1 of
# mu1 with scale 1 / (2 * sqrt(kappa)), so the move keeps c * w1 and
# c / sqrt(kappa): kappa -> m * kappa, c -> sqrt(m) * c, w1 -> w1 / sqrt(m).
ridge_loglik <- function(x, par, m = 1e4) {
  w <- drop(par$mu1 - sum(par$mu1 * par$mu2) * par$mu2) /
    (1 - sum(par$mu1 * par$mu2)) / sqrt(m)
  c_m <- sqrt(m) * (1 + par$rho) / (1 - par$rho)
  start <- c((2 * w + (sum(w^2) - 1) * par$mu2) / (sum(w^2) + 1), par$mu2,
             qlogis((c_m - 1) / (c_m + 1)))
  nll <- function(q) {
    -sum(d_mvmf(x, drop(DirStats::normalize(q[1:3])), m * par$kappa,
                plogis(q[7]) * drop(DirStats::normalize(q[4:6])), log = TRUE))
  }
  -best_optim(nll, rbind(start), reltol = 1e-12, maxit = 5000)$value
}

# Neighbour lists of a lattice on S^2: for each point, the indices of the other
# points within angular distance radius
lattice_neighbours <- function(lattice, radius) {
  lapply(seq_len(nrow(lattice)), function(i) {
    setdiff(which(drop(lattice %*% lattice[i, ]) > cos(radius)), i)
  })
}

# Count the local maxima of a log-density on S^2. Lattice points exceeding all
# their neighbours are refined by BFGS in tangent coordinates (finite-difference
# gradients, reltol = 1e-14), and refined points closer than delta radians are
# merged. Returns the distinct maxima, the number of lattice candidates, and the
# number of BFGS runs not reporting convergence, whose end points are kept, so
# that this count must be reported.
count_modes_s2 <- function(log_dens, lattice, neighbours, delta) {
  values <- log_dens(lattice)
  candidates <- which(values > sapply(neighbours, function(j) max(values[j])))
  modes <- matrix(nrow = 0, ncol = 3)
  n_fail <- 0
  for (i in candidates) {
    Gamma <- rotasym::Gamma_theta(lattice[i, ])
    to_sphere <- function(w) {
      drop(DirStats::normalize(rbind(lattice[i, ] + drop(Gamma %*% w))))
    }
    opt <- optim(c(0, 0), function(w) -log_dens(rbind(to_sphere(w))),
                 method = "BFGS", control = list(reltol = 1e-14, maxit = 1000))
    n_fail <- n_fail + (opt$convergence != 0)
    x <- to_sphere(opt$par)
    if (all(drop(modes %*% x) < cos(delta))) {
      modes <- rbind(modes, x)
    }
  }
  list(modes = unname(modes), n_candidates = length(candidates),
       n_fail = n_fail)
}

}

## Maximum-likelihood fits
{

# Estimate kappa from the mean resultant length R
kappa_from_R <- function(R, p) {
  ratio <- function(kappa) {
    besselI(kappa, p / 2, expon.scaled = TRUE) /
      besselI(kappa, p / 2 - 1, expon.scaled = TRUE)
  }
  target <- min(max(abs(R), 1e-6), 1 - 1e-6)
  uniroot(function(kappa) ratio(kappa) - target, c(1e-6, 1e5))$root
}

# Evaluate the exact log-normalizing constant of the Kent model on S^2, the
# series in I_{2j + 1/2}(kappa), j = 0, ..., terms, truncated at terms = 80.
# Directional::kent.logcon sum the same series with unscaled Bessel functions
# and gamma(j + 1/2), which overflows to NaN easily. Use the log-sum-exp trick.
# Terms that cannot matter are not evaluated: as
#   I_nu(x) <= (x / 2)^nu * exp{x^2 / (4 * (nu + 1))} / Gamma(nu + 1),
# a term whose bound is below exp(-50) times the first term changes the sum by
# less than 81 * exp(-50) < 1e-19 relatively. besselI() loses precision exactly
# for such terms, orders far above kappa: evaluating them all emitted about
# 9,000 "precision lost" warnings in the Kent fit of Table 1, all at kappa <
# 1.71, with no effect on any value (identical constants with and without them).
log_c_kent <- function(kappa, beta, terms = 80) {
  degree <- 0:terms
  order <- 2 * degree + 0.5
  log_coef <- lgamma(degree + 0.5) - lgamma(degree + 1) +
    ifelse(degree == 0, 0, 2 * degree * log(beta)) - order * log(kappa / 2)
  log_bound <- log_coef + order * log(kappa / 2) - lgamma(order + 1) +
    kappa^2 / (4 * (order + 1))
  log_first <- log_coef[1] + log(besselI(kappa, 0.5, expon.scaled = TRUE)) +
    kappa
  keep <- which(log_bound >= log_first - 50)
  log_terms <- rep(-Inf, length(degree))
  log_terms[keep] <- log_coef[keep] +
    log(besselI(kappa, order[keep], expon.scaled = TRUE)) + kappa
  log_terms[!is.finite(log_terms)] <- -Inf
  maximum <- max(log_terms)
  log(2 * pi) + maximum + log(sum(exp(log_terms - maximum)))
}

# Run Nelder-Mead from each row of starts, optionally polish each optimum by
# BFGS (finite differences, maxit = 500), and keep the best. The objective is
# replaced by penalty where it is not finite, which the fitters below return
# outside their parameter spaces and which their parameterizations reach on
# the boundaries, so that Nelder-Mead walks away from there instead of
# stalling. These safeguards are counted in the element safeguards of the
# result, which print_safeguards() reports: the starts whose run errored and
# was dropped, the starts not reporting convergence (maxit reached or a
# degenerate simplex), the polishing runs that errored (their start then keeps
# its Nelder-Mead optimum) or did not converge, the penalized evaluations among
# all, and the optimum reached from each start.
best_optim <- function(objective, starts, polish = FALSE, reltol = 1e-11,
                       maxit = 4000, penalty = 1e10) {
  n_eval <- 0
  n_penalized <- 0
  nll <- function(q) {
    n_eval <<- n_eval + 1
    value <- objective(q)
    if (is.finite(value)) {
      return(value)
    }
    n_penalized <<- n_penalized + 1
    penalty
  }
  n_error <- 0
  n_nonconv <- 0
  n_maxit <- 0
  n_polish_error <- 0
  n_polish_nonconv <- 0
  values <- rep(NA_real_, nrow(starts))
  best <- NULL
  for (i in seq_len(nrow(starts))) {
    opt <- tryCatch(optim(starts[i, ], nll, method = "Nelder-Mead",
                          control = list(maxit = maxit, reltol = reltol)),
                    error = function(e) NULL)
    if (is.null(opt)) {
      n_error <- n_error + 1
      next
    }
    n_nonconv <- n_nonconv + (opt$convergence != 0)
    n_maxit <- n_maxit + (opt$convergence == 1)
    if (polish) {
      polished <- tryCatch(optim(opt$par, nll, method = "BFGS",
                                 control = list(maxit = 500)),
                           error = function(e) NULL)
      if (is.null(polished)) {
        n_polish_error <- n_polish_error + 1
      } else {
        n_polish_nonconv <- n_polish_nonconv + (polished$convergence != 0)
        if (polished$value < opt$value) {
          opt <- polished
        }
      }
    }
    values[i] <- opt$value
    if (is.null(best) || opt$value < best$value) {
      best <- opt
    }
  }
  if (is.null(best)) {
    stop("no starting value produced an optimum")
  }
  best$safeguards <- list(n_starts = nrow(starts), n_error = n_error,
                          n_nonconv = n_nonconv, n_maxit = n_maxit,
                          n_polish_error = n_polish_error,
                          n_polish_nonconv = n_polish_nonconv,
                          n_eval = n_eval, n_penalized = n_penalized,
                          values = values, convergence = best$convergence,
                          polish = polish, reltol = reltol, maxit = maxit,
                          penalty = penalty)
  best
}

# Print the optimizer safeguard counts of a fit, from the elements safeguards
# (and safeguards_restart, for Kent) that best_optim() returns, and the grid
# axes without a finite conditional fit (tangent vMF). Starts are taken to reach
# the optimum when they end within tol of the best negative log-likelihood.
print_safeguards <- function(fit, tol = 0.01) {
  if (is.null(fit$safeguards)) {
    cat(sprintf("  %s: closed form, no optimizer\n", fit$model))
  }
  for (s in fit[c("safeguards", "safeguards_restart")]) {
    if (is.null(s)) {
      next
    }
    cat(sprintf(paste0("  %s%s: %d start%s, Nelder-Mead (reltol %.0e, maxit ",
                       "%d)%s; errored %d, not converged %d (maxit reached ",
                       "%d, degenerate simplex %d)%s; best run %s; ",
                       "penalized evaluations %d/%d; starts within %.2f of ",
                       "the optimum %d/%d\n"),
                fit$model, if (s$n_starts == 1) " (restart)" else "",
                s$n_starts, if (s$n_starts == 1) "" else "s", s$reltol,
                s$maxit, if (s$polish) " + BFGS polish (maxit 500)" else "",
                s$n_error, s$n_nonconv, s$n_maxit, s$n_nonconv - s$n_maxit,
                if (s$polish) {
                  sprintf(", polish errored %d, polish not converged %d",
                          s$n_polish_error, s$n_polish_nonconv)
                } else {
                  ""
                },
                if (s$convergence == 0) "converged" else "NOT CONVERGED",
                s$n_penalized, s$n_eval, tol,
                sum(s$values - min(s$values, na.rm = TRUE) < tol,
                    na.rm = TRUE),
                s$n_starts))
  }
  if (!is.null(fit$grid_nonfinite)) {
    cat(sprintf("  %s: grid axes without a finite conditional fit %d/%d\n",
                fit$model, fit$grid_nonfinite[1], fit$grid_nonfinite[2]))
  }
}

# Stack the starting values of a location-plus-shape model as the rows of a
# matrix, jittering all of them but the first
jittered_starts <- function(mu, starts, base, scale) {
  location <- sph_angles(mu)
  t(vapply(seq_len(starts), function(i) {
    jitter <- if (i == 1) 0 else 1
    start <- location + jitter * rnorm(length(location), 0, 0.3)
    noise <- vapply(scale, function(s) if (s > 0) rnorm(1, 0, s) else 0,
                    numeric(1))
    c(start, base + jitter * noise)
  }, numeric(length(location) + length(base))))
}

# Fit the von Mises-Fisher model by maximum likelihood
fit_vmf <- function(x) {
  mu <- DirStats::mu_ml(x)
  kappa <- DirStats::kappa_ml(x, max_kappa = 1e4)
  list(model = "von Mises-Fisher", p = ncol(x),
       loglik = sum(rotasym::d_vMF(x, mu = mu, kappa = kappa, log = TRUE)),
       par = list(mu = mu, kappa = kappa))
}

# Fit the scaled von Mises-Fisher model by multi-start Nelder-Mead
fit_svmf <- function(x, starts = 10) {
  stopifnot(ncol(x) == 3)
  mu <- DirStats::mu_ml(x)
  log_kappa <- log(DirStats::kappa_ml(x, max_kappa = 1e4))
  nll <- function(q) {
    -sum(d_svmf(x, sph(q[1:2]), exp(q[3]), q[4], exp(q[5]), exp(q[6]),
                log = TRUE))
  }
  best <- best_optim(nll, jittered_starts(mu, starts, c(log_kappa, 0, 0, 0),
                                          c(0, 1, 0.5, 0.5)))
  q <- best$par
  list(model = "scaled vMF", p = 6, loglik = -best$value,
       par = list(mu = sph(q[1:2]), kappa = exp(q[3]), psi = q[4],
                  a2 = exp(q[5]), a3 = exp(q[6])),
       safeguards = best$safeguards)
}

# Fit the isotropic scaled von Mises-Fisher model by multi-start Nelder-Mead
fit_isvmf <- function(x, starts = 15) {
  stopifnot(ncol(x) == 3)
  mu <- DirStats::mu_ml(x)
  log_kappa <- log(DirStats::kappa_ml(x, max_kappa = 1e4))
  nll <- function(q) {
    -sum(d_svmf(x, sph(q[1:2]), exp(q[3]), 0, exp(q[4]), exp(q[4]),
                log = TRUE))
  }
  best <- best_optim(nll, jittered_starts(mu, starts, c(log_kappa, 0),
                                          c(0, 0.5)))
  q <- best$par
  list(model = "isotropic scaled vMF", p = 4, loglik = -best$value,
       par = list(mu = sph(q[1:2]), a = exp(q[4]), kappa = exp(q[3])),
       safeguards = best$safeguards)
}

# Fit the skew rotationally symmetric vMF model by multi-start Nelder-Mead
fit_srsvmf <- function(x, starts = 20) {
  p <- ncol(x)
  delta_at <- seq.int(p + 1, 2 * p - 1)
  mu <- DirStats::mu_ml(x)
  log_kappa <- log(DirStats::kappa_ml(x, max_kappa = 1e4))
  nll <- function(q) {
    -sum(d_srsvmf(x, sph(q[1:(p - 1)]), exp(q[p]), q[delta_at], log = TRUE))
  }
  best <- best_optim(nll, jittered_starts(mu, starts,
                                          c(log_kappa, rep(0, p - 1)),
                                          c(0, rep(1, p - 1))))
  q <- best$par
  list(model = "skew vMF", p = 2 * p - 1, loglik = -best$value,
       par = list(mu = sph(q[1:(p - 1)]), kappa = exp(q[p]),
                  delta = q[delta_at]),
       safeguards = best$safeguards)
}

# Fit a rotationally symmetric model with a single shape parameter, which is
# logit-transformed in the working parameterization and capped below 0.999:
# beyond the cap the objective is Inf, penalized by best_optim() with
# nrow(x) * 1e6 and counted
fit_rotsym <- function(x, model, g_shape, shape_name, shape_start,
                       starts = 20) {
  p <- ncol(x)
  mu <- DirStats::mu_ml(x)
  nll <- function(q) {
    shape <- plogis(q[p])
    if (shape >= 0.999) {
      Inf
    } else {
      -sum(d_rotsym(x, sph(q[1:(p - 1)]), g_shape(shape, p), log = TRUE))
    }
  }
  best <- best_optim(nll, jittered_starts(mu, starts, qlogis(shape_start), 1),
                     penalty = nrow(x) * 1e6)
  q <- best$par
  list(model = model, p = p, loglik = -best$value,
       par = setNames(list(sph(q[1:(p - 1)]), plogis(q[p])),
                      c("mu", shape_name)),
       safeguards = best$safeguards)
}

# Fit the spherical Cauchy model by multi-start Nelder-Mead
fit_cauchy <- function(x, starts = 20) {
  fit_rotsym(x, "spherical Cauchy", g_cauchy, "rho", 0.6, starts)
}

# Fit the Poisson-kernel model by multi-start Nelder-Mead
fit_poisson <- function(x, starts = 20) {
  fit_rotsym(x, "Poisson-kernel", g_poisson, "r", 0.7, starts)
}

# Fit the Möbius-von Mises-Fisher model by multi-start Nelder-Mead, each start
# polished by BFGS. The first start is the von Mises-Fisher fit with a mild
# Möbius pull; the next starts - 1 draw both axes uniformly on S^d, kappa
# uniformly on (0.3, 5), and rho uniformly on (0.05, 0.85). These never reach
# the two regimes of nearly antipodal axes where some bootstrap samples have
# their optimum, so 10 more starts, deterministic so that they draw no random
# numbers and set from the optima of a first bootstrap run, are placed there,
# about the sample mean direction xbar and at five azimuths each: five on the
# ridge towards kappa -> Inf, rho -> 1, mu1 -> -mu2, with mu2 70 degrees from
# xbar, rho = 0.95, kappa = 1000, and mu1 = M_{-phi}(xbar), so that
# M_phi(mu1) = xbar; and five near the small circle of maxima of Corollary 3,
# with mu2 3 degrees from xbar, mu1 170 degrees from mu2 on the side of xbar,
# rho = 0.93, and kappa = 3. The axes are unnormalized 3-vectors and rho is
# logit-transformed and capped below 0.999, beyond which the objective is Inf,
# penalized by best_optim() and counted. As rho > 0, the fit identifies
# (mu2, rho) with (-mu2, -rho).
fit_mvmf <- function(x, starts = 40) {
  p <- ncol(x)
  mu2_at <- seq.int(p + 1, 2 * p)
  mu <- DirStats::mu_ml(x)
  log_kappa <- log(DirStats::kappa_ml(x, max_kappa = 1e4))
  nll <- function(q) {
    rho <- plogis(q[2 * p + 2])
    if (rho >= 0.999) {
      Inf
    } else {
      -sum(d_mvmf(x, drop(DirStats::normalize(q[1:p])), exp(q[2 * p + 1]),
                  rho * drop(DirStats::normalize(q[mu2_at])), log = TRUE))
    }
  }
  random_starts <- t(vapply(seq_len(starts), function(i) {
    if (i == 1) {
      c(mu, mu, log_kappa, qlogis(0.3))
    } else {
      c(t(rotasym::r_unif_sphere(n = 2, p = p)), log(runif(1, 0.3, 5)),
        qlogis(runif(1, 0.05, 0.85)))
    }
  }, numeric(2 * p + 2)))
  Gamma <- rotasym::Gamma_theta(mu)
  antipodal_starts <- t(sapply(1:10, function(i) {
    psi <- 2 * pi * ((i - 1) %% 5) / 5
    tangent <- cos(psi) * Gamma[, 1] + sin(psi) * Gamma[, 2]
    if (i <= 5) {
      mu2 <- cos(70 * pi / 180) * mu + sin(70 * pi / 180) * tangent
      c(drop(mobius(mu, -0.95 * mu2)), mu2, log(1000), qlogis(0.95))
    } else {
      mu2 <- cos(3 * pi / 180) * mu + sin(3 * pi / 180) * tangent
      toward <- drop(DirStats::normalize(mu - sum(mu * mu2) * mu2))
      c(cos(170 * pi / 180) * mu2 + sin(170 * pi / 180) * toward, mu2, log(3),
        qlogis(0.93))
    }
  }))
  best <- best_optim(nll, rbind(random_starts, antipodal_starts), polish = TRUE,
                     maxit = 3000)
  q <- best$par
  list(model = "Mobius-von Mises-Fisher", p = 2 * p, loglik = -best$value,
       par = list(mu1 = drop(DirStats::normalize(q[1:p])),
                  mu2 = drop(DirStats::normalize(q[mu2_at])),
                  kappa = exp(q[2 * p + 1]), rho = plogis(q[2 * p + 2])),
       safeguards = best$safeguards)
}

# Fit on S^2 the two-axis transported von Mises-Fisher model with a target other
# than the spherical Cauchy, through d_genmob_vmf() with the target's
# closed-form projected cdf: the angular central Gaussian G_a ("ACG", a > 0),
# the von Mises-Fisher ("vMF", lambda > 0), or the Poisson kernel ("Poisson",
# 0 < r < 0.999, beyond which the objective is Inf, penalized and counted). The
# six parameters and the multistart scheme are those of fit_mvmf(): the first
# start is the von Mises-Fisher fit with a mild transport (a = 0.8, lambda = 1,
# or r = 0.3); the rest draw both axes uniformly on S^2, kappa uniformly on
# (0.3, 5), and log(a) uniformly on (-log(5), log(5)), lambda uniformly on
# (0.3, 5), or r uniformly on (0.05, 0.85).
fit_genmob_vmf <- function(x, target = c("ACG", "vMF", "Poisson")[1],
                           starts = 40) {
  stopifnot(ncol(x) == 3)
  if (target == "ACG") {
    g_target <- g_acg
    cdf_target <- cdf_acg_s2
    to_shape <- exp
    shape_start <- log(0.8)
    draw_shape <- function() runif(1, -log(5), log(5))
  } else if (target == "vMF") {
    g_target <- g_vmf
    cdf_target <- cdf_vmf_s2
    to_shape <- exp
    shape_start <- log(1)
    draw_shape <- function() log(runif(1, 0.3, 5))
  } else if (target == "Poisson") {
    g_target <- g_poisson
    cdf_target <- cdf_poisson_s2
    to_shape <- plogis
    shape_start <- qlogis(0.3)
    draw_shape <- function() qlogis(runif(1, 0.05, 0.85))
  } else {
    stop("target must be \"ACG\", \"vMF\", or \"Poisson\".")
  }
  mu <- DirStats::mu_ml(x)
  log_kappa <- log(DirStats::kappa_ml(x, max_kappa = 1e4))
  nll <- function(q) {
    shape <- to_shape(q[8])
    if (target == "Poisson" && shape >= 0.999) {
      return(Inf)
    }
    -sum(d_genmob_vmf(x, drop(DirStats::normalize(q[1:3])), exp(q[7]),
                      drop(DirStats::normalize(q[4:6])), g_target(shape),
                      cdf = cdf_target(shape), log = TRUE))
  }
  best <- best_optim(nll, t(sapply(seq_len(starts), function(i) {
    if (i == 1) {
      c(mu, mu, log_kappa, shape_start)
    } else {
      c(t(rotasym::r_unif_sphere(n = 2, p = 3)), log(runif(1, 0.3, 5)),
        draw_shape())
    }
  })), polish = TRUE, maxit = 3000)
  q <- best$par
  par <- list(mu1 = drop(DirStats::normalize(q[1:3])),
              mu2 = drop(DirStats::normalize(q[4:6])), kappa = exp(q[7]),
              shape = to_shape(q[8]))
  list(model = paste0("transported vMF, ", target, " target"), p = 6,
       loglik = -best$value, par = par, cdf = cdf_target(par$shape),
       log_dens = function(y) {
         d_genmob_vmf(y, par$mu1, par$kappa, par$mu2, g_target(par$shape),
                      cdf = cdf_target(par$shape), log = TRUE)
       },
       safeguards = best$safeguards)
}

# Fit the Kent model by multi-start Nelder-Mead. The first start is Kent's
# moment orientation, the sample mean direction, with the shape that
# Directional::kent.mle itself starts from; the rest are uniform.
# Optimizing from there with the exact log_c_kent beats kent.mle, whose
# saddlepoint normalizing constant costs about 0.09 in log-likelihood here.
fit_kent <- function(x, starts = 61) {
  stopifnot(ncol(x) == 3)
  mu <- DirStats::mu_ml(x)
  log_kappa <- log(DirStats::kappa_ml(x, max_kappa = 1e4))
  # Outside the unimodal region 2 * beta < kappa the objective is Inf,
  # penalized by best_optim() and counted
  nll <- function(q) {
    kappa <- exp(q[4])
    beta <- exp(q[5])
    if (2 * beta >= kappa) {
      Inf
    } else {
      mean_axis <- sph(q[1:2])
      xg <- x %*% cbind(mean_axis, tangent_frame(mean_axis, q[3]))
      nrow(x) * log_c_kent(kappa, beta) - kappa * sum(xg[, 1]) -
        beta * sum(xg[, 2]^2 - xg[, 3]^2)
    }
  }

  # Start from the moment orientation, profiling the rotation on a grid
  moment_start <- function() {
    start <- c(sph_angles(mu), 0, log_kappa, log_kappa - log(2.1))
    angles <- seq(0, pi, length.out = 361)
    start[3] <- angles[which.min(vapply(angles, function(psi) {
      nll(c(start[1:2], psi, start[4:5]))
    }, numeric(1)))]
    start
  }
  best <- best_optim(nll, t(vapply(seq_len(starts), function(i) {
    if (i == 1) {
      return(moment_start())
    }
    axis <- drop(rotasym::r_unif_sphere(n = 1, p = 3))
    kappa0 <- runif(1, 2, 60)
    c(sph_angles(axis), runif(1, 0, pi), log(kappa0),
      log(runif(1, 0.01, kappa0 / 2.05)))
  }, numeric(5))), reltol = 1e-13, maxit = 8000)

  # Restart Nelder-Mead from the best optimum with a tighter tolerance
  restart <- best_optim(nll, rbind(best$par), reltol = 1e-14, maxit = 8000)
  q <- restart$par
  mean_axis <- sph(q[1:2])
  orientation <- cbind(mean_axis, tangent_frame(mean_axis, q[3]))
  colnames(orientation) <- c("mean", "major", "minor")
  list(model = "Kent", p = 5, loglik = -restart$value,
       par = list(G = orientation, kappa = exp(q[4]), beta = exp(q[5]),
                  psi = q[3]),
       safeguards = best$safeguards, safeguards_restart = restart$safeguards)
}

# Fit the tangent von Mises-Fisher model by profiling over its axis
fit_tvmf <- function(x, starts = 40, grid_size = 2000) {
  p <- ncol(x)

  # Compute the closed-form conditional fit for a fixed axis
  conditional_fit <- function(theta) {
    theta <- drop(DirStats::normalize(theta))
    cosine <- drop(rotasym::cosines(x, theta))
    if (mean(cosine) < 0) {
      theta <- -theta
      cosine <- -cosine
    }
    kappa_v <- kappa_from_R(mean(cosine), p = p)
    signs <- rotasym::signs(x, theta, check_X = FALSE)
    sign_mean <- colSums(signs)
    sign_mu <- drop(DirStats::normalize(sign_mean))
    sign_kappa <- kappa_from_R(sqrt(sum(sign_mean^2)) / nrow(signs), p = p - 1)
    g_scaled <- function(t, log = TRUE) {
      rotasym::g_vMF(t, p = p, kappa = kappa_v, scaled = TRUE, log = log)
    }
    list(loglik = sum(rotasym::d_TM(x = x, theta = theta, g_scaled = g_scaled,
                                    mu = sign_mu, kappa = sign_kappa,
                                    log = TRUE)),
         theta = theta, kappa_v = kappa_v, kappa = sign_kappa, mu = sign_mu)
  }

  # Start from the best axes of an approximately uniform grid, the Fibonacci
  # lattice of polykde on S^2 and a uniform sample beyond it. Grid axes whose
  # conditional fit errors are ranked last, and counted.
  grid <- if (p == 3) {
    polykde::fib_latt(grid_size)
  } else {
    rotasym::r_unif_sphere(n = grid_size, p = p)
  }
  logliks <- apply(grid, 1, function(theta) {
    tryCatch(conditional_fit(theta)$loglik, error = function(e) -Inf)
  })
  ranking <- order(logliks, decreasing = TRUE)
  best_axes <- grid[ranking[seq_len(min(starts, nrow(grid)))], , drop = FALSE]
  best <- best_optim(function(theta) -conditional_fit(theta)$loglik, best_axes,
                     reltol = 1e-12, maxit = 2000)

  fit <- conditional_fit(best$par)
  list(model = "tangent vMF", p = 2 * p - 1, loglik = fit$loglik,
       par = list(theta = fit$theta, kappa_V = fit$kappa_v, mu = fit$mu,
                  kappa = fit$kappa),
       safeguards = best$safeguards,
       grid_nonfinite = c(sum(!is.finite(logliks)), nrow(grid)))
}

# Assemble model-comparison statistics from fitted model objects
compare_models <- function(fits, n) {
  p <- vapply(fits, function(fit) as.numeric(fit[["p"]]), numeric(1))
  loglik <- vapply(fits, `[[`, 0, "loglik")
  table <- data.frame(model = vapply(fits, `[[`, "", "model"), p = p,
                      loglik = loglik, AIC = 2 * p - 2 * loglik,
                      BIC = log(n) * p - 2 * loglik)
  attr(table, "fits") <- fits
  table
}

}

## Manuscript table helpers
{

# Convert an internal model name to its LaTeX table label
latex_model <- function(model) {
  switch(model,
    "von Mises-Fisher" = "Von Mises--Fisher",
    "isotropic scaled vMF" = "Isotropic scaled von Mises--Fisher",
    "scaled vMF" = "Scaled von Mises--Fisher",
    "Kent" = "Kent",
    "tangent vMF" = "Tangent von Mises--Fisher",
    "skew vMF" = "Skew von Mises--Fisher",
    "Mobius-von Mises-Fisher" = "M\\\"obius--von Mises--Fisher",
    "spherical Cauchy" = "Spherical Cauchy",
    "Poisson-kernel" = "Poisson kernel",
    model
  )
}

# Format a model-comparison data frame as LaTeX table rows
table_lines <- function(table) {
  vapply(seq_len(nrow(table)), function(i) {
    sprintf("%s & $%d$ & $%.1f$ & $%.1f$ & $%.1f$\\\\",
            latex_model(table$model[i]), table$p[i], table$loglik[i],
            table$AIC[i], table$BIC[i])
  }, character(1))
}

}

## Figure helpers
{

# Relabel coordinates between this script's Hammer convention, in which the
# longitude and latitude of a point are atan2(x2, x1) and asin(x3), and the one
# of polykde::sph_to_hammer, which measures them from the third axis
hammer_relabel <- rbind(c(0, -1, 0), c(-1, 0, 0), c(0, 0, 1))

# Project longitude and latitude to Hammer equal-area coordinates
hammer_xy <- function(lon, lat) {
  polykde::sph_to_hammer(cbind(cos(lat) * cos(lon), cos(lat) * sin(lon),
                               sin(lat)) %*% hammer_relabel)
}

# Project points on S^2 to Hammer coordinates after applying a rotation
project_hammer <- function(x, rotation) {
  polykde::sph_to_hammer(rbind(x) %*% t(rotation) %*% hammer_relabel)
}

# Build a rotation matrix that sends a unit vector to the first coordinate axis
rotation_to_e1 <- function(a) {
  diag(c(1, -1, -1)) %*%
    t(sphunif::H_ab(a = drop(DirStats::normalize(a)), b = c(1, 0, 0)))
}

# Evaluate a spherical density on a Hammer projection raster
hammer_field <- function(dens, rotation, grid_size = 300) {
  xs <- seq(-2 * sqrt(2), 2 * sqrt(2), length.out = grid_size)
  ys <- seq(-sqrt(2), sqrt(2), length.out = grid_size %/% 2)
  grid <- as.matrix(expand.grid(x = xs, y = ys))
  inside <- 1 - (grid[, 1] / 4)^2 - (grid[, 2] / 2)^2 >= 0.5
  sphere_points <- polykde::hammer_to_sph(grid[inside, , drop = FALSE]) %*%
    hammer_relabel %*% rotation
  values <- rep(NA_real_, nrow(grid))
  values[inside] <- dens(sphere_points)
  list(xs = xs, ys = ys, z = matrix(values, length(xs), length(ys)))
}

# Insert NA gaps where a projected polyline crosses the antimeridian
na_break_jumps <- function(xy, lon) {
  jump <- c(FALSE, abs(diff(lon)) > pi)
  if (!any(jump)) {
    return(xy)
  }
  out <- xy[rep(seq_len(nrow(xy)), 1L + jump), , drop = FALSE]
  out[cumsum(1L + jump)[jump] - 1L, ] <- NA
  out
}

# Draw a light Hammer graticule on the active graphics device
hammer_decor <- function() {
  for (lon in c(-120, -60, 60, 120) * pi / 180) {
    lines(hammer_xy(lon, seq(-pi / 2, pi / 2, length.out = 80)),
          col = "grey80", lwd = 0.5)
  }
  for (lat in c(-60, -30, 30, 60) * pi / 180) {
    lines(hammer_xy(seq(-pi, pi, length.out = 160), lat),
          col = "grey80", lwd = 0.5)
  }
}

# Draw one Hammer panel with a density raster and optional overlays
hammer_panel <- function(file, field, palette, zlim, decorate, width = 3,
                         height = 1.6, mar = c(0.2, 0.2, 0.2, 0.2),
                         xlim = NULL, ylim = NULL, contour = FALSE,
                         use_dingbats = FALSE) {
  pdf(file, width = width, height = height, useDingbats = use_dingbats)
  on.exit(dev.off())
  par(mar = mar)

  args <- list(field$xs, field$ys, field$z, col = palette, zlim = zlim,
               asp = 1, axes = FALSE, xlab = "", ylab = "", useRaster = TRUE,
               xlim = xlim, ylim = ylim)
  do.call(image, Filter(Negate(is.null), args))

  if (contour) {
    contour(field$xs, field$ys, field$z, levels = pretty(c(0, 1), 7),
            add = TRUE, drawlabels = FALSE, col = adjustcolor("black", 0.22),
            lwd = 0.45)
  }

  theta <- seq(0, 2 * pi, length.out = 240)
  lines(2 * sqrt(2) * cos(theta), sqrt(2) * sin(theta), lwd = 1)
  decorate()
}

# Save a vertical colorbar PDF for Hammer panels
save_colorbar_vertical <- function(file, palette, zlim, ticks = pretty(zlim, 5),
                                   labels = ticks, width = 0.72, height = 1.6,
                                   nfine = 256) {
  pdf(file, width = width, height = height)
  on.exit(dev.off())
  par(mar = c(0.35, 0.15, 0.35, 1.75))
  colors <- grDevices::colorRampPalette(palette)(nfine)
  plot.new()
  plot.window(xlim = c(0, 1), ylim = zlim, xaxs = "i", yaxs = "i")
  rasterImage(grDevices::as.raster(matrix(rev(colors), ncol = 1)), 0, zlim[1],
              1, zlim[2], interpolate = TRUE)
  axis(4, at = ticks, labels = labels, las = 1, cex.axis = 0.8, tcl = -0.25,
       mgp = c(0, 0.35, 0), xpd = NA)
  box(lwd = 0.8)
}

}

}

## Application data
{

# Load the Ardo directions and fold both polarities into a common mode.
# The normal polarity is downward and northerly and the reversed one upward and
# southerly on the raw directions; PmagDiR::common_DI folds both into one mode,
# on which the modal separation below is computed.
paleomag_raw <- PmagDiR::Ardo_PmagDiR
paleomag_common <- PmagDiR::common_DI(paleomag_raw, down = TRUE)
paleomag_x <- dec_inc_to_sph(paleomag_common[[1]], paleomag_common[[2]])
normal <- paleomag_raw[[2]] > 0
n_normal <- sum(normal)
n_reversed <- sum(!normal)
mean_normal <- colMeans(paleomag_x[normal, , drop = FALSE])
mean_reversed <- colMeans(paleomag_x[!normal, , drop = FALSE])
reversal_angle <- angle_deg(drop(DirStats::normalize(mean_normal)),
                            drop(DirStats::normalize(mean_reversed)))

# Keep the short-period, non-fragmentary comet orbits with complete angles and
# convert their inclination and longitude of ascending node to orbit normals
comet_data <- sphunif::comets
comet_keep <- !(comet_data$class %in% c("HYP", "PAR")) &
  comet_data$per_y < 200 & !comet_data$frag &
  stats::complete.cases(comet_data[, c("i", "om")])
comet_data <- comet_data[which(comet_keep), ]
comet_x <- cbind(sin(comet_data$i) * sin(comet_data$om),
                 -sin(comet_data$i) * cos(comet_data$om), cos(comet_data$i))

}

# Folder of the figures of all blocks
dir.create("img", showWarnings = FALSE)

## Figure 1: Möbius-von Mises-Fisher shapes
run_fig <- FALSE
if (run_fig) {

# Overlay colors of the transport panels
transport_style <- list(source = adjustcolor("white", 0.55),
                        transported = adjustcolor("#D55E00", 0.95),
                        arrow = adjustcolor("#D55E00", 0.95))

# Rescale one Hammer raster to a per-panel display range
display_scale_field <- function(field, upper = 0.995, power = 0.5) {
  values <- field$z
  finite <- values[is.finite(values)]
  high <- as.numeric(quantile(finite, upper, names = FALSE))
  if (!is.finite(high) || high <= 0) {
    high <- max(finite)
  }
  field$z <- pmin(pmax(values / high, 0), 1)^power
  field
}

# Interpolate a great-circle path between two unit vectors
spherical_path <- function(x0, x1, n = 50) {
  theta <- acos(clamp_one(sum(x0 * x1)))
  weight <- seq(0, 1, length.out = n)
  path <- if (theta < 1e-8) {
    outer(1 - weight, x0) + outer(weight, x1)
  } else {
    outer(sin((1 - weight) * theta), x0) + outer(sin(weight * theta), x1)
  }
  DirStats::normalize(path)
}

# Draw a projected spherical path with an arrow
draw_path_arrow <- function(x0, x1, rotation, col, lwd = 0.85,
                            arrow_at = 0.82) {
  xy <- project_hammer(spherical_path(x0, x1, n = 56), rotation)
  lines(xy, col = col, lwd = lwd)
  segment_length <- rowSums((xy[-1, , drop = FALSE] -
                             xy[-nrow(xy), , drop = FALSE])^2)
  index <- max(1, min(nrow(xy) - 1, round(arrow_at * (nrow(xy) - 1))))
  if (sum((xy[index + 1, ] - xy[index, ])^2) <= 1e-5) {
    index <- which.max(segment_length)
  }
  if (length(index) && is.finite(segment_length[index]) &&
      segment_length[index] > 1e-5) {
    arrows(xy[index, 1], xy[index, 2], xy[index + 1, 1], xy[index + 1, 2],
           length = 0.045, lwd = lwd, col = col)
  }
}

# Draw a projected cosine ring around an axis
draw_transport_ring <- function(mu, Gamma, rotation, s, col, lty = 1, lwd = 1) {
  x <- transport_point(mu, Gamma, s, seq(0, 2 * pi, length.out = 361))
  view_points <- x %*% t(rotation)
  lines(na_break_jumps(project_hammer(x, rotation),
                       atan2(view_points[, 2], view_points[, 1])),
        col = col, lty = lty, lwd = lwd)
}

# Draw one Figure 1 panel showing a generated transport, and its mode or its
# small circle of maxima, with cosine ring about mu2, if given
draw_transport_panel <- function(file, field, quantile_fun, mu1, mu2, Gamma,
                                 rotation, palette, mode = NULL, ring = NULL) {
  half_width <- 2 * sqrt(2) * 1.015

  # Add transport rings, arrows, the two model axes, and the mode to the panel
  decorate <- function() {
    for (u in c(0.25, 0.5, 0.75)) {
      draw_transport_ring(mu2, Gamma, rotation, 2 * u - 1,
                          col = transport_style$source, lty = 2, lwd = 0.7)
      draw_transport_ring(mu2, Gamma, rotation, quantile_fun(u),
                          col = transport_style$transported, lty = 1,
                          lwd = 0.95)
    }
    for (u in c(0.25, 0.5, 0.75)) {
      for (phi in c(-2, -1, 0, 1, 2) * pi / 6) {
        x0 <- transport_point(mu2, Gamma, 2 * u - 1, phi)
        x1 <- transport_point(mu2, Gamma, quantile_fun(u), phi)
        if (sum((x1 - x0)^2) > 1e-7) {
          draw_path_arrow(x0, x1, rotation, col = transport_style$arrow,
                          lwd = 0.9, arrow_at = 0.84)
        }
      }
    }

    base_xy <- project_hammer(mu1, rotation)
    target_xy <- project_hammer(mu2, rotation)
    points(base_xy, pch = 3, lwd = 2.8, cex = 1.05, col = "black")
    points(base_xy, pch = 3, lwd = 1.5, cex = 1.05, col = "white")
    points(target_xy, pch = 4, lwd = 2.8, cex = 0.95, col = "white")
    points(target_xy, pch = 4, lwd = 1.7, cex = 0.95, col = "black")
    if (!is.null(mode)) {
      points(project_hammer(mode, rotation), pch = 21, cex = 0.7, lwd = 1,
             col = "black", bg = "white")
    }
    if (!is.null(ring)) {
      draw_transport_ring(mu2, Gamma, rotation, ring, col = "black", lty = 3,
                          lwd = 1.6)
    }
  }

  hammer_panel(file, field, palette, zlim = c(0, 1), decorate = decorate,
               height = 1.59, mar = c(0.05, 0.05, 0.05, 0.05),
               xlim = c(-half_width, half_width),
               ylim = c(-sqrt(2) * 1.02, sqrt(2) + 0.185), contour = TRUE)
}

# Draw the three Möbius-von Mises-Fisher panels of Figure 1, with kappa = 3 and
# rho = 1/2 and the axes 60, 120, and 180 degrees apart. The projection is
# centred on mu2, with mu1 on the horizontal through the centre, so that the
# great circle through both axes is the horizontal and the density is symmetric
# about it (Proposition 5). The antipodal panel has a ring of maxima, as kappa
# lies in (4 * rho / (1 + rho)^2, 4 * rho / (1 - rho)^2) = (0.89, 8), at the
# cosine t_star about mu2 of Corollary 3, drawn black and dotted.
mu2 <- c(1, 0, 0)
kappa <- 3
rho <- 0.5
angles <- c(60, 120, 180) * pi / 180
rotation <- diag(3)
t_star <- (1 + rho^2) / (2 * rho) - kappa * (1 - rho^2)^2 / (8 * rho^2)

# The rings are rotationally symmetric about mu2, but the fan of arrows is drawn
# at fixed azimuths, so the first vector of the tangent basis points to mu1
Gamma <- cbind(c(0, 1, 0), c(0, 0, 1))
palette <- hcl.colors(64, "viridis")
files <- paste0("img/fig1", c("a", "b", "c"), "-v2.pdf")
for (i in seq_along(angles)) {
  mu1 <- c(cos(angles[i]), sin(angles[i]), 0)
  dens <- function(u) d_mvmf(u, mu1, kappa, rho * mu2)
  field <- display_scale_field(hammer_field(dens, rotation, 600))
  oblique <- angles[i] < pi
  panel_mode <- if (oblique) mode_mvmf(mu1, kappa, rho * mu2) else NULL
  panel_ring <- if (oblique) NULL else t_star
  draw_transport_panel(files[i], field, q_proj(g_cauchy(rho)), mu1, mu2,
                       Gamma, rotation, palette, mode = panel_mode,
                       ring = panel_ring)
}

}

## Mode counts of the Möbius-von Mises-Fisher density on S^2
run_modes <- FALSE
if (run_modes) {

# Numerical check of Corollary 3(i), which the paper proves. Tuning choices,
# also printed below: a Fibonacci lattice of 2e4 points, neighbourhoods of 2.5
# lattice spacings, BFGS refinement as in count_modes_s2(), and local maxima
# taken as distinct when more than 0.5 degrees apart.
n_lattice <- 2e4
spacing <- sqrt(4 * pi / n_lattice)
lattice <- polykde::fib_latt(n_lattice)
neighbours <- lattice_neighbours(lattice, 2.5 * spacing)
delta <- 0.5 * pi / 180

# Grid of kappa, rho, and angle between the axes, the axes being placed in a
# fixed orientation that is generic with respect to the lattice
mode_grid <- expand.grid(kappa = c(0.5, 1, 2, 3, 5, 8, 12, 20, 40),
                         rho = c(0.1, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95),
                         angle = c(10, 30, 60, 90, 120, 150, 170, 175, 179))
mu2 <- drop(DirStats::normalize(c(1, 2, 3)))
e <- rotasym::Gamma_theta(mu2)[, 1]
mode_counts <- t(sapply(seq_len(nrow(mode_grid)), function(i) {
  angle <- mode_grid$angle[i] * pi / 180
  mu1 <- cos(angle) * mu2 + sin(angle) * e
  phi <- mode_grid$rho[i] * mu2
  count <- count_modes_s2(function(y) {
    d_mvmf(y, mu1, mode_grid$kappa[i], phi, log = TRUE)
  }, lattice, neighbours, delta)
  chord <- sqrt(colSums((t(count$modes) -
                           mode_mvmf(mu1, mode_grid$kappa[i], phi))^2))
  c(n_modes = nrow(count$modes), n_candidates = count$n_candidates,
    n_fail = count$n_fail, error = 2 * asin(min(chord) / 2) * 180 / pi)
}))

# Print the tuning choices and the counts
cat(sprintf(paste0("\n-- Mode counts of the MvMF density on S^2 --\n",
                   "Lattice: %d Fibonacci points (spacing %.2f deg); ",
                   "neighbourhood radius %.2f deg; distinct maxima > %.1f ",
                   "deg apart\nGrid: kappa in {%s}, rho in {%s}, angle in ",
                   "{%s} deg (%d settings)\n"),
            n_lattice, spacing * 180 / pi, 2.5 * spacing * 180 / pi,
            delta * 180 / pi, toString(unique(mode_grid$kappa)),
            toString(unique(mode_grid$rho)), toString(unique(mode_grid$angle)),
            nrow(mode_grid)))
cat("Settings by number of distinct local maxima:\n")
print(table(mode_counts[, "n_modes"]))
cat("Settings by number of lattice candidates:\n")
print(table(mode_counts[, "n_candidates"]))
cat(sprintf(paste0("BFGS runs not reporting convergence: %d\n",
                   "Largest distance between the counted mode and ",
                   "mode_mvmf(): %.1e deg\n"),
            sum(mode_counts[, "n_fail"]), max(mode_counts[, "error"])))

}

## Bootstrap of the paleomagnetic Möbius-von Mises-Fisher fit
run_boot <- FALSE
if (run_boot) {

# Tuning choices, printed with the summary by run_paleo. B = 1000 samples of
# the size n = 239 of the data are drawn from the MvMF fitted to them
# (parametric bootstrap) and, as a check that does not assume the model, from
# the data with replacement (nonparametric bootstrap). Each sample is refitted
# as the data are, by fit_mvmf() with its 50 starts, not from the fit to the
# data. For refits with kappa > 100, ridge_loglik() records the profile
# log-likelihood 10^4 times further along the ridge towards the boundary of the
# model, and the nonparametric resample indices are kept, to trace refits to
# copies of the outlying directions. Replicate b of both bootstraps uses the
# b-th L'Ecuyer-CMRG stream after set.seed(987202226), so the results depend
# neither on the 8 cores used nor on the chunks of 50 replicates. Each chunk is
# cached in R/tmp/paleo_boot/ (paths relative to mobius/, as img/), a relaunch
# skips the cached chunks, and a progress line per chunk is appended to
# R/tmp/paleo_boot.log. A refit that errors is kept, with its message, and
# counted by run_paleo, as are the warnings raised by each refit.
B <- 1000
chunk_size <- 50
n_cores <- 8
boot_seed <- 987202226
boot_types <- c("parametric", "nonparametric")
boot_dir <- "R/tmp/paleo_boot"
boot_log <- "R/tmp/paleo_boot.log"
dir.create(boot_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(list(B = B, chunk_size = chunk_size, n_cores = n_cores,
             seed = boot_seed, types = boot_types),
        file.path(boot_dir, "settings.rds"))

# Fit the truth with the default generator, as in run_paleo, which checks that
# both fits agree; a relaunch must find the cached truth
set.seed(1)
truth <- fit_mvmf(paleomag_x)
truth_file <- file.path(boot_dir, "truth.rds")
if (file.exists(truth_file)) {
  stopifnot(isTRUE(all.equal(readRDS(truth_file)$par, truth$par)))
} else {
  saveRDS(truth, truth_file)
}
phi_truth <- truth$par$rho * truth$par$mu2

# One L'Ecuyer-CMRG stream per replicate
old_kind <- RNGkind("L'Ecuyer-CMRG")
set.seed(boot_seed)
streams <- list(.Random.seed)
for (b in seq_len(B - 1)) {
  streams[[b + 1]] <- parallel::nextRNGStream(streams[[b]])
}

# Refit the b-th bootstrap sample and keep what run_paleo summarizes
boot_replicate <- function(b, type) {
  assign(".Random.seed", streams[[b]], envir = .GlobalEnv)
  n <- nrow(paleomag_x)
  ind <- NA
  y <- if (type == "parametric") {
    r_mvmf(n, truth$par$mu1, truth$par$kappa, phi_truth)
  } else {
    ind <- sample.int(n, size = n, replace = TRUE)
    paleomag_x[ind, ]
  }
  # Warnings raised in the forked workers would be lost, so count them here,
  # keeping the first message
  n_warnings <- 0
  first_warning <- NA
  fit <- withCallingHandlers(
    tryCatch(fit_mvmf(y), error = function(e) conditionMessage(e)),
    warning = function(w) {
      if (n_warnings == 0) {
        first_warning <<- conditionMessage(w)
      }
      n_warnings <<- n_warnings + 1
      invokeRestart("muffleWarning")
    })
  warned <- list(n_warnings = n_warnings, warning = first_warning)
  if (is.character(fit)) {
    return(c(list(b = b, error = fit), warned))
  }
  phi <- fit$par$rho * fit$par$mu2

  # For kappa > 100, the likelihood 10^4 times further along the ridge
  loglik_ridge <- NA
  if (fit$par$kappa > 100) {
    loglik_ridge <- tryCatch(ridge_loglik(y, fit$par),
                             error = function(e) NaN)
  }
  c(list(b = b, error = NA, loglik = fit$loglik,
         base = drop(mobius(fit$par$mu1, phi)),
         mode = mode_mvmf(fit$par$mu1, fit$par$kappa, phi),
         safeguards = fit$safeguards, ind = ind,
         loglik_ridge = loglik_ridge), fit$par, warned)
}

# Run the uncached chunks, caching each only when all its replicates returned
for (type in boot_types) {
  for (k in seq_len(B / chunk_size)) {
    chunk_file <- file.path(boot_dir, sprintf("%s_%02d.rds", type, k))
    if (file.exists(chunk_file)) {
      next
    }
    start <- Sys.time()
    ind <- (k - 1) * chunk_size + seq_len(chunk_size)
    replicates <- parallel::mclapply(ind, boot_replicate, type = type,
                                     mc.cores = n_cores)
    if (!all(sapply(replicates, is.list))) {
      stop(sprintf("A worker of %s chunk %d failed; it is not cached.", type,
                   k))
    }
    saveRDS(replicates, paste0(chunk_file, ".part"))
    file.rename(paste0(chunk_file, ".part"), chunk_file)
    cat(sprintf(paste0("%s %s chunk %02d/%02d (replicates %d-%d) in %.1f ",
                       "min, %d refits errored, %d warnings\n"),
                format(Sys.time(), "%Y-%m-%d %H:%M:%S"), type, k,
                B / chunk_size, min(ind), max(ind),
                as.numeric(difftime(Sys.time(), start, units = "mins")),
                sum(!is.na(sapply(replicates, `[[`, "error"))),
                sum(sapply(replicates, `[[`, "n_warnings"))),
        file = boot_log, append = TRUE)
  }
}
RNGkind(old_kind[1], old_kind[2], old_kind[3])

}

## Paleomagnetic directions application
run_paleo <- FALSE
if (run_paleo) {

# Fix seed, just in case
set.seed(1)

# Fit the competing paleomagnetic models directly on the application data
paleo_fits <- list(fit_vmf(paleomag_x), fit_srsvmf(paleomag_x),
                   fit_svmf(paleomag_x), fit_isvmf(paleomag_x),
                   fit_tvmf(paleomag_x), fit_mvmf(paleomag_x),
                   fit_kent(paleomag_x))
paleo_results <- compare_models(paleo_fits, nrow(paleomag_x))

# Print the model-comparison table used in the manuscript
cat(sprintf(
  paste0(
    "\n-- Paleomagnetic directions (Ardo section; n = %d; ",
    "%d normal, %d reversed;\n   modal means %.1f deg apart) --\n"),
  nrow(paleomag_x), n_normal, n_reversed, reversal_angle))
print(paleo_results, row.names = FALSE, digits = 3)

paleo_by_model <- setNames(paleo_fits, vapply(paleo_fits, `[[`, "", "model"))
kent_fit <- paleo_by_model[["Kent"]]
mvmf_fit <- paleo_by_model[["Mobius-von Mises-Fisher"]]

# Place the transported base location M_phi(mu1), the mode (Corollary 3), and
# the sample mean direction relative to the great circle through the fitted
# axes, about which the fitted density is symmetric (Proposition 5). The
# directions are written as an orthonormal basis (mu2, e) of the plane of the
# circle and its normal n.
mu1_hat <- mvmf_fit$par$mu1
mu2_hat <- mvmf_fit$par$mu2
phi_hat <- mvmf_fit$par$rho * mu2_hat
base_hat <- drop(mobius(mu1_hat, phi_hat))
mode_hat <- mode_mvmf(mu1_hat, mvmf_fit$par$kappa, phi_hat)
mean_hat <- drop(DirStats::normalize(colMeans(paleomag_x)))
e_hat <- mu1_hat - sum(mu1_hat * mu2_hat) * mu2_hat
e_hat <- e_hat / sqrt(sum(e_hat^2))
n_hat <- c(mu1_hat[2] * mu2_hat[3] - mu1_hat[3] * mu2_hat[2],
           mu1_hat[3] * mu2_hat[1] - mu1_hat[1] * mu2_hat[3],
           mu1_hat[1] * mu2_hat[2] - mu1_hat[2] * mu2_hat[1])
n_hat <- n_hat / sqrt(sum(n_hat^2))

# Draw Figure 2, the empirical and fitted MvMF maps, on the directions, the
# two fitted axes, the fitted mode, and the great circle through the axes, in
# the common normal polarity of the fits and of the text
plot_x <- paleomag_x
plot_mu1 <- mvmf_fit$par$mu1
plot_mu2 <- mvmf_fit$par$mu2
rotation <- rotation_to_e1(colMeans(plot_x))
palette <- hcl.colors(64, "viridis")
point_mu1 <- project_hammer(plot_mu1, rotation)
point_mu2 <- project_hammer(plot_mu2, rotation)
point_mode <- project_hammer(mode_hat, rotation)
point_data <- project_hammer(plot_x, rotation)
circle_angle <- seq(0, 2 * pi, length.out = 721)
plot_circle <- outer(cos(circle_angle), mu2_hat) +
  outer(sin(circle_angle), e_hat)
view_circle <- plot_circle %*% t(rotation)
point_circle <- na_break_jumps(project_hammer(plot_circle, rotation),
                               atan2(view_circle[, 2], view_circle[, 1]))
h_rot <- DirStats::bw_dir_rot(plot_x)
emp_field <- hammer_field(function(u) {
  DirStats::kde_dir(x = u, data = plot_x, h = h_rot)
}, rotation, 300)
mvmf_field <- hammer_field(function(u) {
  d_mvmf(u, plot_mu1, mvmf_fit$par$kappa, mvmf_fit$par$rho * plot_mu2)
}, rotation, 300)

# Saturate both rasters at a common cap and take square roots for the colors
ticks <- pretty(c(0, quantile(c(emp_field$z, mvmf_field$z), 0.995,
                              na.rm = TRUE)), 4)
cap <- max(ticks)
emp_field$z <- sqrt(pmin(emp_field$z, cap))
mvmf_field$z <- sqrt(pmin(mvmf_field$z, cap))
zlim <- c(0, sqrt(cap))

# Add the circle, the data points, the two fitted axes, and the fitted mode to a
# paleomagnetic map
decorate <- function() {
  hammer_decor()
  lines(point_circle, col = "white", lty = 2, lwd = 0.7)
  points(point_data, pch = 20, cex = 0.35, col = rgb(1, 1, 1, 0.55))
  points(point_mu1[1], point_mu1[2], pch = 3, lwd = 1.5)
  points(point_mu2[1], point_mu2[2], pch = 4, lwd = 2, cex = 1.2)
  points(point_mode, pch = 21, cex = 0.7, lwd = 1, col = "black",
         bg = "white")
}
hammer_panel("img/fig2a-v2.pdf", emp_field, palette, zlim, decorate)
hammer_panel("img/fig2b-v2.pdf", mvmf_field, palette, zlim, decorate)
save_colorbar_vertical("img/fig2bar-v2.pdf", palette, zlim,
                       ticks = sqrt(ticks), labels = ticks)

# Print the paleomagnetic LaTeX macros and table rows
paleo_order <- c("von Mises-Fisher", "skew vMF", "scaled vMF",
                 "isotropic scaled vMF", "tangent vMF",
                 "Mobius-von Mises-Fisher", "Kent")
paleo_table <- table_lines(
  paleo_results[match(paleo_order, paleo_results$model), ])
paleo_macros <- c(
  sprintf("\\newcommand{\\PaleoN}{%d}", nrow(paleomag_x)),
  sprintf("\\newcommand{\\PaleoNnorm}{%d}", n_normal),
  sprintf("\\newcommand{\\PaleoNrev}{%d}", n_reversed),
  sprintf("\\newcommand{\\PaleoRevAngle}{%.1f}", reversal_angle),
  sprintf("\\newcommand{\\PaleoMvMFKappa}{%.2f}", mvmf_fit$par$kappa),
  sprintf("\\newcommand{\\PaleoMvMFRho}{%.2f}", mvmf_fit$par$rho),
  sprintf("\\newcommand{\\PaleoMvMFAngle}{%.0f}",
          angle_deg(mvmf_fit$par$mu1, mvmf_fit$par$mu2)),
  sprintf("\\newcommand{\\PaleoKentBeta}{%.3f}", kent_fit$par$beta)
)
cat("\n== LaTeX for mobius_OT_v2.tex: paleomagnetic directions ==\n")
cat("\n% Preamble estimate macros\n")
cat(paleo_macros, sep = "\n")
cat("\n\n% Table tab:fit body (paleomagnetic directions)\n")
cat(paleo_table, sep = "\n")
cat("\n")

# Print the macros of the reading of the two fitted axes, with directions as
# (declination, inclination) in degrees in the common normal polarity
dec_inc_macro <- function(name, x) {
  angles <- sph_to_dec_inc(x)
  sprintf("\\newcommand{\\%s}{(%.0f^\\circ,%.0f^\\circ)}", name, angles[1],
          angles[2])
}
paleo_axes_macros <- c(
  dec_inc_macro("PaleoBase", base_hat),
  dec_inc_macro("PaleoMode", mode_hat),
  dec_inc_macro("PaleoMean", mean_hat),
  sprintf("\\newcommand{\\PaleoMeanCircle}{%.1f}",
          abs(asin(sum(mean_hat * n_hat))) * 180 / pi),
  sprintf("\\newcommand{\\PaleoMeanBase}{%.1f}", angle_deg(mean_hat, base_hat)),
  sprintf("\\newcommand{\\PaleoModeBase}{%.1f}", angle_deg(mode_hat, base_hat))
)
cat("\n% Preamble macros of the two fitted axes (Section 5.1)\n")
cat(paleo_axes_macros, sep = "\n")
cat("\n")

# Print the optimizer safeguard counts of the fits of Table 1
cat("\n-- Optimizer safeguards of the fits of Table 1 --\n")
for (fit in paleo_fits) {
  print_safeguards(fit)
}

# Fit the two-axis transported vMF with the angular central Gaussian, von
# Mises-Fisher, and Poisson-kernel targets, from seed 1
targets <- c("ACG", "vMF", "Poisson")
set.seed(1)
target_fits <- lapply(targets, fit_genmob_vmf, x = paleomag_x)

# Exclusion rule of the sensitivity analysis: drop the directions more than 60
# degrees from the sample mean direction. The cutoff is chosen from the
# distances printed below: it lies between the second and third farthest
# directions (62.4 and 48.2 degrees), so any cutoff between them drops the same
# two. A cutoff of 45 degrees, which drops two more, is refitted as a plausible
# alternative. Both refits use the fitters and seeds of the fits to all
# directions.
cutoffs <- c(60, 45)
mean_distance <- acos(clamp_one(drop(paleomag_x %*% mean_hat))) * 180 / pi
farthest <- order(mean_distance, decreasing = TRUE)[1:6]
kept_fits <- lapply(cutoffs, function(cutoff) {
  x <- paleomag_x[mean_distance <= cutoff, ]
  set.seed(1)
  fits <- list(fit_vmf(x), fit_srsvmf(x), fit_svmf(x), fit_isvmf(x),
               fit_tvmf(x), fit_mvmf(x), fit_kent(x))
  set.seed(1)
  c(fits, lapply(targets, fit_genmob_vmf, x = x))
})

# Print the ten fits, ranked, on all directions and without the directions
# beyond each cutoff, with their optimizer safeguards
paleo_sets <- c(list(c(paleo_fits, target_fits)), kept_fits)
set_n <- c(nrow(paleomag_x), sapply(cutoffs, function(cutoff) {
  sum(mean_distance <= cutoff)
}))
comparisons <- lapply(seq_along(paleo_sets), function(i) {
  compare_models(paleo_sets[[i]], set_n[i])
})
cat(sprintf(paste0("\n-- Sensitivity to the outlying directions --\n",
                   "Farthest directions from the sample mean direction ",
                   "(row: degrees): %s\n"),
            paste0(farthest, ": ", sprintf("%.1f", mean_distance[farthest]),
                   collapse = ", ")))
for (i in seq_along(comparisons)) {
  cat(sprintf("\n%s (n = %d; excluded rows: %s)\n",
              c("All directions", sprintf("Cutoff %d degrees", cutoffs))[i],
              set_n[i],
              if (i == 1) {
                "none"
              } else {
                toString(which(mean_distance > cutoffs[i - 1]))
              }))
  cmp <- comparisons[[i]]
  print(data.frame(model = cmp$model, p = cmp$p, loglik = round(cmp$loglik, 2),
                   AIC = round(cmp$AIC, 2), BIC = round(cmp$BIC, 2),
                   rank_AIC = rank(cmp$AIC), rank_BIC = rank(cmp$BIC)),
        row.names = FALSE)
  for (fit in paleo_sets[[i]][if (i == 1) 8:10 else seq_along(cmp$model)]) {
    print_safeguards(fit)
  }
}

# Print the body of Table 1 with the two-axis transported vMF of the other
# targets and with the columns without the directions beyond 60 degrees
table_models <- c("von Mises-Fisher", "skew vMF", "scaled vMF",
                  "isotropic scaled vMF", "tangent vMF", "Kent",
                  "Mobius-von Mises-Fisher",
                  paste0("transported vMF, ", targets, " target"))
table_labels <- c(sapply(table_models[1:6], latex_model),
                  "\\quad spherical Cauchy (M\\\"obius--von Mises--Fisher)",
                  "\\quad angular central Gaussian",
                  "\\quad von Mises--Fisher", "\\quad Poisson kernel")
all_rows <- comparisons[[1]][match(table_models, comparisons[[1]]$model), ]
kept_rows <- comparisons[[2]][match(table_models, comparisons[[2]]$model), ]
extended_table <- sprintf(paste0("%s & $%d$ & $%.1f$ & $%.1f$ & $%.1f$ & ",
                                 "$%.1f$ & $%.1f$ & $%.1f$\\\\"),
                          table_labels, all_rows$p, all_rows$loglik,
                          all_rows$AIC, all_rows$BIC, kept_rows$loglik,
                          kept_rows$AIC, kept_rows$BIC)
cat(paste0("\n% Table tab:fit body with the other targets and the ",
           "directions within 60 degrees\n"))
cat(extended_table[1:6], sep = "\n")
cat("\\multicolumn{8}{l}{Two-axis transported von Mises--Fisher, target:}\\\\",
    extended_table[7:10], sep = "\n")
cat("\n")

# Count the local maxima of the two-axis fits on S^2 by count_modes_s2(), with
# the settings of run_modes: a Fibonacci lattice of 2e4 points, neighbourhoods
# of 2.5 lattice spacings, and maxima merged when within 0.5 degrees. For the
# angular central Gaussian target with a < 1, k is not concave and Proposition 5
# does not ensure a single mode. Locate also the transported base mode M_G(mu1),
# where the transport M_G of a target other than the spherical Cauchy maps the
# cosine t = mu1'mu2 to F_G^{-1}((1 + t) / 2), found by uniroot() on the
# closed-form cdf (tol = 1e-12), and the tilt of the great circle through the
# axes from that of the MvMF.
transported_base <- function(fit) {
  t <- sum(fit$par$mu1 * fit$par$mu2)
  if (is.null(fit$cdf)) {
    return(drop(mobius(fit$par$mu1, fit$par$rho * fit$par$mu2)))
  }
  s <- uniroot(function(s) fit$cdf(s) - (1 + t) / 2, c(-1, 1),
               tol = 1e-12)$root
  drop(cosine_map(fit$par$mu1, fit$par$mu2, function(u) s))
}
plane_normal <- function(a, b) {
  normal <- c(a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3],
              a[1] * b[2] - a[2] * b[1])
  normal / sqrt(sum(normal^2))
}
n_lattice <- 2e4
lattice <- polykde::fib_latt(n_lattice)
neighbours <- lattice_neighbours(lattice, 2.5 * sqrt(4 * pi / n_lattice))
cat(paste0("-- Modes of the two-axis fits (lattice of 2e4 points, ",
           "neighbourhood 2.5 spacings, merged within 0.5 degrees) --\n"))
target_modes <- list()
for (i in 1:2) {
  fits <- paleo_sets[[i]][c(6, 8:10)]
  log_densities <- c(function(y) {
    d_mvmf(y, fits[[1]]$par$mu1, fits[[1]]$par$kappa,
           fits[[1]]$par$rho * fits[[1]]$par$mu2, log = TRUE)
  }, lapply(fits[-1], `[[`, "log_dens"))
  counts <- lapply(log_densities, count_modes_s2, lattice = lattice,
                   neighbours = neighbours, delta = 0.5 * pi / 180)
  mvmf_mode <- counts[[1]]$modes[1, ]
  mvmf_normal <- plane_normal(fits[[1]]$par$mu1, fits[[1]]$par$mu2)
  cat(sprintf("%s:\n", c("All directions", "Cutoff 60 degrees")[i]))
  for (j in seq_along(fits)) {
    modes <- counts[[j]]$modes
    base <- transported_base(fits[[j]])
    step <- sph_to_dec_inc(modes[1, ]) - sph_to_dec_inc(base)
    cat(sprintf(paste0("  %s: axes %.1f deg apart, shape %.3f; %d local ",
                       "maxima (%d BFGS runs not converged); mode (%.1f, ",
                       "%.1f), %.2f deg from the MvMF mode, %.2f deg from ",
                       "M_G(mu1), shallower %s, more westerly %s; great ",
                       "circle tilted %.1f deg from the MvMF one\n"),
                fits[[j]]$model,
                angle_deg(fits[[j]]$par$mu1, fits[[j]]$par$mu2),
                if (j == 1) fits[[j]]$par$rho else fits[[j]]$par$shape,
                nrow(modes), counts[[j]]$n_fail, sph_to_dec_inc(modes[1, ])[1],
                sph_to_dec_inc(modes[1, ])[2],
                angle_deg(modes[1, ], mvmf_mode), angle_deg(modes[1, ], base),
                step[2] < 0, (step[1] + 180) %% 360 < 180,
                acos(clamp_one(abs(sum(plane_normal(fits[[j]]$par$mu1,
                                                    fits[[j]]$par$mu2) *
                                       mvmf_normal)))) * 180 / pi))
  }
  a_hat <- fits[[2]]$par$shape
  cat(sprintf(paste0("  ACG target: a = %.3f, kappa = %.2f; the bimodality ",
                     "example of Section 4.3 needs orthogonal axes and kappa ",
                     "< 3 * (1 - a^2) / a^2 = %.2f\n"),
              a_hat, fits[[2]]$par$kappa, 3 * (1 - a_hat^2) / a_hat^2))
  target_modes[[i]] <- t(sapply(seq_along(fits), function(j) {
    c(n_modes = nrow(counts[[j]]$modes),
      angle = angle_deg(fits[[j]]$par$mu1, fits[[j]]$par$mu2),
      distance = angle_deg(counts[[j]]$modes[1, ], mvmf_mode),
      offset = angle_deg(counts[[j]]$modes[1, ], transported_base(fits[[j]])),
      tilt = acos(clamp_one(abs(sum(plane_normal(fits[[j]]$par$mu1,
                                                 fits[[j]]$par$mu2) *
                                    mvmf_normal)))) * 180 / pi)
  }))
}

# Locate the transported base mode and the mode of the MvMF fitted without the
# directions beyond 60 degrees, relative to those of the fit to all directions
kept_mvmf <- kept_fits[[1]][[6]]$par
kept_phi <- kept_mvmf$rho * kept_mvmf$mu2
kept_base <- drop(mobius(kept_mvmf$mu1, kept_phi))
kept_mode <- mode_mvmf(kept_mvmf$mu1, kept_mvmf$kappa, kept_phi)
cat(sprintf(paste0("MvMF without the directions beyond 60 degrees: kappa ",
                   "%.2f, rho %.2f, axes %.1f deg apart; M_phi(mu1) and mode ",
                   "%.2f and %.2f deg from those of the fit to all ",
                   "directions; mode %.2f deg beyond M_phi(mu1)\n"),
            kept_mvmf$kappa, kept_mvmf$rho,
            angle_deg(kept_mvmf$mu1, kept_mvmf$mu2),
            angle_deg(kept_base, base_hat), angle_deg(kept_mode, mode_hat),
            angle_deg(kept_mode, kept_base)))

# Check whether the two-axis angular central Gaussian fit lies in the scaled
# vMF family of Scealy and Wood (2019), whose mean direction is an eigenvector
# of the second-moment matrix (their Proposition 3). The moments are computed by
# the midpoint rule on an n_theta x (2 * n_theta) grid in spherical
# coordinates, with n_theta = 1000 and, to gauge the error, 500; as a control,
# the same with mu1 rotated, in the plane of the axes, to be orthogonal to mu2,
# where the law is a scaled vMF.
acg_fit <- target_fits[[1]]$par
e_acg <- drop(DirStats::normalize(acg_fit$mu1 -
                                  sum(acg_fit$mu1 * acg_fit$mu2) * acg_fit$mu2))
eigen_angle <- function(log_dens, n_theta) {
  theta <- (seq_len(n_theta) - 0.5) * pi / n_theta
  grid <- expand.grid(theta = theta, phi = c(theta, theta + pi))
  y <- cbind(sin(grid$theta) * cos(grid$phi), sin(grid$theta) * sin(grid$phi),
             cos(grid$theta))
  w <- exp(log_dens(y)) * sin(grid$theta) * (pi / n_theta)^2
  m <- drop(DirStats::normalize(colSums(w * y)))
  vectors <- eigen(crossprod(y * sqrt(w)), symmetric = TRUE)$vectors
  c(mass = sum(w),
    angle = min(acos(clamp_one(abs(drop(crossprod(vectors, m)))))) * 180 / pi)
}
acg_eigen <- sapply(list(acg_fit$mu1, e_acg), function(mu1) {
  log_dens <- function(y) {
    d_genmob_vmf(y, mu1, acg_fit$kappa, acg_fit$mu2, g_acg(acg_fit$shape),
                 cdf = cdf_acg_s2(acg_fit$shape), log = TRUE)
  }
  fine <- eigen_angle(log_dens, 1000)
  coarse <- eigen_angle(log_dens, 500)
  cat(sprintf(paste0("Two-axis ACG fit with axes %.1f deg apart: mean ",
                     "direction %.4f deg from the nearest eigenvector of ",
                     "E(YY') (%.4f deg on the coarse grid; total mass %.6f)\n"),
              angle_deg(mu1, acg_fit$mu2), fine["angle"], coarse["angle"],
              fine["mass"]))
  fine
})

# Summarize the bootstraps cached by run_boot, which stops here if the cache
# is incomplete
boot_dir <- "R/tmp/paleo_boot"
boot_settings <- readRDS(file.path(boot_dir, "settings.rds"))
truth <- readRDS(file.path(boot_dir, "truth.rds"))
cat(sprintf(paste0("\n-- Bootstrap of the MvMF fit (B = %d per type, ",
                   "L'Ecuyer-CMRG streams from set.seed(%d), %d cores, ",
                   "chunks of %d) --\nBootstrap truth vs the fit of Table 1: ",
                   "|log-likelihood difference| %.1e, largest parameter ",
                   "difference %.1e\n"),
            boot_settings$B, boot_settings$seed, boot_settings$n_cores,
            boot_settings$chunk_size, abs(truth$loglik - mvmf_fit$loglik),
            max(abs(unlist(truth$par) - unlist(mvmf_fit$par)))))
boot_summaries <- list()
n_chunks <- boot_settings$B / boot_settings$chunk_size
for (type in boot_settings$types) {
  files <- file.path(boot_dir, sprintf("%s_%02d.rds", type, seq_len(n_chunks)))
  if (!all(file.exists(files))) {
    stop("The bootstrap cache in R/tmp/paleo_boot/ is incomplete.")
  }
  replicates <- do.call(c, lapply(files, readRDS))
  failed <- !is.na(sapply(replicates, `[[`, "error"))
  ok <- replicates[!failed]
  s <- sapply(ok, function(r) {
    c(r$safeguards[c("n_starts", "n_error", "n_nonconv", "n_maxit",
                     "n_polish_error", "n_polish_nonconv", "n_eval",
                     "n_penalized")],
      best_nonconv = r$safeguards$convergence != 0,
      near = sum(r$safeguards$values - min(r$safeguards$values) < 0.01))
  })
  s <- matrix(unlist(s), nrow = nrow(s), dimnames = dimnames(s))
  boot <- data.frame(
    kappa = sapply(ok, `[[`, "kappa"), rho = sapply(ok, `[[`, "rho"),
    angle = sapply(ok, function(r) angle_deg(r$mu1, r$mu2)),
    mu1 = sapply(ok, function(r) angle_deg(r$mu1, mvmf_fit$par$mu1)),
    mu2 = sapply(ok, function(r) angle_deg(r$mu2, mvmf_fit$par$mu2)),
    base = sapply(ok, function(r) angle_deg(r$base, base_hat)),
    mode = sapply(ok, function(r) angle_deg(r$mode, mode_hat)),
    mode_base = sapply(ok, function(r) angle_deg(r$mode, r$base)),
    shallower = sapply(ok, function(r) {
      sph_to_dec_inc(r$mode)[2] < sph_to_dec_inc(r$base)[2]
    }),
    westerly = sapply(ok, function(r) {
      ((sph_to_dec_inc(r$mode)[1] - sph_to_dec_inc(r$base)[1] + 180) %% 360) <
        180
    }),
    ridge_change = sapply(ok, function(r) r$loglik_ridge - r$loglik),
    outlying_copies = sapply(ok, function(r) {
      sum(mean_distance[r$ind] > cutoffs[1])
    }))
  boot_summaries[[type]] <- list(draws = boot, safeguards = s)
  cat(sprintf(paste0("%s: %d refits, %d errored; starts %d, errored %d, not ",
                     "converged %d (maxit reached %d), polish errored %d, ",
                     "polish not converged %d; replicates whose best run ",
                     "did not converge %d; ",
                     "penalized evaluations %d/%d; starts within 0.01 of the ",
                     "optimum: median %.1f of %d, minimum %d; largest rho ",
                     "%.3f (cap 0.999)\n"),
              type, length(replicates), sum(failed), sum(s["n_starts", ]),
              sum(s["n_error", ]), sum(s["n_nonconv", ]), sum(s["n_maxit", ]),
              sum(s["n_polish_error", ]), sum(s["n_polish_nonconv", ]),
              sum(s["best_nonconv", ]), sum(s["n_penalized", ]),
              sum(s["n_eval", ]), median(s["near", ]), s["n_starts", 1],
              min(s["near", ]), max(boot$rho)))
  n_warnings <- sapply(replicates, `[[`, "n_warnings")
  cat(sprintf("  Warnings: %d, in %d refits; first message: %s\n",
              sum(n_warnings), sum(n_warnings > 0),
              replicates[[which.max(n_warnings > 0)]]$warning))
  cat("  Quantiles (0, 2.5, 25, 50, 75, 97.5, 100%):\n")
  print(round(t(sapply(boot[1:8], quantile,
                       probs = c(0, 0.025, 0.25, 0.5, 0.75, 0.975, 1))), 3))
  cat("  Upper quantiles (97, 97.5, 98, 99%):\n")
  print(round(t(sapply(boot[1:3], quantile,
                       probs = c(0.97, 0.975, 0.98, 0.99))), 3))
  cat(sprintf(paste0("  Mode shallower than M_phi(mu1) in %.1f%%, more ",
                     "westerly in %.1f%%, both in %.1f%% of the refits\n"),
              100 * mean(boot$shallower), 100 * mean(boot$westerly),
              100 * mean(boot$shallower & boot$westerly)))
  ridge <- boot$kappa > 100
  cat(sprintf(paste0("  Refits at the spherical Cauchy limit, kappa < 0.01: ",
                     "%d (smallest kappa %.1e)\n"),
              sum(boot$kappa < 0.01), min(boot$kappa)))
  cat(sprintf("  Refits with kappa > 100: %.1f%%\n", 100 * mean(ridge)))
  if (any(ridge)) {
    cat(sprintf(paste0("  ... with axes %.1f to %.1f deg apart and rho from ",
                       "%.3f to %.3f; their log-likelihood 10^4 times further ",
                       "along the ridge changes by %.4f to %.4f (%d failed ",
                       "checks)\n"),
                min(boot$angle[ridge]), max(boot$angle[ridge]),
                min(boot$rho[ridge]), max(boot$rho[ridge]),
                min(boot$ridge_change[ridge], na.rm = TRUE),
                max(boot$ridge_change[ridge], na.rm = TRUE),
                sum(is.na(boot$ridge_change[ridge]))))
  }

  # Refits off the ridge whose transported base mode is far from that of the
  # fit to the data, and their resamples' copies of the outlying directions
  far <- boot$base > 10 & !ridge
  cat(sprintf(paste0("  Refits with kappa <= 100 and M_phi(mu1) more than ",
                     "10 deg from the fitted one: %d"), sum(far)))
  if (any(far)) {
    cat(sprintf(paste0(", with kappa %.2f to %.2f, rho %.3f to %.3f, axes ",
                       "%.1f to %.1f deg apart, M_phi(mu1) %.1f to %.1f deg ",
                       "away"),
                min(boot$kappa[far]), max(boot$kappa[far]),
                min(boot$rho[far]), max(boot$rho[far]),
                min(boot$angle[far]), max(boot$angle[far]),
                min(boot$base[far]), max(boot$base[far])))
  }
  cat(sprintf(paste0("\n  Largest distance of M_phi(mu1) from the fitted ",
                     "one below 10 deg: %.1f deg\n"),
              max(boot$base[boot$base <= 10])))
  if (type == "nonparametric") {
    cat(sprintf(paste0("  Of those %d refits, %d come from resamples with ",
                       "copies of the outlying directions; over the %d ",
                       "resamples without copies, M_phi(mu1) is at most ",
                       "%.1f deg from the fitted one. Copies of the outlying ",
                       "directions in the resamples of those refits and, in ",
                       "brackets, of all:\n"),
                sum(far), sum(boot$outlying_copies[far] > 0),
                sum(boot$outlying_copies == 0),
                max(boot$base[boot$outlying_copies == 0])))
    print(rbind(far = table(factor(boot$outlying_copies[far], 0:8)),
                all = table(factor(boot$outlying_copies, 0:8))))
  }

  # Count by 10 degrees with base::cut(), as PmagDiR masks cut()
  cat("  Angle between the axes, counts by 10 degrees:\n")
  print(table(base::cut(boot$angle, seq(0, 180, by = 10))))
  cat("  Distance of mu1 to the fitted mu1, counts by 10 degrees:\n")
  print(table(base::cut(boot$mu1, seq(0, 180, by = 10))))
}

# Summarize the optimizer safeguards of the 30 fits of the sensitivity analysis
optimized <- Filter(function(fit) !is.null(fit$safeguards),
                    unlist(paleo_sets, recursive = FALSE))
runs <- c(lapply(optimized, `[[`, "safeguards"),
          lapply(optimized, `[[`, "safeguards_restart"))
runs <- Filter(Negate(is.null), runs)
nonconv <- sapply(runs, `[[`, "n_nonconv")
penalized <- 100 * sapply(runs, function(s) s$n_penalized / s$n_eval)
cat(sprintf(paste0("\nOptimizer runs of the %d optimized fits on the three ",
                   "data sets: best run converged in %d of %d; most starts ",
                   "not converged in a run %d; largest share of penalized ",
                   "evaluations %.1f%%\n"),
            length(optimized),
            sum(sapply(runs, function(s) s$convergence == 0)), length(runs),
            max(nonconv), max(penalized)))

# Print the macros of the paragraphs of Section 5.1 added in the revision
boot_macros <- function(prefix, summary) {
  draws <- summary$draws
  safeguards <- summary$safeguards
  radius <- function(x) quantile(x, 0.95, names = FALSE)
  lower <- function(x) quantile(x, 0.025, names = FALSE)
  ridge <- draws$kappa > 100
  far <- draws$base > 10 & !ridge
  c(sprintf("\\newcommand{\\%sKappaLow}{%.1f}", prefix, lower(draws$kappa)),
    sprintf("\\newcommand{\\%sRhoLow}{%.2f}", prefix, lower(draws$rho)),
    sprintf("\\newcommand{\\%sAngleLow}{%.0f}", prefix, lower(draws$angle)),
    sprintf("\\newcommand{\\%sMuOne}{%.0f}", prefix, radius(draws$mu1)),
    sprintf("\\newcommand{\\%sMuTwo}{%.0f}", prefix, radius(draws$mu2)),
    sprintf("\\newcommand{\\%sBase}{%.1f}", prefix, radius(draws$base)),
    sprintf("\\newcommand{\\%sMode}{%.1f}", prefix, radius(draws$mode)),
    sprintf("\\newcommand{\\%sShallow}{%.1f}", prefix,
            100 * mean(draws$shallower & draws$westerly)),
    sprintf("\\newcommand{\\%sRidge}{%.1f}", prefix, 100 * mean(ridge)),
    sprintf("\\newcommand{\\%sRidgeAngle}{%.0f}", prefix,
            floor(min(c(180, draws$angle[ridge])))),
    sprintf("\\newcommand{\\%sRidgeFlat}{%.2f}", prefix,
            max(c(0, abs(draws$ridge_change[ridge])), na.rm = TRUE)),
    if (!all(is.na(draws$outlying_copies))) {
      c(sprintf("\\newcommand{\\%sFar}{%d}", prefix, sum(far)),
        sprintf("\\newcommand{\\%sFarCopies}{%d}", prefix,
                sum(draws$outlying_copies[far] > 0)),
        sprintf("\\newcommand{\\%sFarMeanCopies}{%.1f}", prefix,
                mean(draws$outlying_copies[far])),
        sprintf("\\newcommand{\\%sMeanCopies}{%.1f}", prefix,
                mean(draws$outlying_copies)),
        sprintf("\\newcommand{\\%sNoCopyBase}{%.1f}", prefix,
                max(draws$base[draws$outlying_copies == 0])))
    },
    sprintf("\\newcommand{\\%sNonconv}{%.0f}", prefix,
            100 * sum(safeguards["n_nonconv", ]) /
              sum(safeguards["n_starts", ])),
    sprintf("\\newcommand{\\%sPolishNonconv}{%d}", prefix,
            sum(safeguards["n_polish_nonconv", ])))
}
kept_loglik <- setNames(comparisons[[2]]$loglik, comparisons[[2]]$model)
paleo_revision_macros <- c(
  sprintf("\\newcommand{\\PaleoCutoff}{%d}", cutoffs[1]),
  sprintf("\\newcommand{\\PaleoNkept}{%d}", set_n[2]),
  sprintf("\\newcommand{\\PaleoCutoffAlt}{%d}", cutoffs[2]),
  sprintf("\\newcommand{\\PaleoNkeptAlt}{%d}", set_n[3]),
  sprintf("\\newcommand{\\PaleoFarOne}{%.1f}", mean_distance[farthest[1]]),
  sprintf("\\newcommand{\\PaleoFarTwo}{%.1f}", mean_distance[farthest[2]]),
  sprintf("\\newcommand{\\PaleoFarThree}{%.1f}",
          mean_distance[farthest[3]]),
  sprintf("\\newcommand{\\PaleoMaxNonconv}{%d}", max(nonconv)),
  sprintf("\\newcommand{\\PaleoMaxPenalized}{%.1f}", max(penalized)),
  sprintf("\\newcommand{\\PaleoTargetAngleMin}{%.0f}",
          min(target_modes[[1]][, "angle"])),
  sprintf("\\newcommand{\\PaleoTargetAngleMax}{%.0f}",
          max(target_modes[[1]][, "angle"])),
  sprintf("\\newcommand{\\PaleoTargetModeMax}{%.1f}",
          max(target_modes[[1]][, "distance"])),
  sprintf("\\newcommand{\\PaleoTargetModeMaxKept}{%.1f}",
          max(target_modes[[2]][, "distance"])),
  sprintf("\\newcommand{\\PaleoTargetRange}{%.1f}",
          diff(range(comparisons[[1]]$loglik[c(6, 8:10)]))),
  sprintf("\\newcommand{\\PaleoOffsetCauchy}{%.1f}",
          target_modes[[1]][1, "offset"]),
  sprintf("\\newcommand{\\PaleoOffsetACG}{%.1f}",
          target_modes[[1]][2, "offset"]),
  sprintf("\\newcommand{\\PaleoOffsetVMF}{%.1f}",
          target_modes[[1]][3, "offset"]),
  sprintf("\\newcommand{\\PaleoOffsetPoisson}{%.1f}",
          target_modes[[1]][4, "offset"]),
  sprintf("\\newcommand{\\PaleoTiltACG}{%.1f}", target_modes[[1]][2, "tilt"]),
  sprintf("\\newcommand{\\PaleoTiltVMF}{%.1f}", target_modes[[1]][3, "tilt"]),
  sprintf("\\newcommand{\\PaleoTiltPoisson}{%.1f}",
          target_modes[[1]][4, "tilt"]),
  sprintf("\\newcommand{\\PaleoTargetGain}{%.1f}",
          kept_loglik[["transported vMF, vMF target"]] -
            kept_loglik[["Mobius-von Mises-Fisher"]]),
  sprintf("\\newcommand{\\PaleoKeptBase}{%.1f}",
          angle_deg(kept_base, base_hat)),
  sprintf("\\newcommand{\\PaleoKeptMode}{%.1f}",
          angle_deg(kept_mode, mode_hat)),
  sprintf("\\newcommand{\\PaleoACGa}{%.2f}", acg_fit$shape),
  sprintf("\\newcommand{\\PaleoACGEigen}{%.2f}", acg_eigen["angle", 1]),
  sprintf("\\newcommand{\\PaleoBootB}{%d}", boot_settings$B),
  boot_macros("PaleoBoot", boot_summaries$parametric),
  boot_macros("PaleoNpBoot", boot_summaries$nonparametric))
cat("\n% Preamble macros of the revision of Section 5.1\n")
cat(paleo_revision_macros, sep = "\n")
cat("\n")

}

## Short-period comet application
run_comet <- FALSE
if (run_comet) {

# Fix seed, just in case
set.seed(1)

# Fit the four rotationally symmetric models used for the comet comparison
comet_fits <- list(fit_vmf(comet_x), fit_cauchy(comet_x), fit_poisson(comet_x),
                   fit_isvmf(comet_x))
comet_results <- compare_models(comet_fits, nrow(comet_x))

# Print the model-comparison table used in the manuscript
cat(sprintf("\n-- Short-period comets (n = %d) --\n", nrow(comet_x)))
print(comet_results, row.names = FALSE)

# Draw Figure 3, the projected ECDF against the fitted projected cdfs, with a
# 95% Kolmogorov-Smirnov band and a 95% pointwise band
set.seed(2)
z_axis <- c(0, 0, 1)

# Inclinations in degrees, on the square-root scale of the horizontal axis
to_plot_value <- function(s) sqrt(acos(clamp_one(s)) * 180 / pi)
comet_values <- to_plot_value(drop(comet_x %*% z_axis))
comet_n <- length(comet_values)
empirical_cdf <- ecdf(comet_values)
comet_order <- c("von Mises-Fisher", "spherical Cauchy", "Poisson-kernel",
                 "isotropic scaled vMF")
comet_labels <- c("Von Mises-Fisher", "Spherical Cauchy", "Poisson kernel",
                  "Isotropic scaled vMF")
comet_colors <- c("#1b9e77", "#7570b3", "#e7298a", "#d95f02")
comet_by_model <- setNames(comet_fits, vapply(comet_fits, `[[`, "", "model"))
comet_cdfs <- setNames(lapply(comet_order, function(model) {
  ecdf(to_plot_value(drop(r_fitted(comet_by_model[[model]], 2e5) %*% z_axis)))
}), comet_order)

# The 95% Kolmogorov-Smirnov constant, and the staircase the bands are drawn on
eps <- 1.3581 / sqrt(comet_n)
x_range <- c(0, sqrt(180))
x_grid <- seq(x_range[1], x_range[2], length.out = 512L)
empirical_grid <- empirical_cdf(x_grid)
knots <- sort(unique(comet_values))
boundaries <- c(x_range[1], knots, x_range[2])
ecdf_level <- c(0, empirical_cdf(knots))
step_x <- c(boundaries[1L],
            rep(boundaries[-c(1L, length(boundaries))], each = 2L),
            boundaries[length(boundaries)])

# Expand interval levels to staircase coordinates, clipped to [0, 1]
staircase <- function(epsilon) {
  rep(pmin(pmax(ecdf_level + epsilon, 0), 1), each = 2L)
}

pdf("img/fig3.pdf", width = 8, height = 4)
par(mar = c(3.6, 3.8, 0.6, 0.8), mgp = c(2.3, 0.8, 0), cex = 1.1)
plot(x_range, c(0, 1), type = "n", xlab = "Inclination  i  (degrees)",
     ylab = "Cumulative probability", xaxt = "n")
degree_ticks <- c(0, 5, 10, 20, 30, 45, 60, 90, 135, 180)
axis(1, at = sqrt(degree_ticks), labels = degree_ticks)
polygon(c(step_x, rev(step_x)), c(staircase(eps), rev(staircase(-eps))),
        col = "grey78", border = NA)
lines(step_x, staircase(eps), col = "grey45", lwd = 0.6)
lines(step_x, staircase(-eps), col = "grey45", lwd = 0.6)

# Draw the ECDF over its competitors, and the best model over everything
comet_best <- match("isotropic scaled vMF", comet_order)
for (i in setdiff(seq_along(comet_order), comet_best)) {
  lines(x_grid, comet_cdfs[[i]](x_grid), col = comet_colors[i], lwd = 2)
}
lines(step_x, staircase(0), col = "black", lwd = 1.6)
pointwise_width <- qnorm(0.975) *
  sqrt(ecdf_level * (1 - ecdf_level) / comet_n)
lines(step_x, staircase(pointwise_width), col = "grey45", lwd = 0.9, lty = 2)
lines(step_x, staircase(-pointwise_width), col = "grey45", lwd = 0.9, lty = 2)
lines(x_grid, comet_cdfs[[comet_best]](x_grid), col = comet_colors[comet_best],
      lwd = 2)
legend("right", bty = "n", lwd = c(1.6, rep(2, length(comet_colors))),
       col = c("black", comet_colors), legend = c("ECDF", comet_labels),
       cex = 0.9)
legend("bottomright", bty = "n", cex = 0.9, seg.len = 1.8,
       legend = c("95% Simultaneous CB", "95% Pointwise CB"),
       pch = c(22L, NA), pt.bg = c("grey78", NA), pt.cex = 2,
       lty = c(0L, 2L), lwd = c(0.8, 0.9), col = c("grey45", "grey45"))
dev.off()

# Print the comet LaTeX table rows
comet_table <- table_lines(comet_results)
cat(comet_table, sep = "\n")

# Print the optimizer safeguard counts of the fits of Table 2
cat("\n-- Optimizer safeguards of the fits of Table 2 --\n")
for (fit in comet_fits) {
  print_safeguards(fit)
}

# Fit two two-axis models as a check that the paper does not report, as the
# normals are not rejected as rotationally symmetric: the MvMF, which nests the
# spherical Cauchy (kappa = 0), and the angular central Gaussian transport,
# which nests the isotropic scaled vMF (mu1 = mu2). Their warnings are counted,
# keeping the first message: before log_d_vmf() excluded denormal kappa, the
# MvMF fit raised besselI() warnings at kappa = 4.9e-324.
count_warnings <- function(expr) {
  n_warnings <- 0
  first_warning <- NA
  value <- withCallingHandlers(expr, warning = function(w) {
    if (n_warnings == 0) {
      first_warning <<- conditionMessage(w)
    }
    n_warnings <<- n_warnings + 1
    invokeRestart("muffleWarning")
  })
  c(value, n_warnings = n_warnings, warning = first_warning)
}
set.seed(1)
comet_two_axis <- list(count_warnings(fit_mvmf(comet_x)),
                       count_warnings(fit_genmob_vmf(comet_x, "ACG")))
comet_loglik <- setNames(comet_results$loglik, comet_results$model)
cat("\n-- Two-axis fits to the comet normals (check) --\n")
print(compare_models(comet_two_axis, nrow(comet_x)), row.names = FALSE)
for (fit in comet_two_axis) {
  print_safeguards(fit)
}
cat(sprintf(paste0("Log-likelihood gain of the MvMF over the spherical ",
                   "Cauchy, with 3 more parameters: %.2f; of the two-axis ",
                   "ACG transport over the isotropic scaled vMF, with 2 ",
                   "more: %.2f. Warnings: %d (%s) and %d (%s)\n"),
            comet_two_axis[[1]]$loglik - comet_loglik[["spherical Cauchy"]],
            comet_two_axis[[2]]$loglik -
              comet_loglik[["isotropic scaled vMF"]],
            comet_two_axis[[1]]$n_warnings, comet_two_axis[[1]]$warning,
            comet_two_axis[[2]]$n_warnings, comet_two_axis[[2]]$warning))

}
