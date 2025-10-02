# ---- quiet installs & loads (atelier-ready) ----
pkgs <- c("plotly")
to_install <- setdiff(pkgs, rownames(installed.packages()))
if (length(to_install)) install.packages(to_install, quiet = TRUE)
suppressPackageStartupMessages(invisible(lapply(pkgs, require, character.only = TRUE)))

# -------------------------
# Parameters (feel free to tweak)
# -------------------------
sigma <- 2.0      # CRRA (sigma = 1 handled as log)
eta   <- 2.0      # inverse Frisch
gamma <- 1.0      # disutility scale
beta  <- 0.98
r     <- 0.02
hbar  <- 1.0
w1    <- 1.0; w2 <- 1.0
y1    <- 0.5; T1 <- 0.0
y2    <- 0.5; T2 <- 0.0

# -------------------------
# Helpers
# -------------------------
crra_u <- function(C, sigma){
  stopifnot(all(C > 0))
  if (abs(sigma - 1) < 1e-8) log(C) else (C^(1 - sigma) - 1)/(1 - sigma)
}

U_fun <- function(C1, L1, L2, pars){
  with(pars, {
    N1 <- hbar - L1; N2 <- hbar - L2
    stopifnot(all(N1 >= 0), all(N2 >= 0), all(C1 > 0))
    Uc <- crra_u(C1, sigma) + beta * crra_u(mu * C1, sigma)
    Ud <- gamma * ((N1)^(1 + eta) + 1)/(1 + eta) +
      beta  * gamma * ((N2)^(1 + eta) + 1)/(1 + eta)
    Uc - Ud
  })
}

# Budget plane: [1 + mu/(1+r)] C1 = w1*(hbar - L1) + m1 + [w2*(hbar - L2) + m2]/(1+r)
C1_budget <- function(L1, L2, pars){
  with(pars, {
    m1 <- y1 - T1; m2 <- y2 - T2
    theta <- 1 / (1 + mu/(1 + r))
    C1 <- theta * ( w1*(hbar - L1) + m1 + (w2*(hbar - L2) + m2)/(1 + r) )
    C1
  })
}

# Keep-matrix-shape helper (prevents pmax from dropping dims)
clamp_nonneg <- function(M) { M[M < 0] <- 0; M }

# Indifference surface: C1(L1,L2 | U0) with sigma != 1 and sigma == 1
C1_indiff <- function(L1, L2, U0, pars){
  with(pars, {
    # Maintain matrix shape
    N1 <- clamp_nonneg(hbar - L1)
    N2 <- clamp_nonneg(hbar - L2)
    
    G  <- gamma * ((N1)^(1 + eta) + 1)/(1 + eta) +
      beta  * gamma * ((N2)^(1 + eta) + 1)/(1 + eta)
    
    C1 <- matrix(NA_real_, nrow = nrow(L1), ncol = ncol(L1))
    if (abs(sigma - 1) < 1e-8) {
      # log case: U = ln C1 + beta ln(mu C1) - G = (1+beta) ln C1 + beta ln mu - G
      C1[] <- exp( (U0 + G - beta*log(mu)) / (1 + beta) )
    } else {
      K  <- 1 + beta * mu^(1 - sigma)
      base <- ((1 + beta) + (1 - sigma) * (U0 + G)) / K
      base[base <= 0] <- NA_real_
      C1[] <- base^(1/(1 - sigma))
    }
    C1
  })
}

solve_optimum <- function(pars){
  with(pars, {
    A  <- 1 + mu/(1 + r)
    A1 <- (w1/gamma)^(1/eta)
    A2 <- (w2/gamma)^(1/eta) * mu^(-sigma/eta)
    B  <- w1*A1 + (w2/(1 + r))*A2
    PVm <- (y1 - T1) + (y2 - T2)/(1 + r)
    f  <- function(C1) A*C1 - PVm - B*C1^(-sigma/eta)
    C1_star <- uniroot(f, c(1e-10, 1e6))$root
    L1_star <- hbar - A1*C1_star^(-sigma/eta)
    L2_star <- hbar - A2*C1_star^(-sigma/eta)
    list(C1 = C1_star, L1 = L1_star, L2 = L2_star)
  })
}

# -------------------------
# Derived objects and grids
# -------------------------
mu <- (beta*(1 + r))^(1/sigma)
pars <- list(sigma=sigma, eta=eta, gamma=gamma, beta=beta, r=r,
             hbar=hbar, w1=w1, w2=w2, y1=y1, T1=T1, y2=y2, T2=T2, mu=mu)

opt <- solve_optimum(pars)
U0  <- U_fun(opt$C1, opt$L1, opt$L2, pars)

n <- 50
L1_seq <- seq(0.02, hbar - 0.02, length.out = n)
L2_seq <- seq(0.02, hbar - 0.02, length.out = n)
# Build mesh
L1_mat <- matrix(rep(L1_seq, each = n), n, n)
L2_mat <- matrix(rep(L2_seq, times = n), n, n)

# Surfaces (ensure they are numeric matrices)
C1_budget_mat <- C1_budget(L1_mat, L2_mat, pars); stopifnot(is.matrix(C1_budget_mat))
C1_indiff_mat <- C1_indiff(L1_mat, L2_mat, U0, pars); stopifnot(is.matrix(C1_indiff_mat))

# -------------------------
# Plotly 3D scene
# -------------------------
plt <- plot_ly(showscale = FALSE) |>
  add_surface(x = L1_seq, y = L2_seq, z = C1_budget_mat,
              opacity = 0.7, name = "Budget plane",
              hovertemplate = "L1=%{x:.2f}<br>L2=%{y:.2f}<br>C1(budget)=%{z:.3f}<extra></extra>") |>
  add_surface(x = L1_seq, y = L2_seq, z = C1_indiff_mat,
              opacity = 0.5, name = "Indifference surface (U=U*)",
              hovertemplate = "L1=%{x:.2f}<br>L2=%{y:.2f}<br>C1(indiff)=%{z:.3f}<extra></extra>") |>
  add_markers(x = opt$L1, y = opt$L2, z = opt$C1, size = I(6), name = "Optimum",
              hovertemplate = paste0("Optimum<br>L1*=", sprintf("%.3f", opt$L1),
                                     "<br>L2*=", sprintf("%.3f", opt$L2),
                                     "<br>C1*=", sprintf("%.3f", opt$C1), "<extra></extra>")) |>
  layout(
    scene = list(
      xaxis = list(title = "L1 (leisure, period 1)", range = c(0, hbar)),
      yaxis = list(title = "L2 (leisure, period 2)", range = c(0, hbar)),
      zaxis = list(title = "C1 (consumption, period 1)", rangemode = "tozero")
    ),
    legend = list(x = 0.02, y = 0.98)
  )

plt
