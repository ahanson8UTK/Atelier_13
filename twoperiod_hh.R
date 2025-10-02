# ---- quiet-installs-and-loads ----
pkgs <- c("shiny","tidyverse")
to_install <- setdiff(pkgs, rownames(installed.packages()))
if (length(to_install)) install.packages(to_install, quiet = TRUE)
suppressPackageStartupMessages(invisible(lapply(pkgs, require, character.only = TRUE)))
options(dplyr.summarise.inform = FALSE)

# =========================
# Shiny app: Benchmark vs New (overlay)
# =========================
ui <- fluidPage(
  titlePanel("Benchmark vs New: Labor Supply & Consumption Demand"),
  tags$p("Benchmark uses the initial defaults. Moving any slider updates the New (counterfactual) curves; both stay on the plots."),
  sidebarLayout(
    sidebarPanel(width = 4,
                 sliderInput("beta",  HTML("&beta;  (time discount)"),   min = 0.90, max = 0.999, value = 0.99, step = 0.001),
                 sliderInput("sigma", HTML("&sigma;  (CRRA)"),           min = 0.5,  max = 4.0,   value = 1.0,  step = 0.1),
                 sliderInput("gamma", HTML("&gamma;  (disutility scale)"), min = 0.1, max = 5,    value = 1.0,  step = 0.1),
                 sliderInput("eta",   HTML("&eta;  (inverse Frisch)"),      min = 0.2, max = 3,    value = 1.0,  step = 0.1),
                 tags$hr(),
                 sliderInput("r",  "Real interest rate r", min = -0.02, max = 0.10, value = 0.02, step = 0.005),
                 sliderInput("w1", HTML("Current wage  w<sub>1</sub>"), min = 0.20, max = 5.00, value = 1.00, step = 0.05),
                 sliderInput("w2", HTML("Future wage   w<sub>2</sub>"), min = 0.20, max = 5.00, value = 1.00, step = 0.05),
                 sliderInput("N2S","Future labor supply  N2^S", min = 0.05, max = 0.95, value = 0.33, step = 0.01),
                 tags$hr(),
                 sliderInput("Y1nl", HTML("Current non-labor income  (Y<sub>1</sub> − T<sub>1</sub>)"),
                             min = -2, max = 5, value = 0.50, step = 0.1),
                 sliderInput("Y2nl", HTML("Future non-labor income  (y<sub>2</sub> − T<sub>2</sub>)"),
                             min = -2, max = 5, value = 0.50, step = 0.1)
    ),
    mainPanel(
      plotOutput("plot_ls", height = 360),
      plotOutput("plot_cd", height = 440),
      verbatimTextOutput("readout")
    )
  )
)

server <- function(input, output, session){
  
  # ---- Fixed benchmark (the initial defaults) ----
  bench <- list(
    beta = 0.99, sigma = 1.0, gamma = 1.0, eta = 1.0,
    r = 0.02, w1 = 1.0, w2 = 1.0, N2S = 0.33,
    Y1nl = 0.50, Y2nl = 0.50
  )
  
  clamp <- function(x, lo, hi) pmin(pmax(x, lo), hi)
  
  # ========== Plot 1: Labor Supply in {w1, N1} ==========
  output$plot_ls <- renderPlot({
    # NEW parameters from sliders
    par_new <- list(beta = input$beta, eta = input$eta, r = input$r,
                    w1 = input$w1, w2 = input$w2, N2S = input$N2S)
    # helper to build curve + point for a scenario
    mk_ls <- function(par, scenario){
      beta <- par$beta; eta <- par$eta; r <- par$r; w1 <- par$w1; w2 <- par$w2; N2S <- par$N2S
      coef <- w2 / (beta * (1 + r) * (N2S^eta))           # w1(N1) = coef * N1^eta
      N1_grid <- seq(0.01, 0.95, length.out = 400)
      tibble(scenario = scenario, N1 = N1_grid, w1_curve = coef * (N1_grid^eta)) |>
        mutate(w1_line = w1,
               N1_star = clamp(((beta * (1 + r) * (N2S^eta) * w1) / w2)^(1/eta), 0, 0.95))
    }
    
    df_b <- mk_ls(bench, "Benchmark")
    df_n <- mk_ls(par_new, "New")
    df   <- bind_rows(df_b, df_n)
    
    # Points at intersections (one per scenario)
    pts <- df |>
      group_by(scenario) |>
      slice_tail(n = 1) |>         # grab the last row just to carry scenario values
      transmute(scenario, N1 = N1_star, w1 = w1_line)
    
    # Horizontal lines (one per scenario)
    hlines <- df |>
      group_by(scenario) |>
      slice_head(n = 1) |>
      transmute(scenario, w1 = w1_line)
    
    ggplot(df, aes(N1, w1_curve, linetype = scenario)) +
      geom_line(linewidth = 1) +
      geom_hline(data = hlines, aes(yintercept = w1, linetype = scenario)) +
      geom_point(data = pts, aes(x = N1, y = w1, shape = scenario), size = 3) +
      scale_linetype_manual(values = c("Benchmark" = "dashed", "New" = "solid"), name = "Scenario") +
      scale_shape_manual(values = c("Benchmark" = 1, "New" = 16), name = "Scenario") +
      labs(
        x = expression(N[1]~"(hours worked)"),
        y = expression(w[1]),
        title = "Labor Supply in {w1, N1} space",
        subtitle = "Curve: w1(N1) = [(N1^η)/(β(1+r)(N2^S)^η)]·w2   |   Dashed = Benchmark, Solid = New"
      )  +
      theme_minimal(base_size = 12) +
      theme(legend.position = "bottom")
  })

  # ========== Plot 2: Consumption Demand in {C1, Y} ==========
  output$plot_cd <- renderPlot({
    # NEW parameters from sliders
    par_new <- list(beta = input$beta, sigma = input$sigma, gamma = input$gamma, eta = input$eta,
                    r = input$r, N2S = input$N2S, Y1nl = input$Y1nl, Y2nl = input$Y2nl)

    mk_cd <- function(par, scenario){
      beta <- par$beta; sigma <- par$sigma; gamma <- par$gamma; eta <- par$eta; r <- par$r
      N2S <- par$N2S; Y1nl <- par$Y1nl; Y2nl <- par$Y2nl
      mu <- (beta * (1 + r))^(1 / sigma)
      A  <- 1 + mu / (1 + r)                         # coefficient on C1
      b  <- beta * gamma * (N2S)^(1 + eta)           # coefficient on C1^sigma
      C1_grid <- exp(seq(log(1e-4), log(2), length.out = 500))
      Y_curve <- A * C1_grid - b * (C1_grid^sigma) - Y2nl/(1 + r)  # Y as a function of C1

      # Root for intersection with chosen Y1nl (vertical line)
      diff <- Y_curve - Y1nl
      idx  <- which(diff[-length(diff)] * diff[-1] <= 0)
      C1_star <- NA_real_; mpc_Y <- NA_real_
      if (length(idx) >= 1) {
        i  <- idx[1]; lo <- C1_grid[i]; hi <- C1_grid[i+1]
        f  <- function(C) A*C - b*C^sigma - Y2nl/(1 + r) - Y1nl
        C1_star <- tryCatch(uniroot(f, c(lo, hi))$root, error = function(e) (lo + hi)/2)
        denom <- A - b * sigma * C1_star^(sigma - 1) # dY/dC1; so dC1/dY = 1/denom
        if (is.finite(denom) && abs(denom) > 1e-12) mpc_Y <- 1/denom
      }

      tibble(scenario = scenario, C1 = C1_grid, Y = Y_curve) |>
        mutate(A = A, b = b, mu = mu, Y_vert = Y1nl,
               C1_star = C1_star, mpc_Y = mpc_Y)
    }

    df_b <- mk_cd(
      list(beta=bench$beta, sigma=bench$sigma, gamma=bench$gamma, eta=bench$eta,
           r=bench$r, N2S=bench$N2S, Y1nl=bench$Y1nl, Y2nl=bench$Y2nl),
      "Benchmark"
    )
    df_n <- mk_cd(
      list(beta=input$beta, sigma=input$sigma, gamma=input$gamma, eta=input$eta,
           r=input$r, N2S=input$N2S, Y1nl=input$Y1nl, Y2nl=input$Y2nl),
      "New"
    )
    df <- bind_rows(df_b, df_n)

    # vertical lines & points
    vlines <- df |>
      group_by(scenario) |>
      slice_head(n = 1) |>
      transmute(scenario, Y_vert)

    pts <- df |>
      group_by(scenario) |>
      summarise(C1_star = first(C1_star), Y_vert = first(Y_vert), .groups = "drop") |>
      filter(!is.na(C1_star))
    
    subtitle_str <- "Equation: [1 + (β(1+r))^{1/σ}/(1+r)]·C1 − βγ(N2^S)^{1+η}·C1^σ  =  (Y1−T1) + (y2−T2)/(1+r)
Dashed = Benchmark, Solid = New"
    

    ggplot(df, aes(x = Y, y = C1, linetype = scenario)) +
      geom_line(linewidth = 1) +
      geom_vline(data = vlines, aes(xintercept = Y_vert, linetype = scenario)) +
      geom_point(data = pts, aes(x = Y_vert, y = C1_star, shape = scenario), size = 3) +
      scale_linetype_manual(values = c("Benchmark" = "dashed", "New" = "solid"), name = "Scenario") +
      scale_shape_manual(values = c("Benchmark" = 1, "New" = 16), name = "Scenario") +
      labs(
        x = expression(Y %==% Y[1]-T[1]~"(current non-labor disposable income)"),
        y = expression(C[1]),
        title = "Consumption Demand in {C1, Y} space:  C1^D(r, w2, N2^S)",
        subtitle = subtitle_str
      ) +
      theme_minimal(base_size = 12) +
      theme(legend.position = "bottom")
  })
  
  # ========== Readout ==========
  output$readout <- renderPrint({
    # Labor implied hours
    N1_b <- ((bench$beta * (1 + bench$r) * (bench$N2S^bench$eta) * bench$w1) / bench$w2)^(1/bench$eta)
    N1_n <- ((input$beta * (1 + input$r) * (input$N2S^input$eta) * input$w1) / input$w2)^(1/input$eta)
    
    # Consumption intersections & local MPCs
    get_c <- function(beta, sigma, gamma, eta, r, N2S, Y1nl, Y2nl){
      mu <- (beta * (1 + r))^(1 / sigma)
      A  <- 1 + mu/(1 + r)
      b  <- beta * gamma * (N2S)^(1 + eta)
      f  <- function(C) A*C - b*C^sigma - Y2nl/(1 + r) - Y1nl
      # bracket over a generous grid
      C1_grid <- exp(seq(log(1e-4), log(100), length.out = 500))
      diff <- (A*C1_grid - b*C1_grid^sigma - Y2nl/(1+r)) - Y1nl
      idx <- which(diff[-length(diff)] * diff[-1] <= 0)
      if (length(idx) == 0) return(c(C1_star = NA_real_, mpc = NA_real_))
      i <- idx[1]
      C1_star <- tryCatch(uniroot(f, c(C1_grid[i], C1_grid[i+1]))$root,
                          error = function(e) (C1_grid[i] + C1_grid[i+1])/2)
      denom <- A - b * sigma * C1_star^(sigma - 1)
      mpc <- if (is.finite(denom) && abs(denom) > 1e-12) 1/denom else NA_real_
      c(C1_star = C1_star, mpc = mpc)
    }
    
    b_vals <- get_c(bench$beta, bench$sigma, bench$gamma, bench$eta, bench$r, bench$N2S, bench$Y1nl, bench$Y2nl)
    n_vals <- get_c(input$beta, input$sigma, input$gamma, input$eta, input$r, input$N2S, input$Y1nl, input$Y2nl)
    
    cat("=== Labor (w1 vs N1) ===\n")
    cat(sprintf("Benchmark: w1 = %.3f, w2 = %.3f, N2^S = %.3f  -->  N1^S = %.4f\n", bench$w1, bench$w2, bench$N2S, N1_b))
    cat(sprintf("New      : w1 = %.3f, w2 = %.3f, N2^S = %.3f  -->  N1^S = %.4f\n\n", input$w1, input$w2, input$N2S, N1_n))
    
    cat("=== Consumption (C1 vs Y) ===\n")
    cat(sprintf("Benchmark: Y = (Y1−T1) = %.3f,  C1* = %.4f,  local MPC dC1/dY = %.4f\n",
                bench$Y1nl, b_vals['C1_star'], b_vals['mpc']))
    cat(sprintf("New      : Y = (Y1−T1) = %.3f,  C1* = %.4f,  local MPC dC1/dY = %.4f\n",
                input$Y1nl, n_vals['C1_star'], n_vals['mpc']))
  })
}

shinyApp(ui, server)

#---------------------------------To Do-----------------------------------------
# 1. From what you remember in previous ateliers, list all of the things you expect
#    to see happen to the curves when you move one or more of the parameters sliders 
#    (those above the real interest rate slider).
# 2. What does sigma > 1 tell you about the effects of making r bigger? w bigger?
# 3. What happens when you expect higher wages in the future? Is it as you expected?
# 4. Find out what variables change the "local MPC" of current consumption. Do you
#    think expectations of future wages or non-wage income will affect your MPC today? Why/why not?
