##################################################################################
# SLNB vs observatie: DMFS-projecties met Markov-model
#
# Combineert Dataimporteren.R en markov_analyse.R.
# Microsimulatie met dezelfde overgangskansen als de oorspronkelijke code.
# Per cyclus worden alle individuen in dezelfde toestand tegelijk getrokken.
##################################################################################

library(mgcv)
library(ggplot2)

data_dir <- "~/Downloads"
n_i <- 100000           # aantal individuen
n_t <- 120              # tijdshorizon in maanden
seed <- NULL            # NULL = elke run willekeurig; getal (bv. 1) = reproduceerbaar
months_pred <- 1:121    # maanden waarvoor de curves voorspeld worden

##################################### Parameters ##################################

# Adjuvante therapie na positieve SN: HR vs observatie
hr_sn <- c(base = 0.81, min = 0.81, max = 0.64)

# Neoadjuvante therapie bij nodaal recidief: HR = a (adjuvant vs observatie) x b (neo vs adjuvant)
# c = proportie patiënten met synchrone N+ en M+
scen_nodal <- data.frame(
  row.names = c("base", "min", "max"),
  a = c(0.58, 0.64, 0.58),
  b = c(0.57, 0.63, 0.52),
  c = c(0.05, 0.10, 0.02)
)
c_control <- 0.05

##################################### Data inlezen ################################

# Digitaliseerde curves: kolom 1 = jaren, kolom 2 = waarde
read_curve <- function(file, type = c("dmfs", "nodal")) {
  type <- match.arg(type)
  d <- read.csv(file.path(data_dir, file), header = FALSE)
  colnames(d) <- c("year", "y")
  if (type == "nodal") {
    # NB: cummax vóór het sorteren, zoals in de oorspronkelijke code
    d$y <- cummax(d$y)
    d <- d[order(d$year), ]
    d$y <- d$y / max(d$y, na.rm = TRUE)   # relatief: eindigt op 1
  } else {
    d <- d[order(d$year), ]
    d$year[d$year > 10] <- 10
  }
  d$months <- d$year * 12
  d
}

# GAM-fit, voorspeld per maand, monotoon gemaakt en afgekapt op 1
fit_curve <- function(d, type = c("dmfs", "nodal"), title = "") {
  type <- match.arg(type)
  model <- gam(y ~ s(months), data = d)
  pred <- as.numeric(predict(model, newdata = data.frame(months = months_pred)))
  
  print(
    ggplot() +
      geom_point(data = d, aes(x = months, y = y), color = "blue") +
      geom_line(data = data.frame(months = months_pred, y = pred),
                aes(x = months, y = y), color = "red", linewidth = 1) +
      theme_minimal() +
      labs(title = paste("GAM spline-fit:", title), x = "Months", y = type)
  )
  
  pred <- if (type == "nodal") cummax(pred) else cummin(pred)
  pred[pred > 1] <- 1
  pred
}

curves <- list(
  # Observatie: tijd tot nodaal recidief en DMFS bij nodaal recidief
  nodal_int     = fit_curve(read_curve("data (2).csv", "nodal"), "nodal", "nodal intermediate"),
  nodal_thick   = fit_curve(read_curve("data (3).csv", "nodal"), "nodal", "nodal thick"),
  dmfs_obs_int   = fit_curve(read_curve("data (1).csv", "dmfs"), "dmfs", "DMFS intermediate observatie"),
  dmfs_obs_thick = fit_curve(read_curve("data (4).csv", "dmfs"), "dmfs", "DMFS thick observatie"),
  # Positieve SN
  dmfs_sn_int   = fit_curve(read_curve("data (6).csv", "dmfs"), "dmfs", "DMFS intermediate SN+"),
  dmfs_sn_thick = fit_curve(read_curve("data (5).csv", "dmfs"), "dmfs", "DMFS thick SN+")
)

##################################### Modellen ####################################

# Microsimulatie: iedereen start in de eerste toestand, de laatste toestand is absorberend.
# probs(t, prop) geeft de overgangsmatrix (van x naar) voor cyclus t, op basis van
# de gesimuleerde proporties per toestand (prop[1:t, ]).
# Uitkomst: trace met proporties per toestand per cyclus.
microsim <- function(states, probs) {
  set.seed(seed)
  k <- length(states)
  state <- rep(1L, n_i)
  TR <- matrix(0, n_t + 1, k, dimnames = list(paste0("Cycle", 0:n_t), states))
  TR[1, ] <- tabulate(state, k) / n_i
  
  for (t in 1:n_t) {
    if (TR[t, k] == 1) {
      TR[(t + 1):(n_t + 1), k] <- 1
      break
    }
    P <- probs(t, TR)
    new_state <- state
    for (s in 1:k) {
      idx <- which(state == s)
      if (length(idx) > 0) new_state[idx] <- sample(k, length(idx), replace = TRUE, prob = P[s, ])
    }
    state <- new_state
    TR[t + 1, ] <- tabulate(state, k) / n_i
  }
  TR
}

# Model 1 (SN+): NED -> DD
# Kans NED -> DD in maand t = (S(t-1)^HR - S(t)^HR) / proportie in NED
run_sn <- function(dmfs, hr) {
  s_hr <- c(1, dmfs^hr)               # s_hr[t] = S(t-1)^HR, met S(0) = 1
  probs <- function(t, prop) {
    prop_ned <- prop[t, "NED"]
    p_dd <- if (prop_ned <= 0) 1 else min(max((s_hr[t] - s_hr[t + 1]) / prop_ned, 0), 1)
    rbind(NED = c(1 - p_dd, p_dd),
          DD  = c(0, 1))
  }
  microsim(c("NED", "DD"), probs)
}

# Model 2 (observatie): NED -> N+ / DD, N+ -> DD
# NED: toename in nodaal recidief, fractie c tegelijk M+ (synchroon)
# N+:  DMFS-curve zonder synchrone M+, HR toegepast, synchrone M+ weer toegevoegd
run_nodal <- function(nodal, dmfs, hr, c) {
  
  # Cumulatieve metachrone DD vanuit N+ op maand t
  dd_meta_cum <- function(t, prop_ned) {
    sync <- c * (1 - prop_ned)
    dmfs_n <- (dmfs[t] / (1 - sync))^hr * (1 - sync)
    pmax(0, pmin(1, 1 - dmfs_n - sync))
  }
  
  probs <- function(t, prop) {
    prop_ned <- prop[t, "NED"]
    prop_np  <- prop[t, "N+"]
    
    # Overgangen vanuit NED
    p_np <- p_dd_ned <- 0
    if (prop_ned > 0) {
      increment <- nodal[t] - if (t == 1) 0 else nodal[t - 1]
      p_np     <- (1 - c) * increment / prop_ned
      p_dd_ned <- c * increment / prop_ned
      total <- p_np + p_dd_ned
      if (total > 1) {
        p_np     <- p_np / total
        p_dd_ned <- p_dd_ned / total
      }
      p_np     <- max(p_np, 0)
      p_dd_ned <- max(p_dd_ned, 0)
    }
    
    # Overgangen vanuit N+
    p_dd_np <- 0
    if (prop_np > 0) {
      increment <- dd_meta_cum(t, prop_ned)
      if (t > 1) increment <- increment - dd_meta_cum(t - 1, prop[t - 1, "NED"])
      if (is.na(increment)) increment <- 0
      p_dd_np <- min(max(increment / prop_np, 0), 1)
    }
    
    rbind(NED  = c(max(1 - p_np - p_dd_ned, 0), p_np, p_dd_ned),
          "N+" = c(0, 1 - p_dd_np, p_dd_np),
          DD   = c(0, 0, 1))
  }
  microsim(c("NED", "N+", "DD"), probs)
}

##################################### Simulaties ##################################

groups <- c(int = "int", thick = "thick")

# Positieve SN: controle (HR = 1) en adjuvant (base/min/max)
sim_sn <- lapply(groups, function(g) {
  dmfs <- curves[[paste0("dmfs_sn_", g)]]
  c(list(control = run_sn(dmfs, 1)),
    lapply(hr_sn, function(hr) run_sn(dmfs, hr)))
})

# Observatie met nodaal recidief: controle en neoadjuvant (base/min/max)
sim_nodal <- lapply(groups, function(g) {
  nodal <- curves[[paste0("nodal_", g)]]
  dmfs  <- curves[[paste0("dmfs_obs_", g)]]
  scen <- lapply(rownames(scen_nodal), function(s) {
    p <- scen_nodal[s, ]
    run_nodal(nodal, dmfs, hr = p$a * p$b, c = p$c)
  })
  names(scen) <- rownames(scen_nodal)
  c(list(control = run_nodal(nodal, dmfs, hr = 1, c = c_control)), scen)
})

# DMFS (= 1 - DD) per maand voor alle scenario's
dmfs_of <- function(TR) 1 - TR[, "DD"]
dmfs_table <- data.frame(month = 0:n_t)
for (g in groups) {
  for (s in names(sim_sn[[g]]))    dmfs_table[[paste("SN", g, s, sep = "_")]] <- dmfs_of(sim_sn[[g]][[s]])
  for (s in names(sim_nodal[[g]])) dmfs_table[[paste("N", g, s, sep = "_")]]  <- dmfs_of(sim_nodal[[g]][[s]])
}

##################################### Plots #######################################

years <- (0:n_t) / 12
col_sn <- "#E63946"
col_n  <- "#457B9D"

# Toestanden observatie-model, intermediate
ctrl <- sim_nodal$int$control
trt  <- sim_nodal$int$base
matplot(0:n_t, cbind(ctrl[, "NED"], trt[, "NED"],
                     1 - ctrl[, "DD"], 1 - trt[, "DD"],
                     ctrl[, "N+"], trt[, "N+"]),
        type = "l", lwd = 2, lty = c(1, 2, 1, 2, 1, 2),
        col = c("blue", "blue", "red", "red", "green", "green"),
        xlab = "Cycle (months)", ylab = "Proportion", ylim = c(0, 1))
legend("bottomleft",
       legend = c("NED Control", "NED Treatment", "DMFS Control", "DMFS Treatment",
                  "N+ Control", "N+ Treatment"),
       col = c("blue", "blue", "red", "red", "green", "green"),
       lty = c(1, 2, 1, 2, 1, 2), lwd = 2, bty = "n")

# Toestanden SN+-model
for (g in groups) {
  matplot(0:n_t, sim_sn[[g]]$control, type = "l", lwd = 2, lty = 1, col = c("blue", "red"),
          xlab = "Cycle (months)", ylab = "Proportion", ylim = c(0, 1))
  matlines(0:n_t, sim_sn[[g]]$base, lwd = 2, lty = 2, col = c("blue", "red"))
  legend("left", legend = c("NED Control", "DD Control", "NED Treatment", "DD Treatment"),
         col = c("blue", "red", "blue", "red"), lty = c(1, 1, 2, 2), lwd = 2)
}

# DMFS intermediate, SN+ vs N+
matplot(0:n_t, cbind(dmfs_table$SN_int_control, dmfs_table$SN_int_base,
                     dmfs_table$N_int_control, dmfs_table$N_int_base),
        type = "l", lwd = 2, lty = c(1, 2, 1, 2),
        col = c(col_sn, col_sn, col_n, col_n),
        xlab = "Months", ylab = "DMFS", ylim = c(0, 1), xlim = c(0, 84),
        main = "Intermediate-thickness melanoma")
legend("bottomleft", legend = c("SN+ Control", "SN+ Treatment", "N+ Control", "N+ Treatment"),
       col = c(col_sn, col_sn, col_n, col_n), lty = c(1, 2, 1, 2), lwd = 2, bty = "n")

# Figuur 1A/1B
plot_fig1 <- function(g, main) {
  plot(NA, NA, xlim = c(0, 7), ylim = c(0, 1),
       xlab = "Years", ylab = "DMFS", main = main, yaxt = "n")
  y_ticks <- seq(0, 1, by = 0.1)
  axis(2, at = y_ticks, labels = paste0(y_ticks * 100, "%"))
  abline(v = seq(0, 7, by = 1), col = "gray90", lty = "dotted")
  abline(h = y_ticks, col = "gray90", lty = "dotted")
  
  col <- function(arm, s) dmfs_table[[paste(arm, g, s, sep = "_")]]
  matlines(years, cbind(col("SN", "control"), col("SN", "base"),
                        col("N", "control"), col("N", "base")),
           lwd = 2, lty = c(2, 1, 2, 1), col = c(col_sn, col_sn, col_n, col_n))
  
  # Scenariobanden (min/max), geen betrouwbaarheidsintervallen
  polygon(c(years, rev(years)), c(col("SN", "min"), rev(col("SN", "max"))),
          col = adjustcolor(col_sn, alpha.f = 0.2), border = NA)
  polygon(c(years, rev(years)), c(col("N", "min"), rev(col("N", "max"))),
          col = adjustcolor(col_n, alpha.f = 0.2), border = NA)
  
  legend("bottomleft", legend = c("SLNB with positive SN",
                                  "SLNB with positive SN and adjuvant immunotherapy",
                                  "Observation with nodal recurrence",
                                  "Observation with nodal recurrence treated in the neoadjuvant era"),
         col = c(col_sn, col_sn, col_n, col_n), lty = c(2, 1, 2, 1), lwd = 2, bty = "n")
}

plot_fig1("int",   "Fig 1A: Intermediate-thickness melanoma")
plot_fig1("thick", "Fig 1B: Thick melanoma")

# Figuur 1A en 1B naast elkaar
old_par <- par(mfrow = c(1, 2), mar = c(5, 4, 4, 2) + 0.1)
plot_fig1("int",   "Fig 1A: Intermediate-thickness melanoma")
plot_fig1("thick", "Fig 1B: Thick melanoma")
par(old_par)
