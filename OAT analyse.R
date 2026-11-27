##################################################################################
# One-way (OAT) gevoeligheidsanalyse: DMFS op 7 jaar, tornado plot
#
# Gebruikt de curves en modellen uit slnb_model.R.
# Elke parameter wordt apart op zijn lage en hoge waarde gezet; de rest blijft op base case.
# Verandering = DMFS(scenario) - DMFS(base case) in het model waar de parameter in zit.
##################################################################################

library(ggplot2)
library(scales)

if (!exists("run_nodal")) source("slnb_model.R")

month_eval <- 84        # 7 jaar

# Zelfde trekkingen voor elke run (common random numbers), zodat de verschillen
# alleen het effect van de parameter zijn en geen toevalsruis. NULL = willekeurig.
seed_tornado <- 1

# Base case tornado (a en d wijken af van Fig 1: daar a = 0.64, d = 0.64)
base <- c(a = 0.58, b = 0.57, c = 0.05, d = 0.81)               # HR adjuvant bij occulte (SN+) metastasen

ranges <- list(
  a = c(0.58, 0.64),
  b = c(0.52, 0.63),
  c = c(0.02, 0.10),
  d = c(0.64, 0.81)
)

param_labels <- c(a = "Adj-clinically-HR\n(no SLNB model)",
                  b = "Neo-HR\n(no SLNB model)",
                  c = "Synchronous metastases\n(no SLNB model)",
                  d = "Adj-occult-HR\n(SLNB model)")
model_of <- c(a = "nodal", b = "nodal", c = "nodal", d = "sn")
group_labels <- c(int = "Intermediate-thickness melanoma", thick = "Thick melanoma")

##################################### Berekening ##################################

# DMFS op month_eval voor groep g, model en parameterwaarden v
dmfs_at <- function(g, model, v) {
  TR <- if (model == "sn") {
    run_sn(curves[[paste0("dmfs_sn_", g)]], hr = v[["d"]])
  } else {
    run_nodal(curves[[paste0("nodal_", g)]], curves[[paste0("dmfs_obs_", g)]],
              hr = v[["a"]] * v[["b"]], c = v[["c"]])
  }
  1 - TR[month_eval + 1, "DD"]
}

seed_model <- seed
seed <- seed_tornado

tornado <- do.call(rbind, lapply(names(group_labels), function(g) {
  ref <- c(sn = dmfs_at(g, "sn", base), nodal = dmfs_at(g, "nodal", base))
  do.call(rbind, lapply(names(ranges), function(p) {
    do.call(rbind, lapply(1:2, function(i) {
      v <- base
      v[[p]] <- ranges[[p]][i]
      data.frame(group     = group_labels[[g]],
                 parameter = p,
                 value     = v[[p]],
                 scenario  = c("Low parameter value", "High parameter value")[i],
                 change    = dmfs_at(g, model_of[[p]], v) - ref[[model_of[[p]]]])
    }))
  }))
}))

seed <- seed_model

# Grootste uitslag bovenaan
swing <- tapply(abs(tornado$change), tornado$parameter, max)
tornado$parameter <- factor(param_labels[tornado$parameter],
                            levels = param_labels[names(sort(swing))])
tornado$group <- factor(tornado$group, levels = group_labels)
tornado$scenario <- factor(tornado$scenario,
                           levels = c("High parameter value", "Low parameter value"))

print(tornado[, c("group", "parameter", "value", "change")], row.names = FALSE)

##################################### Plot ########################################

p_tornado <- ggplot(tornado, aes(x = change, y = parameter, fill = scenario)) +
  geom_col(position = "identity", width = 0.6, alpha = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  facet_wrap(~ group) +
  scale_x_continuous(labels = percent_format(accuracy = 0.1)) +
  scale_fill_manual(values = c("High parameter value" = col_sn,
                               "Low parameter value"  = col_n),
                    name = "Scenario") +
  labs(title = "OAT Tornado Plot - DMFS at 7 years",
       subtitle = "One-way sensitivity analysis across Markov models",
       x = "Change in DMFS vs baseline", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold"),
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        panel.spacing = unit(2.5, "lines"),
        legend.position = "bottom")

print(p_tornado)
ggsave("tornado_dmfs_7y.png", p_tornado, width = 12, height = 7, dpi = 300, bg = "white")
