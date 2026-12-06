# Simulated example for the base-anchored tables
#
# Simulates a claim-frequency book shaped like freMTPL2freq, fits the same GAM,
# then computes every nonzero table and a few that must vanish.
#
# Needs g_S.R in the working directory.

library(mgcv)
library(dplyr)
library(tidyr)
library(tibble)

source("g_S.R")

set.seed(1)

# ---- 1. Simulate a book ------------------------------------------------------

n <- 200000

# Region names and relative sizes taken from freMTPL2freq.
region_n <- c(
    "Centre" = 160595, "Rhone-Alpes" = 84748, "Provence-Alpes-Cotes-D'Azur" = 79315,
    "Ile-de-France" = 69789, "Bretagne" = 42120, "Pays-de-la-Loire" = 38747,
    "Languedoc-Roussillon" = 35805, "Aquitaine" = 31329, "Nord-Pas-de-Calais" = 27284,
    "Poitou-Charentes" = 19046, "Midi-Pyrenees" = 17141, "Lorraine" = 12990,
    "Basse-Normandie" = 10892, "Bourgogne" = 10491, "Haute-Normandie" = 8784,
    "Picardie" = 7994, "Auvergne" = 5287, "Limousin" = 4567, "Corse" = 4516,
    "Champagne-Ardenne" = 3025, "Alsace" = 2200, "Franche-Comte" = 1326
)
regions <- names(region_n)

# True region effects on the log scale.
region_effect <- setNames(rnorm(length(regions), mean = 0, sd = 0.12), regions)

freq <- tibble(
    Exposure   = pmin(1, pmax(0.01, runif(n, 0, 1.2))),
    DrivAge    = sample(18:90, n, replace = TRUE, prob = dnorm(18:90, mean = 45, sd = 15)),
    VehGas     = factor(sample(c("Regular", "Diesel"), n, replace = TRUE),
                        levels = c("Regular", "Diesel")),
    VehAge     = pmin(20L, rpois(n, 6)),
    BonusMalus = pmin(150L, 50L + as.integer(round(rexp(n, rate = 1 / 10)))),
    Area       = factor(sample(LETTERS[1:6], n, replace = TRUE,
                               prob = c(0.15, 0.11, 0.28, 0.22, 0.20, 0.04))),
    Region     = factor(sample(regions, n, replace = TRUE, prob = region_n / sum(region_n)),
                        levels = regions)
)

# True log annual frequency. The only interaction is driver age with fuel type.
freq <- freq %>%
    mutate(
        log_freq =
            -2.6 +
            0.90 * exp(-(DrivAge - 18) / 8) +                              # young-driver effect
            0.15 * (VehGas == "Diesel") +                                  # fuel main effect
            0.25 * (VehGas == "Diesel") * exp(-(DrivAge - 18) / 10) +      # age x fuel interaction
            -0.02 * VehAge +
            0.018 * (BonusMalus - 50) +
            0.08 * (as.integer(Area) - 1) +
            region_effect[as.character(Region)],
        ClaimNb = rpois(n, Exposure * exp(log_freq))
    )

# ---- 2. Fit the model --------------------------------------------------------

fit <- bam(
    ClaimNb ~ offset(log(Exposure)) +
        s(DrivAge, by = VehGas) + VehGas +   # the one interaction
        s(VehAge) + s(BonusMalus) +          # smooth main effects
        Area +                               # factor main effect
        s(Region, bs = "re"),                # pooled main effect
    family = poisson(),
    data = freq,
    discrete = TRUE
)

# ---- 3. Base cell ------------------------------------------------------------

base_levels <- list(
    Exposure   = 1,
    DrivAge    = 45,
    VehGas     = "Regular",
    VehAge     = 6,
    BonusMalus = 50,
    Area       = "A",
    Region     = "Centre"
)

# How many policies sit in the base cell itself?
freq %>%
    filter(DrivAge == 45, VehGas == "Regular", VehAge == 6,
           BonusMalus == 50, Area == "A", Region == "Centre") %>%
    nrow()

# ---- 4. Tables ---------------------------------------------------------------

table_name <- function(v) if (length(v) == 0) "base" else paste(v, collapse = ":")

make_tables <- function(var_sets, ...) {
    tabs <- lapply(var_sets, function(v) g_S(fit, v, base_levels, freq, ...))
    names(tabs) <- sapply(var_sets, table_name)
    tabs
}

# Every set the model has a term for, plus the constant: these can be nonzero.
model_sets <- list(
    character(0),
    "DrivAge", "VehGas", "VehAge", "BonusMalus", "Area", "Region",
    c("DrivAge", "VehGas")
)
tables <- make_tables(model_sets)

# Sets the model has no term for: these must vanish.
absent_sets <- list(
    c("VehAge", "BonusMalus"),
    c("Area", "Region"),
    c("DrivAge", "Area"),
    c("DrivAge", "VehGas", "Area")
)
zero_tables <- make_tables(absent_sets)

# One line per table: its size and its largest entry on the log scale.
summarise_tables <- function(tabs) {
    tibble(
        table     = names(tabs),
        rows      = sapply(tabs, nrow),
        max_abs_g = sapply(tabs, function(t) max(abs(t$g)))
    )
}

summarise_tables(tables)
summarise_tables(zero_tables)

# ---- 5. Checks ---------------------------------------------------------------

policies <- mutate(freq, Exposure = 1)
y_model  <- predict_link(fit, policies)

# Fidelity: table lookup reproduces the model.
rated <- rate_from_tables(tables, policies)
max(abs(rated$y_tables - y_model))

# What a main-effects-only plan would miss.
rated_main <- rate_from_tables(tables[names(tables) != "DrivAge:VehGas"], policies)
max(abs(rated_main$y_tables - y_model))

# Base neutrality: the two-way table is zero on its base row and base column.
tables$`DrivAge:VehGas` %>%
    filter(DrivAge == base_levels$DrivAge | VehGas == base_levels$VehGas) %>%
    summarise(max_abs_g = max(abs(g)))

# ---- 6. Terms against tables -------------------------------------------------

# Base rate against the intercept.
c(log_base_rate = tables$base$g, intercept = unname(coef(fit)["(Intercept)"]))

# Area: treatment coded with the base at the reference level,
# so the coefficients are the table entries.
tables$Area %>%
    mutate(coefficient = c(0, coef(fit)[paste0("Area", levels(freq$Area)[-1])]))

# VehGas: the coefficient is the gap between two centred curves, not the entry.
c(table_entry = tables$VehGas$g[tables$VehGas$VehGas == "Diesel"],
  coefficient = unname(coef(fit)["VehGasDiesel"]))

# Region: pooled, no reference level. The entry is the region's effect minus
# the base region's effect.
region_coef <- coef(fit)[grep("Region", names(coef(fit)))]
tables$Region %>%
    mutate(
        fitted_effect    = unname(region_coef),
        effect_minus_base = fitted_effect - fitted_effect[Region == base_levels$Region]
    )

# ---- 7. Re-anchoring ---------------------------------------------------------

# A different base cell gives different tables and the same predictions.
base_levels_2 <- modifyList(
    base_levels,
    list(DrivAge = 30, VehGas = "Diesel", Area = "C", Region = "Bretagne")
)
tables_2 <- lapply(model_sets, function(v) g_S(fit, v, base_levels_2, freq))
max(abs(rate_from_tables(tables_2, policies)$y_tables - y_model))
