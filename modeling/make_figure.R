# Figure for the paper: partial relativities on ten biased mixes against the
# base-anchored table. Needs `partial`, `anchored` and `mix_summary` from the
# notebook (french.Rmd, section 6).

library(tidyverse)
library(patchwork)

if (!exists("mix_summary")) {
    inputs      = readRDS("figure_inputs.rds")
    partial     = inputs$partial
    anchored    = inputs$anchored
    mix_summary = inputs$mix_summary
}

out_file = if (exists("figure_file")) figure_file else "figures/mix-independence.png"

mix_info = mix_summary %>% select(mix, share_diesel)

# One variable's curves: a line per mix, and the anchored table from one mix
# (it is the same on every mix)
curves = function(tab, v) {
    tab %>%
        filter(variable == v) %>%
        mutate(x = as.numeric(level), r = exp(g)) %>%
        left_join(mix_info, by = "mix")
}

anchored_line = function(v) {
    geom_line(
        data = curves(anchored, v) %>% filter(mix == first(mix)),
        colour = "black", linewidth = 0.8, linetype = "dashed"
    )
}

drv_age_plot = curves(partial, "DrivAge") %>%
    ggplot(aes(x, r)) +
    geom_line(aes(group = mix, colour = share_diesel), linewidth = 0.5) +
    anchored_line("DrivAge") +
    scale_colour_viridis_c(labels = scales::percent, breaks = c(0.2, 0.4, 0.6, 0.8)) +
    labs(
        x      = "Driver age",
        y      = "Factor relative to age 40",
        colour = "Diesel share of the mix"
    )

bonus_malus_plot = curves(partial, "BonusMalus") %>%
    ggplot(aes(x, r)) +
    geom_line(aes(group = mix), colour = "steelblue", linewidth = 0.5) +
    anchored_line("BonusMalus") +
    labs(
        x = "Bonus-malus",
        y = "Factor relative to bonus-malus 50"
    )

mix_plot = (drv_age_plot + bonus_malus_plot) +
    plot_layout(guides = "collect") &
    theme_minimal(base_size = 10) &
    theme(
        legend.position  = "bottom",
        legend.key.width  = unit(0.45, "in"),
        legend.key.height = unit(0.12, "in")
    )

dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
ggsave(out_file, mix_plot, width = 6.5, height = 3.4, units = "in", dpi = 300)

# 6.5 in x 300 dpi = 1950 px wide, 3.4 in x 300 dpi = 1020 px high
message("Wrote ", normalizePath(out_file))
