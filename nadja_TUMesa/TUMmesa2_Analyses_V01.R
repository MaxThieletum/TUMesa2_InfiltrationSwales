################################################################################
###                          Setup & Pakete laden                           ###
################################################################################
base_dir  <- "C:/R_temporary/nadja_TUMesa"
data_path <- file.path(base_dir, "TUMmesa2_DataCombined_BiomassLeafArea2.xlsx")

Sys.setenv(LANG = "en")

install.packages(c(
  "tidyverse","readxl","janitor","glmmTMB","DHARMa",
  "emmeans","patchwork","rlang","multcomp","multcompView"
))

R.version.string
library(dplyr)  

if (any(!installed)) install.packages(pkgs[!installed], dependencies = TRUE)
invisible(lapply(pkgs, library, character.only = TRUE))
select <- dplyr::select

normalize_emm_cl <- function(df) {
  # Wenn es schon lower.CL / upper.CL gibt, nichts tun
  if ("lower.CL" %in% names(df) && "upper.CL" %in% names(df)) {
    return(df)
  }
  # emmeans >= 2.0: asymp.LCL / asymp.UCL
  if ("asymp.LCL" %in% names(df) && "asymp.UCL" %in% names(df)) {
    df <- df %>%
      dplyr::rename(
        lower.CL = asymp.LCL,
        upper.CL = asymp.UCL
      )
  }
  df
}

################################################################################
###                    Plot-Speicher-Funktionen & Ordner                     ###
################################################################################

output_dir <- file.path(base_dir, "output")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

save_plot <- function(p, name, width = 8, height = 6, dpi = 300, ext = "png") {
  stopifnot(inherits(p, "ggplot") || inherits(p, "patchwork"))
  file <- file.path(output_dir, paste0(name, ".", ext))
  ggplot2::ggsave(
    filename = file,
    plot     = p,
    width    = width,
    height   = height,
    dpi      = dpi
  )
  message("Plot gespeichert: ", file)
  print(p)
  invisible(p)
}

# Beschriftungs-Listen (für Interaktionsplots)
flood.labs   <- c("0"="no flooding", "1"="flooding")
drought.labs <- c("0"="no drought",  "1"="drought")
poll.labs    <- c("0"="no pollution","1"="pollution")

################################################################################
###                             Daten einlesen                              ###
################################################################################

dat_bmm <- read_excel(data_path, sheet = 8) %>%
  janitor::clean_names() %>%
  mutate(
    bmm     = as.numeric(bmm),
    flood   = factor(flood),      
    drought = factor(drought),    
    poll    = factor(poll),       
    tr_com  = factor(tr_com)
  )


dat_grp <- read_excel(data_path, sheet = 6) %>%
  janitor::clean_names()

################################################################################
### 0) Lineares Vollmodell                  ###
################################################################################

lm_treat <- lm(
  bmm ~ aprop * drought * flood * poll,
  data = dat_bmm
)

summary(lm_treat)


################################################################################
###                    1) Treatment‐GLMM fitten & ausgeben                  ###
################################################################################
mod_treat <- glmmTMB(
  bmm ~ flood * drought * poll * aprop + (1 | tr_com),
  data = dat_bmm
)

summary(mod_treat)



################################################################################
###                    2) ModelDiagnostik mit DHARMa                        ###
################################################################################
res_treat <- simulateResiduals(mod_treat)
plot(res_treat)  # DHARMa-eigene Plotfunktion (Basisgraphik)

testDispersion(res_treat)
testUniformity(res_treat)
testQuantiles(res_treat)

# Klassischer Residuen-vs-Fitted-Plot
res_df <- data.frame(
  fitted = predict(mod_treat, type = "response"),
  res    = residuals(mod_treat, type = "pearson")
)

p_resid <- ggplot(res_df, aes(fitted, res)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_point(alpha = .5) +
  labs(x = "Fitted", y = "Pearson residuals") +
  theme_bw()

save_plot(p_resid, "residuals_vs_fitted")

################################################################################
###                    3) Post-hoc: EMMEANS für Effekte                     ###
################################################################################
emmeans(mod_treat, pairwise ~ drought)
emmeans(mod_treat, pairwise ~ poll)

# Simple effects / Interaktionen
emmeans(mod_treat, pairwise ~ drought | flood * poll)

p_emmip_drought <- emmip(mod_treat, drought ~ flood | poll, CIs = TRUE)
save_plot(p_emmip_drought, "emmip_drought_by_flood_poll")

emmeans(mod_treat, pairwise ~ flood:drought)
emmeans(mod_treat, pairwise ~ drought:poll)
emmeans(mod_treat, pairwise ~ flood:poll)

### 
# Biomasse steigt unter Stress – sowohl Drought als auch Pollution erhöhen im 
# Mittel die Biomasse; größter Schub durch kombinierte Stressoren 
# (v.a. Flood + Drought, und Flood + Poll).

################################################################################
### 4) Vergleichs-Plot (Boxplots + EMMs + CLD)                              ###
################################################################################

mod_cat <- glmmTMB(
  bmm ~ flood * drought * poll + (1 | tr_com),
  data = dat_bmm,
  REML = FALSE
)

emm_fd_by_poll <- emmeans(mod_cat, ~ flood * drought | poll)

# --- CLD-Buchstaben je Poll-Stratum (Tukey) ---
library(multcomp)   
library(stringr)    

letters_df <- cld(
  emm_fd_by_poll,
  by      = "poll",        
  adjust  = "tukey",
  Letters = letters
) %>%
  as.data.frame() %>%
  mutate(
    poll_lab    = factor(as.character(poll),    levels = c("0","1"),
                         labels = c("no pollution","pollution")),
    drought_lab = factor(as.character(drought), levels = c("0","1"),
                         labels = c("no drought","drought")),
    flood_lab   = factor(as.character(flood),   levels = c("0","1"),
                         labels = c("no flooding","flooding")),
    letters = str_trim(.group),
    y = emmean + 1.5
  ) %>%
  dplyr::select(poll_lab, drought_lab, flood_lab, letters, y)

library(car)
cat("--- ANOVA TABLE (Type III) ---\n")
print(Anova(mod_treat, type = "III"))

################################################################################
### 5) Einfache Boxplots je Stressor mit EMM                                 ###
################################################################################

df_stressors <- dat_bmm %>%
  select(bmm, flood, drought, poll) %>%
  pivot_longer(c(flood, drought, poll),
               names_to = "stressor", values_to = "level") %>%
  mutate(
    stressor = factor(stressor,
                      levels = c("flood","drought","poll"),
                      labels = c("Flooding","Drought","Pollution")),
    level = factor(as.character(level),
                   levels = c("0","1"),
                   labels = c("No","Yes"))
  )

fill_vals <- c(
  "Flooding.No"   = "#cfe8ff", "Flooding.Yes"   = "#1f78b4",
  "Drought.No"    = "#fdd0a2", "Drought.Yes"    = "#e6550d",
  "Pollution.No"  = "#dadaeb", "Pollution.Yes"  = "#54278f"
)

## p, R² + N berechnen
pvals <- df_stressors %>%
  group_by(stressor) %>%
  summarise(
    test   = list(t.test(bmm ~ level)),
    n_tot  = n(),                     # Gesamt-N für diesen Stressor
    n_no   = sum(level == "No"),      # optional: N pro Gruppe
    n_yes  = sum(level == "Yes"),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    p    = test$p.value,
    tval = test$statistic,
    df   = test$parameter,
    r2   = (tval^2) / (tval^2 + df),
    # zweizeiliges Label: oben N, darunter p und R²
    label = paste0(
      "N = ", n_tot, "\n",
      "p = ", signif(p, 3),
      ", R² = ", signif(r2, 3)
    )
  ) %>%
  ungroup()

p_all <- ggplot(
  df_stressors,
  aes(x = level, y = bmm,
      fill = interaction(stressor, level, sep = "."))
) +
  geom_boxplot(
    width = 0.42,
    alpha = 0.95,
    colour = "black",
    outlier.shape = 16,
    outlier.alpha = 0.5
  ) +
  facet_grid(. ~ stressor) +
  scale_fill_manual(values = fill_vals, guide = "none") +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  labs(
    title = "Effects of flooding, drought, and pollution on aboveground biomass",
    x = NULL,
    y = "Aboveground biomass (g)"
  ) +
  geom_text(
    data = pvals,
    aes(x = 1.5,
        y = max(df_stressors$bmm) * 1.08,  # etwas höher, damit 2 Zeilen Platz haben
        label = label),
    inherit.aes = FALSE,
    hjust = 0.5,
    size = 3        # <<< kleinere Schrift (z.B. 2.8–3)
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.spacing.x    = unit(14, "pt"),
    strip.background   = element_rect(fill = "grey92", colour = NA),
    strip.text         = element_text(face = "bold"),
    axis.title.x       = element_blank(),
    axis.title.y       = element_text(margin = margin(r = 6)),
    plot.title         = element_text(size = 11, face = "bold", hjust = 0.5,
                                      margin = margin(b = 6)),
    aspect.ratio       = 1.3
  )

save_plot(p_all, "bmm_stressors_boxplot")


################################################################################
### 6) Biomasse nach Pflanzengruppen (forbs/grass/legumes)                  ###
################################################################################

df_long <- dat_grp %>%
  pivot_longer(c(forbs, grass, legumes),
               names_to = "plant_group", values_to = "biomass") %>%
  mutate(
    plant_group = factor(plant_group, levels = c("forbs","grass","legumes")),
    drought = factor(drought, levels = c(0,1), labels = c("No drought","Drought")),
    flood   = factor(flood,   levels = c(0,1), labels = c("No flood","Flood")),
    poll    = factor(poll,    levels = c(0,1), labels = c("No pollution","Pollution")),
    treatment = paste(drought, flood, poll, sep = " / ")
  )

p_grp_bm_raw <- ggplot(df_long, aes(x = plant_group, y = biomass)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_point(aes(color = treatment),
             position = position_jitter(width = 0.25, height = 0), alpha = 0.7) +
  labs(title = "Biomasseverteilung pro Pflanzengruppe",
       x = "Pflanzengruppe", y = "Biomasse (g)", color = "Treatment") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

save_plot(p_grp_bm_raw, "biomass_by_group_with_points")

df_long <- dat_grp %>%
  pivot_longer(c(forbs, grass, legumes),
               names_to = "plant_group", values_to = "biomass") %>%
  mutate(
    plant_group = factor(plant_group, levels = c("forbs","grass","legumes"),
                         labels = c("Forbs","Grasses","Legumes")),
    drought_f   = factor(drought, levels = c(0,1),
                         labels = c("No D","D")),
    flood_f     = factor(flood,   levels = c(0,1),
                         labels = c("No F","F")),
    poll_f      = factor(poll,    levels = c(0,1),
                         labels = c("No P","P")),
    treatment = paste(drought_f, flood_f, poll_f, sep = " / ")
  )

means_grp_trt <- df_long %>%
  group_by(plant_group, treatment) %>%
  summarise(mean_biomass = mean(biomass, na.rm = TRUE), .groups = "drop")

treat_levels <- unique(df_long$treatment)
df_long <- df_long %>% mutate(treatment = factor(treatment, levels = treat_levels))
means_grp_trt <- means_grp_trt %>% mutate(treatment = factor(treatment, levels = treat_levels))

pal8 <- c(
  "D / F / No P"    = "#F28E8E",
  "D / No F / No P" = "#A6D75B",
  "No D / F / No P" = "#56B4E9",
  "No D / No F / No P" = "#CC79A7",
  "D / F / P"       = "#E6B900",
  "D / No F / P"    = "#009E73",
  "No D / F / P"    = "#0072B2",
  "No D / No F / P" = "#E69F00"
)

p_grp_bm_means <- ggplot(df_long, aes(x = plant_group, y = biomass)) +
  geom_boxplot(outlier.shape = 21, alpha = 0.95) +
  geom_point(data = means_grp_trt,
             aes(y = mean_biomass, colour = treatment),
             position = position_dodge(width = 0.6),
             size = 3) +
  scale_colour_manual(values = pal8, name = "Treatment (D/F/P)") +
  labs(title = "Biomass distribution per functional group",
       x = "Functional group", y = "Biomass (g)") +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    legend.box      = "horizontal",
    legend.text     = element_text(size = 9),
    legend.title    = element_text(size = 10, face = "bold"),
    plot.margin     = margin(10, 10, 30, 10)
  )

save_plot(p_grp_bm_means, "biomass_by_group_with_means")

summary_table <- df_long %>%
  group_by(plant_group) %>%
  summarise(n = n(),
            median_biomass = median(biomass, na.rm = TRUE),
            IQR_biomass    = IQR(biomass, na.rm = TRUE),
            mean_biomass   = mean(biomass, na.rm = TRUE),
            sd_biomass     = sd(biomass, na.rm = TRUE))
print(summary_table)

# Relativer Anteil je Topf 
df_rel <- dat_grp %>%
  mutate(total_bm = forbs + grass + legumes) %>%
  transmute(forbs = 100 * forbs / total_bm,
            grass = 100 * grass / total_bm,
            legumes = 100 * legumes / total_bm) %>%
  pivot_longer(everything(), names_to = "plant_group", values_to = "share_pct")

p_grp_rel <- ggplot(df_rel, aes(plant_group, share_pct)) +
  geom_boxplot(outlier.shape = 21, alpha = 0.95) +
  labs(title = "Relativer Biomasseanteil pro Pflanzengruppe",
       x = "Pflanzengruppe", y = "Anteil an Topf-Biomasse (%)") +
  theme_minimal(base_size = 12)

save_plot(p_grp_rel, "relative_biomass_by_group")

################################################################################
### 7) EMM-Interaktionen visualisieren                                      ###
################################################################################

make_interaction_boxemm <- function(df, model,
                                    x_var, grp_var, facet_var,
                                    y_var        = "bmm",
                                    x_labels     = c("0" = "0", "1" = "1"),
                                    grp_labels   = c("0" = "0", "1" = "1"),
                                    facet_labels = c("0" = "0", "1" = "1"),
                                    palette_fill  = c("#D9ED92", "#9AD1EB"),
                                    palette_point = c("#7AA330", "#2C6EA8"),
                                    letter_y_rel  = 0.06) {
  
  
  stopifnot(all(c(x_var, grp_var, facet_var, y_var) %in% names(df)))
  
  ## Rohdaten für Boxplots
  df_plot <- df %>%
    dplyr::mutate(
      x_lab     = factor(.data[[x_var]],    levels = c("0","1"),
                         labels = x_labels[c("0","1")]),
      grp_lab   = factor(.data[[grp_var]],  levels = c("0","1"),
                         labels = grp_labels[c("0","1")]),
      facet_lab = factor(.data[[facet_var]],levels = c("0","1"),
                         labels = facet_labels[c("0","1")])
    )
  
  ## emmeans
  fml <- stats::as.formula(paste0("~ ", x_var, " * ", grp_var, " | ", facet_var))
  emm <- emmeans::emmeans(model, fml)
  
  ## CLD mit Buchstaben pro Facet
  emm_cld <- multcomp::cld(
    emm,
    by      = facet_var,   # getrennte CLDs je Facet oder lieber alle 8? nicht nur pro facet?
    adjust  = "tukey",
    Letters = letters      
  )
  
  emms_df <- emm_cld %>%
    as.data.frame() %>%
    normalize_emm_cl() %>%
    dplyr::mutate(
      x_lab     = factor(.data[[x_var]],    levels = c(0,1),
                         labels = x_labels[c("0","1")]),
      grp_lab   = factor(.data[[grp_var]],  levels = c(0,1),
                         labels = grp_labels[c("0","1")]),
      facet_lab = factor(.data[[facet_var]],levels = c(0,1),
                         labels = facet_labels[c("0","1")]),
      cld_label = gsub("\\s+", "", .group)  # "ab   " -> "ab"
    )
  
  ## feste Höhe für alle Buchstaben: knapp unter der Facet-Überschrift
  y_range    <- range(df[[y_var]], na.rm = TRUE)
  y_max      <- y_range[2]
  y_lab_val  <- y_max + diff(y_range) * letter_y_rel
  emms_df$y_lab <- y_lab_val
  
  dodge_w <- 0.85
  box_w   <- 0.55 
  
  p <- ggplot(df_plot, aes(x = x_lab, y = .data[[y_var]], fill = grp_lab)) +
    geom_boxplot(position = position_dodge(width = dodge_w),
                 alpha = 0.95, colour = "black") +
    geom_text(data = emms_df,
              aes(x = x_lab, y = y_lab, label = cld_label, group = grp_lab),
              position = position_dodge(width = dodge_w),
              vjust = 0, size = 3,
              inherit.aes = FALSE) +
    facet_wrap(~ facet_lab) +
    scale_fill_manual(values = palette_fill, name = grp_var) +
    scale_colour_manual(values = palette_point, guide = "none") +
    labs(x = x_var, y = "Aboveground biomass (g)") +
    expand_limits(y = y_lab_val) +
    theme_bw() +
    theme(panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey92"),
          legend.title = element_blank())
  
  p
}
## Plots

p_fd_by_poll_boxemm <- make_interaction_boxemm(
  df = dat_bmm, model = mod_treat,
  x_var = "drought", grp_var = "flood", facet_var = "poll",
  x_labels = drought.labs, grp_labels = flood.labs, facet_labels = poll.labs
)

p_fp_by_drought_boxemm <- make_interaction_boxemm(
  df = dat_bmm, model = mod_treat,
  x_var = "flood", grp_var = "poll", facet_var = "drought",
  x_labels = flood.labs, grp_labels = poll.labs, facet_labels = drought.labs
)

p_dp_by_flood_boxemm <- make_interaction_boxemm(
  df = dat_bmm, model = mod_treat,
  x_var = "drought", grp_var = "poll", facet_var = "flood",
  x_labels = drought.labs, grp_labels = poll.labs, facet_labels = flood.labs
)

save_plot(p_fd_by_poll_boxemm,   "emm_box_drought_by_flood_poll")
save_plot(p_fp_by_drought_boxemm,"emm_box_flood_by_poll_drought")
save_plot(p_dp_by_flood_boxemm,  "emm_box_drought_by_poll_flood")





emmip_drought_by_flood_poll_styled <-
  emmip(mod_treat, drought ~ flood | poll, CIs = TRUE) +
  scale_x_discrete(labels = c("0"="no flooding","1"="flooding")) +
  labs(x = "Flooding", colour = "Drought") +
  facet_wrap(~ poll,
             labeller = as_labeller(c("0"="no pollution","1"="pollution"))) +
  scale_colour_discrete(labels = c("0"="no drought","1"="drought")) +
  theme_bw()

save_plot(emmip_drought_by_flood_poll_styled,
          "emmip_drought_by_flood_poll_styled")

emmip_flood_by_poll_drought <-
  emmip(mod_treat, flood ~ poll | drought, CIs = TRUE) +
  scale_x_discrete(labels = c("0"="no pollution","1"="pollution")) +
  labs(x = "Pollution", colour = "Flooding") +
  facet_wrap(~ drought,
             labeller = as_labeller(c("0"="no drought","1"="drought"))) +
  scale_colour_discrete(labels = c("0"="no flooding","1"="flooding")) +
  theme_bw()

save_plot(emmip_flood_by_poll_drought,
          "emmip_flood_by_poll_drought")

emmip_poll_by_drought_flood <-
  emmip(mod_treat, poll ~ drought | flood, CIs = TRUE) +
  scale_x_discrete(labels = c("0"="no drought","1"="drought")) +
  labs(x = "Drought", colour = "Pollution") +
  facet_wrap(~ flood,
             labeller = as_labeller(c("0"="no flooding","1"="flooding"))) +
  scale_colour_discrete(labels = c("0"="no pollution","1"="pollution")) +
  theme_bw()

save_plot(emmip_poll_by_drought_flood,
          "emmip_poll_by_drought_flood")



################################################################################
### BM vs. Aprop (%) — Scatter mit Regressionslinie                          ###
################################################################################

df_bmm_aprop <- dat_bmm %>%
  select(bmm, aprop) %>%
  mutate(aprop_pct = aprop * 100) %>%
  filter(!is.na(bmm), !is.na(aprop_pct))

fit <- lm(bmm ~ aprop_pct, data = df_bmm_aprop)
sf  <- summary(fit)

r2   <- sf$r.squared
r2_txt <- sprintf("R² = %.2f", r2)

# Position für Text etwas anpassen, damit es gut aussieht
x_annot <- 5
y_annot <- max(df_bmm_aprop$bmm, na.rm = TRUE) * 0.95

p_bmm_aprop <- ggplot(df_bmm_aprop, aes(aprop_pct, bmm)) +
  # Punkte etwas größer für Lesbarkeit
  geom_point(alpha = 0.6, size = 1) +
  
  # Regressionslinie: gestrichelt (nicht signifikant)
  geom_smooth(method = "lm",
              se = TRUE,
              colour = "#1E90FF",
              linetype = "dashed",   # <<<< GESTRICHELT
              fill = "grey85",       # SE etwas heller
              linewidth = 0.75) +
  
  # R² Text größer
  annotate("text", x = x_annot, y = y_annot,
           label = r2_txt, hjust = 0, size = 4) + # <<<< GRÖSSER
  
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
  labs(x = "Proportion of mesic species (%)", y = "Aboveground biomass (g)") +
  
  # Theme Anpassungen
  theme_bw(base_size = 12) +         # <<<< GRÖSSERE BASIS-SCHRIFT
  theme(
    panel.grid.major = element_blank(), # <<<< KEINE GITTERLINIEN
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black"),
    axis.title = element_text(face = "bold")
  )
save_plot(p_bmm_aprop, "bmm_vs_aprop")

################################################################################
### SLA                                                                      ###
################################################################################
sla_s3 <- read_excel(data_path, sheet = 3) %>%
  clean_names()


id_col  <- names(sla_s3)[grepl("^(potid|pot_id)$", names(sla_s3),
                               ignore.case = TRUE)][1]
sla_col <- names(sla_s3)[grepl("^sla$", names(sla_s3), ignore.case = TRUE)][1]

if (is.na(id_col) || is.na(sla_col)) {
  stop("Konnte ID- oder SLA-Spalte in Sheet 3 nicht finden. Prüfe 'names(sla_s3)'.")
}

sla_pot <- sla_s3 %>%
  rename(potid = all_of(id_col), sla = all_of(sla_col)) %>%
  mutate(sla = as.numeric(sla)) %>%
  group_by(potid) %>%
  summarise(sla = mean(sla, na.rm = TRUE), .groups = "drop")

if (!"potid" %in% names(dat_grp)) {
  pot_col <- names(dat_grp)[grepl("^(potid|pot_id)$", names(dat_grp),
                                  ignore.case = TRUE)][1]
  if (is.na(pot_col)) stop("In 'dat_grp' fehlt eine potid-Spalte.")
  dat_grp <- dat_grp %>% rename(potid = all_of(pot_col))
}

dat_grp <- dat_grp %>% left_join(sla_pot, by = "potid")

dat_grp %>% select(potid, bm, sla) %>% head()

df_bm_aprop_sla <- dat_grp %>%
  select(potid, bm, aprop, sla) %>%
  mutate(aprop_pct = aprop * 100) %>%
  filter(!is.na(bm), !is.na(aprop_pct), !is.na(sla))

p_bm_vs_aprop_sla <- ggplot(df_bm_aprop_sla,
                            aes(x = aprop_pct, y = bm, colour = sla)) +
  geom_point(alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, colour = "black") +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
  scale_colour_viridis_c(name = "SLA", end = .9) +
  labs(x = "Aprop (%)", y = "Aboveground biomass (g)",
       title = "Biomass vs. Aprop (%) coloured by SLA") +
  theme_bw()

save_plot(p_bm_vs_aprop_sla, "bmm_vs_aprop_coloured_by_sla")

################################################################################
### BM vs. SLA — Scatter mit Regressionslinie                                ###
################################################################################
## Pakete laden ----
library(dplyr)
library(janitor)
library(ggplot2)
library(forcats)
library(readxl)
library(lme4)      # für lmer()

## optional: Konfliktvermeidung bei select()
select <- dplyr::select


## Daten einlesen ----
## SLA-Daten (Sheet 3)
sla_s3 <- read_excel("TUMmesa2_DataCombined_BiomassLeafArea2.xlsx", sheet = 3)


## 1) Biomasse vs. SLA (nutzt dat_grp) ----

df_bm_sla <- dat_grp %>%
  select(potid, bm, sla) %>%
  filter(!is.na(bm), !is.na(sla))

p_bm_vs_sla <- ggplot(df_bm_sla, aes(x = sla, y = bm)) +
  geom_point(alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(
    x     = "SLA",
    y     = "Aboveground biomass (g)",
    title = "Biomass vs. SLA"
  ) +
  theme_bw()

save_plot(p_bm_vs_sla, "bmm_vs_sla")


## 2) SLA nach Arten ----

species_map <- c(
  grass = "Grasses",
  forbs = "Forbs (mix, excl. measured spp.)",
  Sm    = "Sanguisorba minor",
  Lc    = "Lotus corniculatus",
  Tm    = "Tetragonolobus maritimus"
)

sla_by_species <- sla_s3 %>%
  clean_names() %>%
  select(species, sla) %>%
  filter(!is.na(species), !is.na(sla)) %>%
  mutate(
    sla         = as.numeric(sla),
    species_lab = recode(species, !!!as.list(species_map)),
    species_lab = forcats::fct_reorder(
      species_lab, sla,
      .fun   = median,
      .na_rm = TRUE
    )
  )

p_sla_by_species <- ggplot(sla_by_species, aes(x = species_lab, y = sla)) +
  geom_boxplot(outlier.shape = 21, alpha = 0.95) +
  geom_jitter(width = 0.15, alpha = 0.25, size = 1) +
  labs(
    x     = "Species",
    y     = "SLA",
    title = "SLA by species"
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

save_plot(p_sla_by_species, "sla_by_species")


## 3) Datensatz für Mixed Model: alles direkt aus sla_s3 ----
##    - pot_id -> potid
##    - aprop, drought, flood, poll sind schon in sla_s3

sla_spp <- sla_s3 %>%
  clean_names() %>%
  rename(potid = pot_id) %>%   # ID vereinheitlichen
  mutate(
    sla     = as.numeric(sla),
    aprop   = as.numeric(aprop),
    species = factor(species),
    drought = factor(drought),
    flood   = factor(flood),
    poll    = factor(poll),
    potid   = factor(potid)    # für Random Effect
  )


## 4) Gemischtes Modell ----

mod_sla_aprop <- lmer(
  sla ~ aprop * species + drought * flood * poll + (1 | potid),
  data = sla_spp
)

summary(mod_sla_aprop)


library(emmeans)
library(ggplot2)

# Vorhersagen aus dem Modell entlang des aprop-Gradienten
emm_sla_aprop <- emmeans(
  mod_sla_aprop,
  ~ aprop | species,
  at = list(aprop = seq(0, 1, by = 0.05))
)
emm_df <- as.data.frame(emm_sla_aprop)

gg_sla_aprop <- ggplot() +
  # Rohdaten (leicht transparent)
  geom_point(data = sla_spp,
             aes(x = aprop, y = sla, colour = species),
             alpha = 0.3, size = 1) +
  # Konfidenzbänder des Modells
  geom_ribbon(data = emm_df,
              aes(x = aprop, ymin = lower.CL, ymax = upper.CL, fill = species),
              alpha = 0.15, colour = NA) +
  # Modellierte Linien
  geom_line(data = emm_df,
            aes(x = aprop, y = emmean, colour = species),
            size = 1) +
  scale_x_continuous(name = "Proportion of mesic species (aprop)",
                     limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  ylab("Specific leaf area (SLA)") +
  theme_bw(base_size = 12) +
  theme(legend.position = "right")

gg_sla_aprop


################################################################################
### EMMs in Abhängigkeit von aprop                                           ###
################################################################################

emm_aprop <- emmeans(mod_treat,
                     ~ aprop | flood * drought * poll,
                     at = list(aprop = seq(0, 1, by = 0.025)))
emm_aprop_df <- as.data.frame(emm_aprop) %>%
  normalize_emm_cl() %>%
  mutate(
    aprop_pct = aprop * 100,
    flood   = recode(as.character(flood),   !!!flood.labs),
    drought = recode(as.character(drought), !!!drought.labs),
    poll    = recode(as.character(poll),    !!!poll.labs)
  )


p_emm_aprop <- ggplot(emm_aprop_df, aes(aprop_pct, emmean, color = drought)) +
  geom_ribbon(aes(ymin = lower.CL, ymax = upper.CL, fill = drought),
              alpha = .15, color = NA) +
  geom_line(size = 1) +
  facet_grid(poll ~ flood) +
  labs(x = "Aprop (%)", y = "Predicted biomass (EMM)",
       color = "Drought", fill = "Drought",
       title = "Effect of Aprop by flooding and pollution") +
  theme_bw()


save_plot(p_emm_aprop, "emm_aprop_by_stressors")

slopes_aprop <- emtrends(mod_treat, ~ flood * drought * poll, var = "aprop")


slopes_df <- confint(slopes_aprop) %>%
  as.data.frame() %>%
  normalize_emm_cl() %>%
  rename(slope = aprop.trend) %>%
  mutate(
    flood   = recode(as.character(flood),   !!!flood.labs),
    drought = recode(as.character(drought), !!!drought.labs),
    poll    = recode(as.character(poll),    !!!poll.labs)
  )


p_slopes <- ggplot(slopes_df, aes(x = flood, y = slope, color = drought, group = drought)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_point(position = position_dodge(width = .5), size = 2.4) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                position = position_dodge(width = .5), width = .12) +
  facet_wrap(~ poll) +
  labs(x = "Flooding",
       y = "Slope of Aprop (Δ bmm per Aprop)",
       color = "Drought",
       title = "Effect of Aprop on biomass across stressor combinations") +
  theme_bw()

save_plot(p_slopes, "slopes_aprop_by_stressors")

################################################################################
### SLA-Modell & Plots nach Treatment                                       ###
################################################################################

sla_avg <- sla_s3 %>%
  clean_names() %>%
  group_by(pot_id) %>%
  summarise(sla = mean(sla, na.rm = TRUE), .groups = "drop")

sla_art_treat <- sla_s3 %>%
  clean_names() %>%
  filter(!is.na(sla), !is.na(species)) %>%
  mutate(
    flood   = factor(flood,   levels = c(0, 1), labels = c("no flood", "flood")),
    drought = factor(drought, levels = c(0, 1), labels = c("no drought", "drought")),
    poll    = factor(poll,    levels = c(0, 1), labels = c("no pollution", "pollution")),
    species = factor(species)
  )

p_sla_treat <- ggplot(sla_art_treat, aes(x = drought, y = sla, fill = flood)) +
  geom_boxplot(position = position_dodge()) +
  facet_grid(poll ~ species) +
  labs(x = "Drought", y = "SLA (cm²/g)", title = "SLA nach Art und Behandlung") +
  scale_fill_manual(values = c("khaki3", "skyblue3")) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_plot(p_sla_treat, "sla_by_species_and_treatment")

mod_sla <- glmmTMB(
  sla ~ drought * flood * poll + (1 | species),
  data = sla_art_treat,
  family = gaussian()
)

summary(mod_sla)   

sp_labs <- c(
  Lc = "Lotus corniculatus",
  Sm = "Sanguisorba minor",
  Tm = "Tetragonolobus maritimus"
)

plot_sla_one <- function(dat, sp){
  ggplot(dplyr::filter(dat, species == sp),
         aes(x = drought, y = sla, fill = flood)) +
    geom_boxplot(position = position_dodge(width = .75),
                 outlier.shape = 21, alpha = .95) +
    facet_wrap(~ poll, ncol = 1) +                        
    coord_cartesian(ylim = c(0, NA)) +                   
    scale_fill_manual(values = c("no flood" = "khaki3", "flood" = "skyblue3"),
                      name = "flood") +
    labs(x = "Drought", y = "SLA (cm²/g)",
         title = paste("SLA –", sp_labs[sp])) +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 25, hjust = 1),
          strip.background = element_rect(fill = "grey90", color = NA))
}

p_Lc <- plot_sla_one(sla_art_treat, "Lc")
p_Sm <- plot_sla_one(sla_art_treat, "Sm")
p_Tm <- plot_sla_one(sla_art_treat, "Tm")

save_plot(p_Lc, "sla_Lc")
save_plot(p_Sm, "sla_Sm")
save_plot(p_Tm, "sla_Tm")

p_sla_all <- (p_Lc | p_Sm | p_Tm) + 
  patchwork::plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

save_plot(p_sla_all, "sla_all_species", width = 10, height = 5)

emm_sla <- emmeans(mod_sla, ~ drought * flood * poll)
pairs(emm_sla, adjust = "tukey")
plot(emm_sla)  # emmeans-Plot (nicht zwingend ggplot; bei Bedarf separat sichern)

################################################################################
###  Relativer Anteil nach Treatment (Stack-Plots mit 3 FG)                 ###
################################################################################

rel_by_treat <- dat_grp %>%
  mutate(total_bm = forbs + grass + legumes) %>%
  filter(is.finite(total_bm), total_bm > 0) %>%
  transmute(
    potid, flood, drought, poll,
    grass   = 100 * grass   / total_bm,
    legumes = 100 * legumes / total_bm,
    forbs   = 100 * forbs   / total_bm
  ) %>%
  pivot_longer(c(grass, legumes, forbs),
               names_to = "plant_group", values_to = "share_pct") %>%
  mutate(
    plant_group = factor(plant_group,
                         levels = c("grass","legumes","forbs"),
                         labels = c("Grasses","Legumes","Forbs")),
    flood_lab   = factor(as.character(flood),   levels = c("0","1"),
                         labels = flood.labs[c("0","1")]),
    drought_lab = factor(as.character(drought), levels = c("0","1"),
                         labels = drought.labs[c("0","1")]),
    poll_lab    = factor(as.character(poll),    levels = c("0","1"),
                         labels = poll.labs[c("0","1")])
  )

rel_summary <- rel_by_treat %>%
  group_by(poll_lab, flood_lab, drought_lab, plant_group) %>%
  summarise(
    n_pots     = n_distinct(potid),
    mean_share = mean(share_pct, na.rm = TRUE),
    sd_share   = sd(share_pct, na.rm = TRUE),
    se_share   = sd_share / sqrt(n_pots),
    .groups    = "drop"
  )

###############################################################################
# Relative biomass by functional group – getrennt nach Pollution
###############################################################################
library(dplyr)
library(ggplot2)
library(ggrepel)

## Reihenfolge für das Stapeln im Balken:
stack_levels  <- c("Forbs", "Grasses", "Legumes")
legend_order  <- c("Legumes", "Grasses", "Forbs")

fg_cols <- c(
  "Legumes" = "#E07B39",
  "Grasses" = "#1BA098",
  "Forbs"   = "#76B041"
)

rel_summary_plot <- rel_summary %>%
  mutate(
    fd_combo = paste(flood_lab, "/", drought_lab),
    fd_combo = factor(
      fd_combo,
      levels = c("no flooding / no drought",
                 "flooding / no drought",
                 "no flooding / drought",
                 "flooding / drought")
    ),
    plant_group = factor(plant_group, levels = stack_levels)
  ) %>%
  group_by(poll_lab, fd_combo) %>%
  arrange(desc(plant_group), .by_group = TRUE) %>%
  mutate(
    ymax = cumsum(mean_share),
    ymin = dplyr::lag(ymax, default = 0),
    ymid = (ymin + ymax) / 2
  ) %>%
  ungroup()

## Daten für Labels trennen
labels_inside <- rel_summary_plot %>%
  filter(plant_group != "Forbs")

labels_forbs <- rel_summary_plot %>%
  filter(plant_group == "Forbs", mean_share > 0) %>%     # keine 0%-Labels
  mutate(y_label = ymax + 3)                             # etwas über dem Balken

p_rel_simple <- ggplot(rel_summary_plot,
                       aes(x = fd_combo,
                           y = mean_share,
                           fill = plant_group)) +
  geom_col(colour = "white") +
  
  ## Legumes + Grasses: Label in der Mitte des Segments
  geom_text(
    data = labels_inside,
    aes(y = ymid,
        label = sprintf("%.0f%%", mean_share)),
    inherit.aes = TRUE,
    size = 3,
    colour = "black"
  ) +
  
  ## Forbs: Label über dem Balken
  geom_text(
    data = labels_forbs,
    aes(y = y_label,
        label = sprintf("%.0f%%", mean_share)),
    inherit.aes = TRUE,
    size = 3,
    colour = "black"
  ) +
  
  facet_wrap(~ poll_lab, nrow = 1) +
  scale_fill_manual(
    values = fg_cols,
    breaks = legend_order,
    name   = "Functional group"
  ) +
  scale_y_continuous(
    labels = scales::percent_format(scale = 1),
    breaks = seq(0, 100, 25),
    limits = c(0, 113),                      # etwas Luft für Forbs-Labels oben
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x = "Flooding / drought treatment",
    y = "Relative biomass (%)",
    title = "Relative biomass share of functional groups\nacross flooding, drought and pollution treatments"
  ) +
  coord_cartesian(clip = "off") +
  theme_minimal(base_size = 12) +
  theme(
    legend.position    = "bottom",
    axis.text.x        = element_text(angle = 25, hjust = 1),
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.title         = element_text(face = "bold", hjust = 0.5)
  )

p_rel_simple

# Global Means & SE (across ALL treatments)
grand_means <- rel_by_treat %>%
  group_by(plant_group) %>%
  summarise(
    mean = mean(share_pct, na.rm=TRUE),
    se   = sd(share_pct, na.rm=TRUE) / sqrt(n()),
    min  = min(share_pct, na.rm=TRUE),
    max  = max(share_pct, na.rm=TRUE)
  )
print(grand_means)
