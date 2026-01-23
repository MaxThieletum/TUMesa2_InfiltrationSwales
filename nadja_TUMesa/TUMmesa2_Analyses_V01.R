################################################################################
### TUMesa 2
### Analysis Script
### Optimized 
################################################################################

# -------------------------------------------------------------------------
# Step 0: Environment & Packages
# -------------------------------------------------------------------------
Sys.setenv(LANG = "en") # Force R to output error messages in English

# --- Core Data Science & Import ---
library(tidyverse)    # Loads core packages: ggplot2, dplyr, tidyr, stringr, forcats
library(readxl)       # Importing Excel files (.xlsx)
library(janitor)      # Data cleaning tools (e.g., clean_names())
library(lubridate)    # Easy handling of dates and times
library(here)         # Robust, relative file paths (project-based)

# --- Statistics & Modeling ---
library(glmmTMB)      # Generalized Linear Mixed Models (GLMMs)
library(lme4)         # Linear Mixed Models (LMMs)
library(car)          # Type II/III ANOVA tables (Anova) and VIF checks
library(DHARMa)       # Residual diagnostics for hierarchical (mixed) models
library(emmeans)      # Estimated Marginal Means (post-hoc tests & contrasts)
library(multcomp)     # Simultaneous inference & multiple comparisons
library(multcompView) # Compact Letter Displays (CLD) 

# --- Visualization Extensions ---
library(patchwork)    # Combining multiple plots into one layout
library(ggrepel)      # Non-overlapping text labels for ggplot2

# Resolve conflicts
select <- dplyr::select 

# Set options
options(contrasts = c("contr.sum", "contr.poly")) # Important for Type III Anova
set.seed(1) # Reproducibility

# -------------------------------------------------------------------------
# Step 1: Define Paths & Helper Functions
# -------------------------------------------------------------------------

base_dir  <- "C:/R_temporary/nadja_TUMesa"
data_path <- file.path(base_dir, "TUMmesa2_DataCombined_BiomassLeafArea2.xlsx")
output_dir <- file.path(base_dir, "output")

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# --- Label Definitions (Global) ---
# Used for clean plotting later
drought.labs <- c("0" = "no drought",   "1" = "drought")
flood.labs   <- c("0" = "no flooding",  "1" = "flooding")
poll.labs    <- c("0" = "no pollution", "1" = "pollution")

# --- Helper Function: Standardize EMMeans Column Names ---
normalize_emm_cl <- function(df) {
  # If lower.CL / upper.CL already exist, do nothing
  if ("lower.CL" %in% names(df) && "upper.CL" %in% names(df)) {
    return(df)
  }
  # Handle emmeans >= 2.0 naming (asymp.LCL / asymp.UCL)
  if ("asymp.LCL" %in% names(df) && "asymp.UCL" %in% names(df)) {
    df <- df %>%
      dplyr::rename(
        lower.CL = asymp.LCL,
        upper.CL = asymp.UCL
      )
  }
  df
}

# --- Helper Function: Save Plots ---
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
  message("Plot saved: ", file)
  # print(p) # Optional: comment in if you want to see every plot in the console
  invisible(p)
}


################################################################################
###                             Import Data                                  ###
################################################################################

# Sheet 8: Biomass Data
dat_bmm <- read_excel(data_path, sheet = 8) %>%
  janitor::clean_names() %>%
  mutate(
    bmm     = as.numeric(bmm),
    flood   = factor(flood),      
    drought = factor(drought),    
    poll    = factor(poll),       
    tr_com  = factor(tr_com)
  )

# Sheet 6: Group Data
dat_grp <- read_excel(data_path, sheet = 6) %>%
  janitor::clean_names()

################################################################################
### 0) Linear Full Model (Basic Check)                                       ###
################################################################################

lm_treat <- lm(
  bmm ~ aprop * drought * flood * poll,
  data = dat_bmm
)

summary(lm_treat)


################################################################################
###                    1) Fit Treatment GLMM & Output                        ###
################################################################################
# Note: Currently using lm (Linear Model). Switch to lmer/glmmTMB if random effects are needed.
mod_treat <- lm(
  bmm ~ flood * drought * poll * aprop,
  data = dat_bmm
)

summary(mod_treat)
cat("--- ANOVA TABLE (Type III) ---\n")
print(Anova(mod_treat, type = "III"))


################################################################################
###                    2) Model Diagnostics with DHARMa                      ###
################################################################################
res_treat <- simulateResiduals(mod_treat)
plot(res_treat)  # DHARMa plot function

testDispersion(res_treat)
testUniformity(res_treat)
testQuantiles(res_treat)

# Classical Residuals vs Fitted Plot
res_df <- data.frame(
  fitted = predict(mod_treat, type = "response"),
  res    = residuals(mod_treat, type = "pearson")
)

p_resid <- ggplot(res_df, aes(fitted, res)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_point(alpha = .5) +
  labs(x = "Fitted values", y = "Pearson residuals") +
  theme_bw()

save_plot(p_resid, "residuals_vs_fitted")

################################################################################
###                    3) Post-hoc: EMMEANS for Effects                      ###
################################################################################
# Pairwise comparisons
emmeans(mod_treat, pairwise ~ drought)
emmeans(mod_treat, pairwise ~ poll)

# Simple effects / Interactions
emmeans(mod_treat, pairwise ~ drought | flood * poll)

# Visualization of interaction
p_emmip_drought <- emmip(mod_treat, drought ~ flood | poll, CIs = TRUE)
save_plot(p_emmip_drought, "emmip_drought_by_flood_poll")

# Interaction contrasts
emmeans(mod_treat, pairwise ~ flood:drought)
emmeans(mod_treat, pairwise ~ drought:poll)
emmeans(mod_treat, pairwise ~ flood:poll)

# Interpretation:
# Biomass increases under stress – both Drought and Pollution increase 
# mean biomass; largest boost from combined stressors.

################################################################################
### 4) Comparison Plot (Boxplots + EMMs + CLD)                               ###
################################################################################

# Fit model with Random Effect for CLD calculation
mod_cat <- glmmTMB(
  bmm ~ flood * drought * poll + (1 | tr_com),
  data = dat_bmm,
  REML = FALSE
)

emm_fd_by_poll <- emmeans(mod_cat, ~ flood * drought | poll)

# Calculate CLD (Compact Letter Display)
letters_df <- cld(
  emm_fd_by_poll,
  by      = "poll",        
  adjust  = "tukey",
  Letters = letters
) %>%
  as.data.frame() %>%
  mutate(
    poll_lab    = factor(as.character(poll),    levels = c("0","1"), labels = poll.labs),
    drought_lab = factor(as.character(drought), levels = c("0","1"), labels = drought.labs),
    flood_lab   = factor(as.character(flood),   levels = c("0","1"), labels = flood.labs),
    letters = str_trim(.group),
    y = emmean + 1.5
  ) %>%
  dplyr::select(poll_lab, drought_lab, flood_lab, letters, y)


################################################################################
### 5) Simple Boxplots per Stressor with Stats                               ###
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

## Calculate p, R² + N
pvals <- df_stressors %>%
  group_by(stressor) %>%
  summarise(
    test   = list(t.test(bmm ~ level)),
    n_tot  = n(),
    n_no   = sum(level == "No"),
    n_yes  = sum(level == "Yes"),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    p    = test$p.value,
    tval = test$statistic,
    df   = test$parameter,
    r2   = (tval^2) / (tval^2 + df),
    label = paste0(
      "N = ", n_tot, "\n",
      "p = ", signif(p, 3),
      ", R² = ", sprintf("%.2f", r2)
    )
  ) %>%
  ungroup()

p_all <- ggplot(
  df_stressors,
  aes(x = level, y = bmm,
      fill = interaction(stressor, level, sep = "."))
) +
  # 1. Raw data (Jitter) BEHIND boxplots
  geom_jitter(
    position = position_jitter(width = 0.2),
    size = 1,
    alpha = 0.4,
    colour = "grey30"
  ) +
  # 2. Boxplot on top
  geom_boxplot(
    width = 0.5,
    alpha = 0.85,
    colour = "black",
    outlier.shape = NA
  ) +
  facet_grid(. ~ stressor) +
  scale_fill_manual(values = fill_vals, guide = "none") +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))) + 
  labs(
    title = NULL,
    x = NULL,
    y = "Aboveground biomass (g)"
  ) +
  geom_text(
    data = pvals,
    aes(x = 1.5,
        y = max(df_stressors$bmm) * 1.1,
        label = label),
    inherit.aes = FALSE,
    hjust = 0.5,
    size = 3.5,
    lineheight = 0.9
  ) +
  theme_bw(base_size = 15) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.spacing.x    = unit(1.5, "lines"),
    strip.background   = element_rect(fill = "grey92", colour = NA),
    strip.text         = element_text(face = "bold", size = 14),
    axis.text          = element_text(size = 12, colour = "black"),
    axis.title.y       = element_text(margin = margin(r = 10), size = 14), 
    aspect.ratio       = 1.3
  )

save_plot(p_all, "bmm_stressors_boxplot")


################################################################################
### 6) Biomass by Plant Groups (forbs/grass/legumes)                         ###
################################################################################

df_long <- dat_grp %>%
  pivot_longer(c(forbs, grass, legumes),
               names_to = "plant_group", values_to = "biomass") %>%
  mutate(
    plant_group = factor(plant_group, levels = c("forbs","grass","legumes"),
                         labels = c("Forbs","Grasses","Legumes")),
    drought_f   = factor(drought, levels = c(0,1), labels = c("No D","D")),
    flood_f     = factor(flood,   levels = c(0,1), labels = c("No F","F")),
    poll_f      = factor(poll,    levels = c(0,1), labels = c("No P","P")),
    treatment   = paste(drought_f, flood_f, poll_f, sep = " / ")
  )

# Calculate group means
means_grp_trt <- df_long %>%
  group_by(plant_group, treatment) %>%
  summarise(mean_biomass = mean(biomass, na.rm = TRUE), .groups = "drop")

treat_levels <- unique(df_long$treatment)
df_long <- df_long %>% mutate(treatment = factor(treatment, levels = treat_levels))
means_grp_trt <- means_grp_trt %>% mutate(treatment = factor(treatment, levels = treat_levels))

# Color Palette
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

# Relative Share per Pot
df_rel <- dat_grp %>%
  mutate(total_bm = forbs + grass + legumes) %>%
  transmute(forbs = 100 * forbs / total_bm,
            grass = 100 * grass / total_bm,
            legumes = 100 * legumes / total_bm) %>%
  pivot_longer(everything(), names_to = "plant_group", values_to = "share_pct")

p_grp_rel <- ggplot(df_rel, aes(plant_group, share_pct)) +
  geom_boxplot(outlier.shape = 21, alpha = 0.95) +
  labs(title = "Relative biomass share per plant group",
       x = "Plant Group", y = "Share of Pot Biomass (%)") +
  theme_minimal(base_size = 12)

save_plot(p_grp_rel, "relative_biomass_by_group")


################################################################################
### 7) Visualize EMM Interactions                                            ###
################################################################################

make_interaction_boxemm <- function(df, model,
                                    x_var, grp_var, facet_var,
                                    y_var        = "bmm",
                                    x_labels     = c("0" = "0", "1" = "1"),
                                    grp_labels   = c("0" = "0", "1" = "1"),
                                    facet_labels = c("0" = "0", "1" = "1"),
                                    palette_fill  = c("#E69F00", "#56B4E9"), 
                                    palette_point = c("khaki4", "dodgerblue4"),
                                    letter_y_rel  = 0.06) {
  
  stopifnot(all(c(x_var, grp_var, facet_var, y_var) %in% names(df)))
  
  ## 1. Prepare raw data for boxplots
  df_plot <- df %>%
    dplyr::mutate(
      x_lab     = factor(.data[[x_var]],    levels = c("0","1"), labels = x_labels[c("0","1")]),
      grp_lab   = factor(.data[[grp_var]],  levels = c("0","1"), labels = grp_labels[c("0","1")]),
      facet_lab = factor(.data[[facet_var]],levels = c("0","1"), labels = facet_labels[c("0","1")])
    )
  
  ## 2. Calculate emmeans
  fml <- stats::as.formula(paste0("~ ", x_var, " * ", grp_var, " | ", facet_var))
  emm <- emmeans::emmeans(model, fml)
  
  ## 3. CLD (Compact Letter Display)
  emm_cld <- multcomp::cld(
    emm,
    by      = NULL,        
    adjust  = "tukey",
    Letters = letters      
  )
  
  ## 4. Helper function or direct conversion
  emms_df_base <- normalize_emm_cl(as.data.frame(emm_cld))
  
  emms_df <- emms_df_base %>%
    dplyr::mutate(
      x_lab     = factor(.data[[x_var]],    levels = c("0","1"), labels = x_labels[c("0","1")]),
      grp_lab   = factor(.data[[grp_var]],  levels = c("0","1"), labels = grp_labels[c("0","1")]),
      facet_lab = factor(.data[[facet_var]],levels = c("0","1"), labels = facet_labels[c("0","1")]),
      cld_label = gsub("\\s+", "", .group) 
    )
  
  ## 5. Y-Position for letters
  y_range    <- range(df[[y_var]], na.rm = TRUE)
  y_max      <- y_range[2]
  y_lab_val  <- y_max + diff(y_range) * letter_y_rel
  emms_df$y_lab <- y_lab_val
  
  dodge_w <- 0.85
  
  ## 6. Create Plot
  p <- ggplot(df_plot, aes(x = x_lab, y = .data[[y_var]], fill = grp_lab)) +
    geom_boxplot(position = position_dodge(width = dodge_w),
                 alpha = 0.95, colour = "black", outlier.shape = 16) +
    geom_text(data = emms_df,
              aes(x = x_lab, y = y_lab, label = cld_label, group = grp_lab),
              position = position_dodge(width = dodge_w),
              vjust = 0, size = 4, fontface = "bold", 
              inherit.aes = FALSE) +
    facet_wrap(~ facet_lab) +
    scale_fill_manual(values = palette_fill, name = NULL) + 
    scale_colour_manual(values = palette_point, guide = "none") +
    labs(x = NULL, y = "Aboveground biomass (g)") +
    expand_limits(y = y_lab_val * 1.05) +
    theme_bw(base_size = 14) +
    theme(
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey92"),
      strip.text = element_text(face = "bold", size = 15),
      legend.title = element_blank(),
      legend.position = "bottom"
    ) 
  
  return(p)
}

# --- Plot Calls ---
# 1. Drought * Flood | Pollution
p_fd_by_poll_boxemm <- make_interaction_boxemm(
  df = dat_bmm, model = mod_treat,
  x_var = "drought", grp_var = "flood", facet_var = "poll",
  x_labels = drought.labs, grp_labels = flood.labs, facet_labels = poll.labs,
  palette_fill = c("#E69F00", "#56B4E9")
)

# 2. Flood * Pollution | Drought
p_fp_by_drought_boxemm <- make_interaction_boxemm(
  df = dat_bmm, model = mod_treat,
  x_var = "flood", grp_var = "poll", facet_var = "drought",
  x_labels = flood.labs, grp_labels = poll.labs, facet_labels = drought.labs,
  palette_fill = c("#E69F00", "#56B4E9")
)

# 3. Drought * Pollution | Flood
p_dp_by_flood_boxemm <- make_interaction_boxemm(
  df = dat_bmm, model = mod_treat,
  x_var = "drought", grp_var = "poll", facet_var = "flood",
  x_labels = drought.labs, grp_labels = poll.labs, facet_labels = flood.labs,
  palette_fill = c("#E69F00", "#56B4E9")
)

# Save
save_plot(p_fd_by_poll_boxemm,   "emm_box_drought_by_flood_poll")
save_plot(p_fp_by_drought_boxemm,"emm_box_flood_by_poll_drought")
save_plot(p_dp_by_flood_boxemm,  "emm_box_drought_by_poll_flood")

# EMMIP Plots (Interaction Plots)
emmip_drought_by_flood_poll_styled <-
  emmip(mod_treat, drought ~ flood | poll, CIs = TRUE) +
  scale_x_discrete(labels = flood.labs) +
  labs(x = "Flooding", colour = "Drought") +
  facet_wrap(~ poll, labeller = as_labeller(poll.labs)) +
  scale_colour_discrete(labels = drought.labs) +
  theme_bw()

save_plot(emmip_drought_by_flood_poll_styled, "emmip_drought_by_flood_poll_styled")


################################################################################
### BM vs. Aprop (%) — Scatter with Regression Line                          ###
################################################################################

df_bmm_aprop <- dat_bmm %>%
  select(bmm, aprop) %>%
  mutate(aprop_pct = aprop * 100) %>%
  filter(!is.na(bmm), !is.na(aprop_pct))

fit <- lm(bmm ~ aprop_pct, data = df_bmm_aprop)
sf  <- summary(fit)
r2_txt <- sprintf("R² = %.2f", sf$r.squared)

p_bmm_aprop <- ggplot(df_bmm_aprop, aes(aprop_pct, bmm)) +
  geom_point(alpha = 0.6, size = 1) +
  geom_smooth(method = "lm", se = TRUE, colour = "#1E90FF",
              linetype = "dashed", fill = "grey85", linewidth = 0.75) +
  annotate("text", x = 5, y = max(df_bmm_aprop$bmm, na.rm = TRUE) * 0.95,
           label = r2_txt, hjust = 0, size = 6) +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
  labs(x = "Proportion of mesic species (%)", y = "Aboveground biomass (g)") +
  theme_bw(base_size = 15) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black")
  )

save_plot(p_bmm_aprop, "bmm_vs_aprop")

################################################################################
### SLA Analysis                                                             ###
################################################################################

# Import SLA Data (Sheet 3)
sla_s3 <- read_excel(data_path, sheet = 3) %>%
  clean_names()

# --- Merge SLA Data with Group Data ---
id_col  <- names(sla_s3)[grepl("^(potid|pot_id)$", names(sla_s3), ignore.case = TRUE)][1]
sla_col <- names(sla_s3)[grepl("^sla$", names(sla_s3), ignore.case = TRUE)][1]

if (is.na(id_col) || is.na(sla_col)) {
  stop("Could not find ID or SLA column in Sheet 3.")
}

sla_pot <- sla_s3 %>%
  rename(potid = all_of(id_col), sla = all_of(sla_col)) %>%
  mutate(sla = as.numeric(sla)) %>%
  group_by(potid) %>%
  summarise(sla = mean(sla, na.rm = TRUE), .groups = "drop")

# Ensure dat_grp has 'potid'
if (!"potid" %in% names(dat_grp)) {
  pot_col <- names(dat_grp)[grepl("^(potid|pot_id)$", names(dat_grp), ignore.case = TRUE)][1]
  if (is.na(pot_col)) stop("Missing 'potid' column in 'dat_grp'.")
  dat_grp <- dat_grp %>% rename(potid = all_of(pot_col))
}

dat_grp <- dat_grp %>% left_join(sla_pot, by = "potid")


# --- Plot: Biomass vs Aprop colored by SLA ---
df_bm_aprop_sla <- dat_grp %>%
  select(potid, bm, aprop, sla) %>%
  mutate(aprop_pct = aprop * 100) %>%
  filter(!is.na(bm), !is.na(aprop_pct), !is.na(sla))

p_bm_vs_aprop_sla <- ggplot(df_bm_aprop_sla, aes(x = aprop_pct, y = bm, colour = sla)) +
  geom_point(alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, colour = "black") +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
  scale_colour_viridis_c(name = "SLA", end = .9) +
  labs(x = "Aprop (%)", y = "Aboveground biomass (g)",
       title = "Biomass vs. Aprop (%) coloured by SLA") +
  theme_bw()

save_plot(p_bm_vs_aprop_sla, "bmm_vs_aprop_coloured_by_sla")


################################################################################
### SLA Model & Plots per Treatment (Optimized)                              ###
################################################################################

# Prepare data for analysis
sla_art_treat <- sla_s3 %>%
  clean_names() %>%
  filter(!is.na(sla), !is.na(species)) %>%
  mutate(
    flood   = factor(flood,   levels = c(0, 1), labels = c("no flood", "flood")),
    drought = factor(drought, levels = c(0, 1), labels = c("no drought", "drought")),
    poll    = factor(poll,    levels = c(0, 1), labels = c("no pollution", "pollution")),
    species = factor(species)
  )

# --- SLA Linear Model ---
mod_sla <- lm(
  sla ~ drought * flood * poll * species,
  data = sla_art_treat
)

cat("--- ANOVA TABLE SLA (Type III) ---\n")
print(car::Anova(mod_sla, type = "III"))


# --- Figure 3 Style Plot Function ---
sp_labs <- c(
  Lc = "Lotus corniculatus",
  Sm = "Sanguisorba minor",
  Tm = "Tetragonolobus maritimus"
)

plot_sla_one <- function(dat, sp){
  dat_sub <- dplyr::filter(dat, species == sp)
  
  y_min <- min(dat_sub$sla, na.rm = TRUE)
  y_max <- max(dat_sub$sla, na.rm = TRUE)
  y_rng <- y_max - y_min
  
  lim_lower <- max(0, y_min - (y_rng * 0.1)) 
  lim_upper <- y_max + (y_rng * 0.1)
  
  ggplot(dat_sub, aes(x = drought, y = sla, fill = flood)) +
    geom_boxplot(width = 0.5, position = position_dodge(width = 0.75),
                 outlier.shape = 21, alpha = 0.95, colour = "black") +
    facet_wrap(~ poll, ncol = 2) +                      
    coord_cartesian(ylim = c(lim_lower, lim_upper)) +                   
    scale_fill_manual(
      values = c("no flood" = "#E69F00", "flood" = "#56B4E9"), 
      labels = c("no flooding", "flooding"),
      name = NULL
    ) +
    labs(x = NULL, y = "SLA (cm²/g)", title = paste(sp_labs[sp])) + 
    theme_bw(base_size = 14) + 
    theme(
      axis.text.x = element_text(angle = 0, hjust = 0.5, color="black"),
      axis.text.y = element_text(color="black"),
      strip.background = element_rect(fill = "grey85", color = "black"),
      strip.text = element_text(face = "bold", size = 12, color = "black"),
      legend.position = "bottom",
      legend.key.size = unit(0.8, "cm"),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
      plot.title = element_text(face = "bold", size = 14)
    )
}

# Generate and Save Plots
p_Lc <- plot_sla_one(sla_art_treat, "Lc")
p_Sm <- plot_sla_one(sla_art_treat, "Sm")
p_Tm <- plot_sla_one(sla_art_treat, "Tm")

save_plot(p_Lc, "sla_Lc_fig3style")
save_plot(p_Sm, "sla_Sm_fig3style")
save_plot(p_Tm, "sla_Tm_fig3style")


################################################################################
###  Relative Share by Treatment (Stack-Plots with 3 FG)                     ###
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
    plant_group = factor(plant_group, levels = c("grass","legumes","forbs"),
                         labels = c("Grasses","Legumes","Forbs")),
    flood_lab   = factor(as.character(flood),   levels = c("0","1"), labels = flood.labs),
    drought_lab = factor(as.character(drought), levels = c("0","1"), labels = drought.labs),
    poll_lab    = factor(as.character(poll),    levels = c("0","1"), labels = poll.labs)
  )

rel_summary <- rel_by_treat %>%
  group_by(poll_lab, flood_lab, drought_lab, plant_group) %>%
  summarise(
    n_pots     = n_distinct(potid),
    mean_share = mean(share_pct, na.rm = TRUE),
    .groups    = "drop"
  )

# Stacked Bar Plot Logic
stack_levels  <- c("Forbs", "Grasses", "Legumes")
legend_order  <- c("Legumes", "Grasses", "Forbs")
fg_cols <- c("Legumes" = "#E07B39", "Grasses" = "#1BA098", "Forbs"   = "#76B041")

rel_summary_plot <- rel_summary %>%
  mutate(
    fd_combo = paste(flood_lab, "/", drought_lab),
    fd_combo = factor(fd_combo, levels = c("no flooding / no drought",
                                           "flooding / no drought",
                                           "no flooding / drought",
                                           "flooding / drought")),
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

labels_inside <- rel_summary_plot %>% filter(plant_group != "Forbs")
labels_forbs  <- rel_summary_plot %>% filter(plant_group == "Forbs", mean_share > 0) %>%
  mutate(y_label = ymax + 3)

p_rel_simple <- ggplot(rel_summary_plot, aes(x = fd_combo, y = mean_share, fill = plant_group)) +
  geom_col(colour = "white") +
  geom_text(data = labels_inside, aes(y = ymid, label = sprintf("%.0f%%", mean_share)),
            inherit.aes = TRUE, size = 3, colour = "black") +
  geom_text(data = labels_forbs, aes(y = y_label, label = sprintf("%.0f%%", mean_share)),
            inherit.aes = TRUE, size = 3, colour = "black") +
  facet_wrap(~ poll_lab, nrow = 1) +
  scale_fill_manual(values = fg_cols, breaks = legend_order, name = "Functional group") +
  scale_y_continuous(labels = scales::percent_format(scale = 1),
                     limits = c(0, 113), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Flooding / drought treatment", y = "Relative biomass (%)",
       title = "Relative biomass share of functional groups") +
  coord_cartesian(clip = "off") +
  theme_minimal(base_size = 12) +
  theme(
    legend.position    = "bottom",
    axis.text.x        = element_text(angle = 25, hjust = 1),
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.title         = element_text(face = "bold", hjust = 0.5)
  )

save_plot(p_rel_simple, "relative_biomass_stacked")
