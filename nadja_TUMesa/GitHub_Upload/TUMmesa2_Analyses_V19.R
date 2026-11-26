################################################################################
### Native grassland mixtures for urban infiltration swales under
### multifactorial stress - analysis script
###
### Thiele MF, Berger NK, Teixeira LH, Bauer M, Kollmann J (2026)
### PLOS ONE, manuscript PONE-D-26-17502
### Contact: Max F. Thiele, Restoration Ecology, Technical University of Munich
###
### Data and script: https://github.com/MaxThieletum/TUMesa2_InfiltrationSwales
###                  (each release archived on Zenodo with a DOI)
###
### Version V19 (26 Nov 2026): table numbers in the comments aligned with the
### revised manuscript (Table 1, S6-S8 Table); analysis unchanged.

################################################################################


### 0  Setup ###################################################################

Sys.setenv(LANG = "en")

library(tidyverse)   # data handling, ggplot2
library(readxl)      # read .xlsx
library(janitor)     # clean_names()
library(car)         # Type III ANOVA (Fox & Weisberg 2019)
library(DHARMa)      # residual diagnostics (Hartig 2024)
library(emmeans)     # estimated marginal means (Lenth & Piaskowski 2025)
library(multcomp)    # compact letter display (Hothorn et al. 2008)
library(lme4)        # random-intercept check for leaf traits (Bates et al. 2015)
library(patchwork)   # multi-panel S2 Fig

select <- dplyr::select                       # MASS (via multcomp) masks select()

options(contrasts = c("contr.sum", "contr.poly"))
stopifnot(getOption("contrasts")[1] == "contr.sum")   # guard: other codings
                                                      # change every Type III test
set.seed(1)                                   # reproducible jitter in figures
run_start <- Sys.time()                       # marks files written in this run

data_path  <- "TUMmesa2_DataCombined_BiomassLeafArea2.xlsx"
if (!file.exists(data_path))
  stop("Data file not found in the working directory (", getwd(), ").\n",
       "Set the working directory to the folder containing the script and data, ",
       "e.g. setwd(\"path/to/folder\") or, in RStudio, ",
       "Session > Set Working Directory > To Source File Location.")
output_dir     <- "output"       # previews, tables, diagnostics
submission_dir <- "PLOSOne"      # upload-ready figures and SI tables only
dir.create(output_dir, showWarnings = FALSE)
dir.create(submission_dir, showWarnings = FALSE)

drought.labs <- c("0" = "no drought",   "1" = "drought")
flood.labs   <- c("0" = "no flooding",  "1" = "flooding")
poll.labs    <- c("0" = "no pollution", "1" = "pollution")

# File names of all figures (PLOS labels), set in one place. If the numbering
# in the manuscript changes, change it here only.
include_timeline <- TRUE    # TRUE: timeline of the treatments as S1 Fig
fig_files <- c(composition       = "Fig1",   # biomass vs seeded composition
               stressors         = "Fig2",   # marginal stressor effects
               interaction       = "Fig3",   # three-way interaction
               sla_Lc            = "Fig4",   # SLA Lotus corniculatus
               sla_Sm            = "Fig5",   # SLA Sanguisorba minor
               sla_Tm            = "Fig6",   # SLA Tetragonolobus maritimus
               srl               = "Fig7",   # specific root length
               timeline          = "S1_Fig", # only if include_timeline = TRUE
               roots_composition = if (include_timeline) "S2_Fig" else "S1_Fig",
               root_diameter     = if (include_timeline) "S3_Fig" else "S2_Fig")



write_checked <- function(write_fun, dest) {
  tmp <- tempfile(fileext = paste0(".", tools::file_ext(dest)))
  write_fun(tmp)
  if (!file.exists(tmp)) stop("Could not create ", dest, call. = FALSE)
  ok <- FALSE
  for (i in 1:3) {
    ok <- suppressWarnings(file.copy(tmp, dest, overwrite = TRUE)) &&
          file.size(dest) == file.size(tmp)
    if (ok) break
    Sys.sleep(2)
  }
  unlink(tmp)
  if (!ok) stop(dest, " could not be written. Close it in all programs (image ",
                "viewer, Explorer preview pane, Word, Excel), pause OneDrive if the ",
                "folder is synced, and source the script again.", call. = FALSE)
  invisible(dest)
}

save_plot <- function(p, name, width = 7.5, height = 5.5, dpi = 300, final = TRUE) {
  stopifnot(width <= 7.5, height <= 8.75)
  tif_dir  <- if (final) submission_dir else output_dir
  tif_file <- file.path(tif_dir, paste0(name, if (final) "" else "_PRELIMINARY", ".tif"))
  write_checked(function(f) ggsave(f, p, device = "tiff", width = width,
                                   height = height, dpi = dpi, compression = "lzw"),
                tif_file)
  png_file <- file.path(output_dir, paste0(name, ".png"))       # quick preview
  tryCatch(write_checked(function(f) ggsave(f, p, width = width, height = height,
                                            dpi = dpi), png_file),
           error = function(e) warning("Preview not updated (file open?): ", png_file,
                                       call. = FALSE))
  old <- file.path(submission_dir, paste0(name, ".tif"))
  if (!final && file.exists(old)) {
    file.remove(old)
    message("Removed outdated ", old)
  }
  message("Saved: ", tif_file)
  invisible(p)
}

# Lists which figure files are present in ./PLOSOne.
submission_status <- function() {
  expected <- fig_files[include_timeline | names(fig_files) != "timeline"]
  files    <- list.files(submission_dir, full.names = TRUE)
  state <- vapply(expected, function(x) {
    f <- files[startsWith(basename(files), paste0(x, "."))]
    if (length(f) == 0) return(" ")
    if (all(file.mtime(f) < run_start)) return("!")
    "x"
  }, "")
  note <- ifelse(state == "!", "   (old file from an earlier run)", "")
  cat("\nFigure files in ./", submission_dir, ":\n", sep = "")
  cat(sprintf("  [%s] %s%s\n", state, expected, note), sep = "")
  cat("  x = written in this run, ! = not updated in this run, blank = missing\n")
  invisible(state)
}

normalize_emm_cl <- function(df) {            # emmeans may name CIs asymp.LCL/UCL
  if (all(c("asymp.LCL", "asymp.UCL") %in% names(df)))
    df <- dplyr::rename(df, lower.CL = asymp.LCL, upper.CL = asymp.UCL)
  df
}

# The data sheets store the nominal mixture ratios 0.33 and 0.67. The seeds
# actually sown (S4 Table: 7 vs 13 seeds per species) correspond to 0.35/0.65.
recode_aprop <- function(x) dplyr::case_when(
  abs(x - 0.33) < 1e-6 ~ 0.35,
  abs(x - 0.67) < 1e-6 ~ 0.65,
  TRUE ~ x
)


### 1  Data import #############################################################

# Sheet 8: means of the two replicate pots per mixture x treatment (n = 56)
dat_bmm <- read_excel(data_path, sheet = 8) %>%
  clean_names() %>%
  mutate(bmm     = as.numeric(bmm),
         across(c(flood, drought, poll), factor),
         aprop   = recode_aprop(aprop),
         aprop_c = aprop - mean(aprop, na.rm = TRUE))
stopifnot(nrow(dat_bmm) == 56)

# Sheet 6: functional group biomass per pot
dat_grp <- read_excel(data_path, sheet = 6) %>%
  clean_names() %>%
  mutate(aprop = recode_aprop(aprop))
if (!"potid" %in% names(dat_grp)) dat_grp <- rename(dat_grp, potid = pot_id)

# Sheet 3: leaf traits per pot and phytometer species
sla_s3 <- read_excel(data_path, sheet = 3) %>%
  clean_names() %>%
  rename(potid = pot_id)


### 2  Aboveground biomass: model, ANOVA, diagnostics ##########################

# Hypothesis 4: does composition modify the stressor responses?
m_add  <- lm(bmm ~ aprop_c + flood * drought * poll, data = dat_bmm)
m_full <- lm(bmm ~ aprop_c * flood * drought * poll, data = dat_bmm)

print(anova(m_add, m_full))   # 7 composition x stressor terms jointly
print(AIC(m_add, m_full))     # m_full slightly lower AIC, but dAIC < 2: both
                              # similarly supported (Burnham & Anderson 2002)
mod_treat <- m_add            # additive model retained (parsimony, F-test n.s.)

print(Anova(mod_treat, type = "III"))

res_treat <- simulateResiduals(mod_treat)
plot(res_treat)
print(testDispersion(res_treat))   # p-values reported in the response letter
print(testUniformity(res_treat))
print(testOutliers(res_treat))
print(testQuantiles(res_treat))


### 3  Aboveground biomass: post-hoc comparisons ###############################
# Estimated marginal means do not depend on the contrast coding.
# Each simple effect compares two levels, i.e. one test, no adjustment needed.
# print() is needed: Source (Ctrl+Shift+S) does not print results by itself.

print(emmeans(mod_treat, pairwise ~ drought | flood * poll))   # drought within cells
print(emmeans(mod_treat, pairwise ~ flood   | drought * poll)) # flooding within cells

# Letters for Fig 3: all eight means as one family (28 Sidak-adjusted tests)
cld_fig3 <- multcomp::cld(emmeans(mod_treat, ~ drought * flood * poll),
                          adjust = "sidak", Letters = letters)
print(cld_fig3)
# All 28 Sidak-adjusted pairwise comparisons behind the letters (p-values in the text)
print(pairs(emmeans(mod_treat, ~ drought * flood * poll), adjust = "sidak"))

# Welch t-tests per stressor (Fig 2). These average over the other two
# stressors and are descriptive only; inference is based on mod_treat.
df_stress <- dat_bmm %>%
  select(bmm, flood, drought, poll) %>%
  pivot_longer(c(flood, drought, poll), names_to = "stressor", values_to = "level") %>%
  mutate(stressor = factor(stressor, c("flood", "drought", "poll"),
                           c("Flooding", "Drought", "Pollution")),
         level    = factor(level, c("0", "1"), c("No", "Yes")))

welch <- df_stress %>%
  group_by(stressor) %>%
  summarise(test = list(t.test(bmm ~ level)), n_tot = n(), .groups = "drop") %>%
  rowwise() %>%
  mutate(t  = unname(test$statistic),
         df = unname(test$parameter),
         p  = test$p.value,
         r2 = t^2 / (t^2 + df),
         p_txt = if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p),
         label = sprintf("N = %d\n%s, R\u00b2 = %.2f", n_tot, p_txt, r2)) %>%
  ungroup()
print(select(welch, stressor, t, df, p, r2))


### 4  Figures 1-3 #############################################################

# --- Fig 1: biomass vs seeded proportion of mesic species ----------------------
df_aprop <- mutate(dat_bmm, aprop_pct = aprop * 100)
r2_txt   <- sprintf("R² = %.2f", summary(lm(bmm ~ aprop_pct, df_aprop))$r.squared)

y_r2 <- max(df_aprop$bmm) + 0.12 * diff(range(df_aprop$bmm))   # label above the data
p_fig1 <- ggplot(df_aprop, aes(aprop_pct, bmm)) +
  geom_point(alpha = 0.6, size = 1.5, colour = "#0e6251") +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black",
              linetype = "dashed", fill = "#ecf0f1", linewidth = 0.75) +
  annotate("text", x = 5, y = y_r2, label = r2_txt, hjust = 0, vjust = 1, size = 4.2) +
  expand_limits(y = y_r2) +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
  labs(x = "Proportion of mesic species (%)", y = "Aboveground biomass (g)") +
  theme_classic(base_size = 12) +
  theme(axis.line = element_line(linewidth = 0.5, colour = "black"),
        axis.text = element_text(colour = "black"))
save_plot(p_fig1, fig_files[["composition"]], height = 5)

# --- Fig 2: marginal stressor effects ------------------------------------------
fill_vals <- c("Flooding.No"  = "#aed6f1", "Flooding.Yes"  = "#2e86c1",
               "Drought.No"   = "#fcd8a2", "Drought.Yes"   = "#d35400",
               "Pollution.No" = "#dadaeb", "Pollution.Yes" = "#54278f")

p_fig2 <- ggplot(df_stress, aes(level, bmm,
                                fill  = interaction(stressor, level, sep = "."),
                                color = interaction(stressor, level, sep = "."))) +
  geom_violin(alpha = 0.5, colour = NA, trim = TRUE, scale = "width") +
  geom_point(position = position_jitter(width = 0.15), size = 1.2, alpha = 0.6,
             shape = 16, stroke = 0) +
  stat_summary(fun.data = "mean_se", geom = "errorbar", width = 0.2, colour = "black") +
  stat_summary(fun = "mean", geom = "point", size = 3, colour = "black") +
  geom_text(data = welch, aes(x = 1.5, y = max(df_stress$bmm) * 1.1, label = label),
            inherit.aes = FALSE, size = 3.5, lineheight = 0.9) +
  facet_grid(. ~ stressor) +
  scale_fill_manual(values = fill_vals, guide = "none") +
  scale_color_manual(values = fill_vals, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))) +
  labs(x = NULL, y = "Aboveground biomass (g)") +
  theme_classic(base_size = 12) +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
        axis.line = element_blank(), axis.text = element_text(colour = "black"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 12),
        aspect.ratio = 1.3)
save_plot(p_fig2, fig_files[["stressors"]], height = 4)

# --- Fig 3: three-way interaction with compact letter display ------------------
make_interaction_plot <- function(df, model, x_var, grp_var, facet_var,
                                  y_var = "bmm", y_lab = "Aboveground biomass (g)",
                                  x_labels, grp_labels, facet_labels,
                                  palette_fill = c("#DFC27D", "#92C5DE"),
                                  palette_line = c("#8C510A", "#2166AC"),
                                  letter_y_rel = 0.12) {

  df_plot <- df %>% mutate(
    x_lab     = factor(.data[[x_var]],     c("0", "1"), x_labels[c("0", "1")]),
    grp_lab   = factor(.data[[grp_var]],   c("0", "1"), grp_labels[c("0", "1")]),
    facet_lab = factor(.data[[facet_var]], c("0", "1"), facet_labels[c("0", "1")]))

  # full crossing (not "|"), so that letters are comparable across panels
  emm     <- emmeans(model, as.formula(paste0("~ ", x_var, "*", grp_var, "*", facet_var)))
  emm_cld <- multcomp::cld(emm, adjust = "sidak", Letters = letters)
  stopifnot(nrow(as.data.frame(emm_cld)) == 8)

  emms_df <- normalize_emm_cl(as.data.frame(emm_cld)) %>%
    mutate(x_lab     = factor(.data[[x_var]],     c("0", "1"), x_labels[c("0", "1")]),
           grp_lab   = factor(.data[[grp_var]],   c("0", "1"), grp_labels[c("0", "1")]),
           facet_lab = factor(.data[[facet_var]], c("0", "1"), facet_labels[c("0", "1")]),
           cld_label = gsub("\\s+", "", .group))

  y_rng <- range(df[[y_var]], na.rm = TRUE)
  y_pad <- diff(y_rng) * letter_y_rel
  emms_df$y_lab <- y_rng[2] + y_pad
  dodge_w <- 0.85

  ggplot(df_plot, aes(x_lab, .data[[y_var]], fill = grp_lab, color = grp_lab)) +
    geom_violin(position = position_dodge(dodge_w), alpha = 0.7, colour = NA,
                trim = TRUE, scale = "width") +
    geom_point(position = position_jitterdodge(0.15, dodge.width = dodge_w),
               size = 1.2, alpha = 0.7, shape = 16, stroke = 0, show.legend = FALSE) +
    stat_summary(fun.data = "mean_se", geom = "errorbar",
                 position = position_dodge(dodge_w), width = 0.2,
                 colour = "black", show.legend = FALSE) +
    stat_summary(fun = "mean", geom = "point", position = position_dodge(dodge_w),
                 size = 3.5, colour = "black", show.legend = FALSE) +
    geom_text(data = emms_df, aes(x_lab, y_lab, label = cld_label, group = grp_lab),
              position = position_dodge(dodge_w), vjust = 0, size = 4,
              fontface = "bold", colour = "black", inherit.aes = FALSE) +
    facet_wrap(~ facet_lab) +
    scale_fill_manual(values = palette_fill, name = NULL) +
    scale_color_manual(values = palette_line, guide = "none") +
    labs(x = NULL, y = y_lab) +
    expand_limits(y = emms_df$y_lab[1] + y_pad * 0.4) +
    theme_classic(base_size = 12) +
    theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
          axis.line = element_blank(), axis.text = element_text(colour = "black"),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = 12),
          legend.position = "bottom", legend.title = element_blank())
}

p_fig3 <- make_interaction_plot(dat_bmm, mod_treat, "drought", "flood", "poll",
                                x_labels = drought.labs, grp_labels = flood.labs,
                                facet_labels = poll.labs)
save_plot(p_fig3, fig_files[["interaction"]])

# --- Timeline of the treatments (editor comment 4; saved only if ----------
# --- include_timeline = TRUE) -------------------------------------------------
tl_periods <- tribble(
  ~treatment,  ~label,            ~start,       ~end,
  "Flooding",  "F1",              "2024-07-08", "2024-07-11",   # 72 h each
  "Flooding",  "F2",              "2024-07-22", "2024-07-25",
  "Flooding",  "F3",              "2024-08-05", "2024-08-08",
  "Flooding",  "F4",              "2024-08-19", "2024-08-22",
  "Flooding",  "F5",              "2024-09-02", "2024-09-05",
  "Drought",   "4 weeks",         "2024-08-01", "2024-08-29",   # period 1
  "Drought",   "recovery (96 h)", "2024-08-29", "2024-09-02",   # control irrigation
  "Drought",   "2 weeks",         "2024-09-02", "2024-09-16",   # period 2
  "Harvest",   "harvest",         "2024-09-16", "2024-09-20"
) %>%
  mutate(across(c(start, end), as.Date),
         phase = if_else(label == "recovery (96 h)", "recovery", "treatment"))

tl_events <- tribble(
  ~treatment,  ~label, ~date,
  "Pollution", "MP1",  "2024-08-15",    # 1.5 g microplastic mix
  "Pollution", "MP2",  "2024-08-29"     # 1.5 g, start of the recovery period
) %>%
  mutate(date = as.Date(date))

tl_lvl     <- c("Harvest", "Pollution", "Drought", "Flooding")   # bottom to top
tl_periods <- mutate(tl_periods, treatment = factor(treatment, tl_lvl))
tl_events  <- mutate(tl_events,  treatment = factor(treatment, tl_lvl))
tl_cols    <- c(Flooding = "#2166AC", Drought = "#8C510A",
                Pollution = "#54278f", Harvest = "grey40")

p_figS1 <- ggplot() +
  geom_rect(data = tl_periods,
            aes(xmin = start, xmax = end,
                ymin = as.numeric(treatment) - 0.28,
                ymax = as.numeric(treatment) + 0.28,
                fill = treatment, alpha = phase),
            colour = "grey20", linewidth = 0.3) +
  geom_point(data = tl_events, aes(date, as.numeric(treatment), colour = treatment),
             size = 3.5, shape = 18) +
  geom_text(data = tl_events, aes(date, as.numeric(treatment) + 0.42, label = label),
            size = 3) +
  geom_text(data = filter(tl_periods, treatment == "Flooding"),
            aes(start + (end - start) / 2, as.numeric(treatment) + 0.45, label = label),
            size = 3) +
  geom_text(data = filter(tl_periods, treatment == "Drought"),        # inside bars
            aes(start + (end - start) / 2, as.numeric(treatment),
                label = if_else(phase == "recovery", "96 h", label),
                colour = phase),
            size = 3) +
  scale_alpha_manual(values = c(treatment = 0.85, recovery = 0.18), guide = "none") +
  scale_fill_manual(values = tl_cols, guide = "none") +
  scale_colour_manual(values = c(tl_cols, treatment = "white", recovery = "black"),
                      guide = "none") +
  scale_y_continuous(breaks = seq_along(tl_lvl), labels = tl_lvl,
                     limits = c(0.4, length(tl_lvl) + 0.8)) +
  scale_x_date(date_breaks = "1 week", date_labels = "%d %b",
               expand = expansion(mult = 0.02)) +
  labs(x = "2024", y = NULL) +
  theme_classic(base_size = 10) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text = element_text(colour = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3))
if (include_timeline) save_plot(p_figS1, fig_files[["timeline"]], width = 7.5, height = 3.5)

cat("Treatment period:", as.numeric(as.Date("2024-09-16") - as.Date("2024-07-08")),
    "days (10 weeks); drought incl. recovery:",
    as.numeric(as.Date("2024-09-16") - as.Date("2024-08-01")), "days\n")


### 5  Specific leaf area (SLA, m2 kg-1) per phytometer species ################
# A pooled model with a species term is rank-deficient (S. minor has an empty
# treatment cell), so each species is analysed separately at the pot level.

sla_treat <- sla_s3 %>%
  filter(!is.na(sla), !is.na(species)) %>%
  mutate(sla     = as.numeric(sla),
         flood   = factor(flood,   c(0, 1), c("no flood", "flood")),
         drought = factor(drought, c(0, 1), c("no drought", "drought")),
         poll    = factor(poll,    c(0, 1), c("no pollution", "pollution")),
         species = factor(species),
         aprop   = recode_aprop(aprop),
         aprop_c = aprop - mean(aprop, na.rm = TRUE),
         pair_id = interaction(aprop, drought, flood, poll, drop = TRUE))

# S6 Table: observations per species and treatment combination
# (manuscript: n = 103, 28 and 33 for Lc, Sm and Tm)
s7_table <- sla_treat %>%
  count(species, drought, flood, poll) %>%
  pivot_wider(names_from = species, values_from = n, values_fill = 0)
print(s7_table)
print(summarise(s7_table, across(where(is.numeric), sum)))   # totals

# Full factorial model; reduced stepwise only if the design cannot support it
fit_sla <- function(sp) {
  d <- droplevels(filter(sla_treat, species == sp))
  m <- lm(sla ~ aprop_c + drought * flood * poll, data = d)
  if (any(is.na(coef(m)))) m <- lm(sla ~ aprop_c + (drought + flood + poll)^2, data = d)
  if (any(is.na(coef(m)))) m <- lm(sla ~ aprop_c + drought + flood + poll, data = d)
  cat("\n--- SLA:", sp, "n =", nrow(d), "---\n"); print(formula(m))
  print(car::Anova(m, type = "III"))
  invisible(m)
}
mod_sla_Lc <- fit_sla("Lc")   # Lotus corniculatus,       n = 103
mod_sla_Sm <- fit_sla("Sm")   # Sanguisorba minor,        n = 28, two-way model
mod_sla_Tm <- fit_sla("Tm")   # Tetragonolobus maritimus, n = 33

# Residual diagnostics per species model. The Methods state that SLA met the
# assumptions on the untransformed scale; check these p-values (all > 0.05)
# before submission and report them in the response letter.
sla_diag <- function(m, sp) {
  r <- simulateResiduals(m)
  plot(r, title = paste("DHARMa residuals, SLA:", sp_labs_short[[sp]]))
  tibble(species      = sp,
         n            = nobs(m),
         dispersion_p = testDispersion(r, plot = FALSE)$p.value,
         uniformity_p = testUniformity(r, plot = FALSE)$p.value,
         outliers_p   = testOutliers(r, plot = FALSE)$p.value)
}
sp_labs_short <- c(Lc = "L. corniculatus", Sm = "S. minor", Tm = "T. maritimus")
sla_dharma <- bind_rows(sla_diag(mod_sla_Lc, "Lc"),
                        sla_diag(mod_sla_Sm, "Sm"),
                        sla_diag(mod_sla_Tm, "Tm"))
print(sla_dharma)

# Pot-level analysis check: a pair-level random intercept (two pots per
# mixture x treatment). A variance of zero / singular fit = no clustering.
d_lc <- filter(sla_treat, species == "Lc")
m_lc_re <- lmer(sla ~ aprop_c + drought * flood * poll + (1 | pair_id), data = d_lc)
print(VarCorr(m_lc_re))
cat("Singular fit:", isSingular(m_lc_re), "\n")

# Effect directions reported in the text
print(emmeans(mod_sla_Lc, pairwise ~ flood))
print(emmeans(mod_sla_Lc, pairwise ~ poll))
print(emmeans(mod_sla_Lc, pairwise ~ drought | flood))
print(emmeans(mod_sla_Lc, pairwise ~ drought | poll))
print(emmeans(mod_sla_Lc, ~ drought * poll | flood))   # cell means in the Discussion
print(emmeans(mod_sla_Sm, pairwise ~ flood))
print(emmeans(mod_sla_Tm, pairwise ~ poll))
cat("T. maritimus, slope of SLA on aprop_c:", round(coef(mod_sla_Tm)[["aprop_c"]], 2), "\n")

# Shared panel for Fig. 4-7: violins, raw values, mean +- SE, with
# explicit x positions (no position_dodge), so that a missing flood group is
# shown as a gap and means always sit on their violin.
violin_panel <- function(d, yvar, ylab, title, title_face = "bold") {
  d <- d %>%
    filter(!is.na(.data[[yvar]])) %>%
    mutate(x = as.numeric(drought) + ifelse(flood == "flood", 0.17, -0.17))
  s <- d %>%
    group_by(poll, drought, flood, x) %>%
    summarise(m = mean(.data[[yvar]]), se = sd(.data[[yvar]]) / sqrt(n()),
              .groups = "drop")
  rng <- range(d[[yvar]])
  ggplot(d, aes(x, .data[[yvar]])) +
    geom_violin(aes(group = interaction(drought, flood), fill = flood),
                alpha = 0.7, colour = NA, trim = TRUE, scale = "width", width = 0.3) +
    geom_point(aes(colour = flood), position = position_jitter(width = 0.04, height = 0),
               size = 1.2, alpha = 0.7, shape = 16, stroke = 0, show.legend = FALSE) +
    geom_errorbar(data = filter(s, !is.na(se)), aes(x = x, ymin = m - se, ymax = m + se),
                  inherit.aes = FALSE, width = 0.08, colour = "black") +
    geom_point(data = s, aes(x = x, y = m), inherit.aes = FALSE, size = 3, colour = "black") +
    facet_wrap(~ poll, ncol = 2, drop = FALSE) +
    scale_x_continuous(breaks = 1:2, labels = levels(d$drought), limits = c(0.55, 2.45)) +
    coord_cartesian(ylim = rng + c(-0.1, 0.1) * diff(rng)) +
    scale_fill_manual(values = c("no flood" = "#DFC27D", "flood" = "#92C5DE"),
                      labels = c("no flooding", "flooding"), name = NULL, drop = FALSE) +
    scale_colour_manual(values = c("no flood" = "#8C510A", "flood" = "#2166AC"),
                        guide = "none") +
    labs(x = NULL, y = ylab, title = title) +
    theme_classic(base_size = 11) +
    theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
          axis.line = element_blank(), axis.text = element_text(colour = "black"),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = 11),
          legend.position = "bottom",
          plot.title = element_text(face = title_face, size = 11))
}

# Fig. 4-6: one figure per species, species name as heading;
# left = no pollution, right = pollution
sp_labs <- c(Lc = "Lotus corniculatus", Sm = "Sanguisorba minor",
             Tm = "Tetragonolobus maritimus")
sp_fig  <- c(Lc = fig_files[["sla_Lc"]], Sm = fig_files[["sla_Sm"]], Tm = fig_files[["sla_Tm"]])
plot_sla_species <- function(dat, sp)
  violin_panel(filter(dat, species == sp), "sla",
               expression("SLA (m"^2*" kg"^-1*")"), sp_labs[[sp]], "bold.italic")

p_sla <- lapply(names(sp_labs), function(sp) plot_sla_species(sla_treat, sp))
names(p_sla) <- names(sp_labs)
for (sp in names(sp_labs)) save_plot(p_sla[[sp]], sp_fig[[sp]], width = 6.5, height = 3.6)


### 6  Functional group composition (Table 1) ##################################

grp_shares <- dat_grp %>%
  mutate(total_bm = forbs + grass + legumes) %>%
  filter(total_bm > 0) %>%
  transmute(potid, flood, drought, poll,
            Legumes = 100 * legumes / total_bm,
            Grasses = 100 * grass   / total_bm,
            Forbs   = 100 * forbs   / total_bm)

# Grand mean +- SE across pots (reported in the Results)
grp_shares %>%
  pivot_longer(c(Legumes, Grasses, Forbs), names_to = "group", values_to = "share") %>%
  group_by(group) %>%
  summarise(mean = mean(share), se = sd(share) / sqrt(n()), n_pots = n()) %>%
  print()

# Treatment means (Table 1)
s6_table <- grp_shares %>%
  group_by(poll, flood, drought) %>%
  summarise(across(c(Legumes, Grasses, Forbs), ~ round(mean(.x), 1)),
            n_pots = n(), .groups = "drop") %>%
  mutate(poll    = poll.labs[as.character(poll)],
         flood   = flood.labs[as.character(flood)],
         drought = drought.labs[as.character(drought)])
print(s6_table)


### 7  Session info ############################################################

writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
sessionInfo()
submission_status()


### 8  Root traits (NEW IN THE REVISION) #######################################


roots_dir <- file.path("DataRoots", "Raw")
if (!dir.exists(roots_dir))
  stop("Section 8 (root traits) skipped: ./DataRoots/Raw not found. ",
       "All results of sections 1-7 have been written to ./output.",
       call. = FALSE)

scan_file     <- "TUMmesa2_roots_scans_thiele_JG_LG.TXT"   # WinRHIZO export, all pots
weight_file   <- "TUM_Mesa02_Roots_Weights.xlsx"
meta_file     <- "TUM_Mesa02_Roots_Meta.xlsx"
multi_scan    <- "latest"      # pots scanned twice: "latest" (re-scan) or "sum"
                               # (sample split over several images)
roots_final   <- NA          # NA = automatic: final once all 112 pots have root
                             # data; TRUE/FALSE overrides (e.g. if a sample is lost)
outlier_ids   <- c(73, 38)    # suspected soil residue (RTD > 1 g cm-3)
drop_outliers <- FALSE        # set TRUE once confirmed against the lab sheets
force_log     <- c(root_conc = TRUE, SRL = FALSE, diam_mm = FALSE)  # as in the
                              # Methods (root mass log). NA = DHARMa decides

root_traits <- c(root_conc = "Root mass (mg g-1 soil)",
                 SRL       = "Specific root length (m g-1)",
                 diam_mm   = "Mean root diameter (mm)")


### 8.1 Import, traits and consistency with the biomass data ###################

# WinRHIZO export: one header line, one tab-separated row per analysed image.
# A few rows carry one extra (empty) field after the device information, which
# shifts all later columns by one. The shift is detected from the calibration
# field, which always starts with the image type (e.g. "Grey Intr cm 0.006350").
read_winrhizo <- function(path) {
  lns  <- readLines(path, encoding = "latin1", warn = FALSE)
  lns  <- lns[nzchar(trimws(lns))]
  hdr  <- strsplit(lns[1], "\t", fixed = TRUE)[[1]]
  rows <- strsplit(lns[-1], "\t", fixed = TRUE)
  i_px  <- match("ImgType CalibMeth TPU Units PxSizeH PxSizeV [CalFile]", hdr)
  i_cls <- grep("^(0|[0-9.]+)<\\.L\\.<=|^\\.L\\.>", hdr)       # 10 diameter classes
  need  <- c("Length(cm)", "SurfArea(cm2)", "AvgDiam(mm)", "NumberOfClasses")
  stopifnot(!is.na(i_px), all(need %in% hdr), length(i_cls) == 10)
  bind_rows(lapply(rows, function(f) {
    off <- grep("^(Grey|Colou?r|BW) ", f)[1] - i_px
    if (is.na(off) || off < 0)
      stop("Unreadable WinRHIZO row: ", paste(f[1:3], collapse = " | "), call. = FALSE)
    g <- function(i) f[i + off]
    tibble(potid    = readr::parse_number(f[1]),
           operator = f[2],
           analysed = as.POSIXct(f[3], format = "%d/%m/%Y %H:%M:%S", tz = "UTC"),
           px_cm    = as.numeric(strsplit(trimws(g(i_px)), " +")[[1]][4]),
           n_class  = as.numeric(g(match("NumberOfClasses", hdr))),
           L_cm     = as.numeric(g(match("Length(cm)", hdr))),
           SA_cm2   = as.numeric(g(match("SurfArea(cm2)", hdr))),
           D_mm     = as.numeric(g(match("AvgDiam(mm)", hdr))),
           L_fine   = sum(as.numeric(g(i_cls[1:2]))),           # < 1 mm
           L_tot    = sum(as.numeric(g(i_cls))))
  }))
}
scans_raw <- read_winrhizo(file.path(roots_dir, scan_file))
stopifnot(!any(is.na(scans_raw$potid)), !any(is.na(scans_raw$L_cm)),
          all(scans_raw$n_class == 10))
px <- unique(round(scans_raw$px_cm, 6))
if (length(px) != 1)
  stop("Scans differ in resolution (pixel sizes ", paste(px, collapse = ", "), " cm).",
       call. = FALSE)
cat("Scans:", nrow(scans_raw), "rows for", n_distinct(scans_raw$potid), "pots, all at",
    round(2.54 / px), "dpi\n")

# Pots analysed more than once
dup_pots <- scans_raw %>% count(potid) %>% filter(n > 1) %>% pull(potid)
if (length(dup_pots) > 0)
  message("Pots analysed more than once (", multi_scan, " used): ",
          paste(dup_pots, collapse = ", "))
scans <- if (multi_scan == "sum") {
  scans_raw %>%
    group_by(potid) %>%
    summarise(n_images = n(), operator = first(operator),
              across(c(L_cm, SA_cm2, L_fine, L_tot), sum), .groups = "drop")
} else {
  scans_raw %>%
    group_by(potid) %>%
    slice_max(analysed, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(n_images = 1L)
}
scans <- mutate(scans, diam_mm = SA_cm2 / (pi * L_cm) * 10)   # D = SA / (pi * L)

wt_raw   <- read_excel(file.path(roots_dir, weight_file))
meta_raw <- read_excel(file.path(roots_dir, meta_file))

# Washing dates are stored partly as text (dd.mm.yy) and partly as Excel dates,
# which read_excel returns as serial numbers (e.g. "46302" = 2026-10-07).
parse_wash_date <- function(x) {
  x   <- trimws(as.character(x))
  out <- as.Date(x, format = "%d.%m.%y")
  iso <- is.na(out) & grepl("^\\d{4}-\\d{2}-\\d{2}", x)
  out[iso] <- as.Date(substr(x[iso], 1, 10))
  ser <- is.na(out) & grepl("^\\d+(\\.\\d+)?$", x)
  out[ser] <- as.Date(as.numeric(x[ser]), origin = "1899-12-30")
  out
}

wt <- wt_raw %>%                            # object is wt: weights is base R
  transmute(potid      = as.numeric(`Plot ID`),
            washer     = as.character(Who),
            wash_date  = parse_wash_date(Date),
            sub_g      = as.numeric(`Subsample (g)`),          # SOIL mass
            dry_root_g = as.numeric(`Dried Subsample (g)`))    # root mass from it

comm_to_aprop <- c(`1` = 0.10, `2` = 0.25, `3` = 0.35, `4` = 0.50,
                   `5` = 0.65, `6` = 0.75, `7` = 0.90)        # seeds sown

meta <- meta_raw %>%
  transmute(potid     = as.numeric(plot_ID),
            # The metadata keep the year-1 column names (S1 Table): year-1
            # 'poll' (biocides, heavy metals) became the year-2 drought
            # treatment, year-1 'heat' the year-2 microplastic pollution.
            # drought must be created before poll is overwritten.
            drought   = factor(poll,  c(0, 1)),
            flood     = factor(flood, c(0, 1)),
            poll      = factor(heat,  c(0, 1)),
            community = factor(community),
            aprop     = unname(comm_to_aprop[as.character(community)]))

stopifnot(!anyDuplicated(wt$potid), !anyDuplicated(meta$potid),
          !any(is.na(wt$wash_date)))

# The root metadata must code the treatments exactly as the biomass data do.
# A mismatch would mean that the year-1 -> year-2 mapping above is wrong.
trt_bm <- dat_grp %>%
  transmute(potid   = as.numeric(potid),
            drought_bm = factor(drought, c(0, 1)), flood_bm = factor(flood, c(0, 1)),
            poll_bm    = factor(poll,    c(0, 1)), aprop_bm = aprop)
trt_mismatch <- meta %>%
  inner_join(trt_bm, by = "potid") %>%
  filter(drought != drought_bm | flood != flood_bm | poll != poll_bm |
           abs(aprop - aprop_bm) > 1e-6)
if (nrow(trt_mismatch) > 0) {
  print(as.data.frame(trt_mismatch))
  stop("Treatment coding of the root metadata differs from the biomass data ",
       "(see table above). Check the year-1 -> year-2 mapping of the columns.",
       call. = FALSE)
}
cat("Treatment coding of root metadata matches the biomass data for",
    nrow(inner_join(meta, trt_bm, by = "potid")), "pots.\n")

root_dat <- scans %>%
  inner_join(wt,   by = "potid") %>%
  inner_join(meta, by = "potid") %>%
  mutate(root_conc = dry_root_g / sub_g * 1000,            # mg roots per g soil
         SRL       = (L_cm / 100) / dry_root_g,            # m g-1
         fine_frac = L_fine / L_tot)                       # share of length < 1 mm


### 8.2 Design completeness (S7 Table) ##########################################

cells <- expand_grid(drought = factor(0:1), flood = factor(0:1), poll = factor(0:1)) %>%
  left_join(count(root_dat, drought, flood, poll, name = "n_pots"),
            by = c("drought", "flood", "poll")) %>%
  mutate(n_pots = replace_na(n_pots, 0L))
three_way_ok <- all(cells$n_pots > 0)
if (is.na(roots_final)) roots_final <- three_way_ok && nrow(root_dat) == 112
cat("Root figures and tables upload-ready (./", submission_dir, "): ", roots_final, "\n", sep = "")

cat("\nPots with root data:", nrow(root_dat), "of", nrow(meta),
    "| processed", format(min(root_dat$wash_date)), "to", format(max(root_dat$wash_date)), "\n")
if (!three_way_ok)
  message(">>> Missing pots: ", paste(sort(setdiff(meta$potid, root_dat$potid)), collapse = ", "),
          "\n>>> Not every treatment combination has root data: the drought x pollution",
          " and three-way terms cannot be estimated (reduced model).")


### 8.3 Quality control #########################################################

# WinRHIZO consistency: its own mean diameter must equal SA / (pi * L) in every
# row; a deviation would mean that columns were read from the wrong position.
d_check <- with(scans_raw, SA_cm2 / (pi * D_mm / 10 * L_cm))
stopifnot(all(abs(d_check - 1) < 0.02))

cat("\nFlagged pots (suspected soil residue):\n")
print(as.data.frame(filter(root_dat, potid %in% outlier_ids | root_conc > 6) %>%
        select(potid, washer, wash_date, dry_root_g, root_conc, SRL)))
root_dat_all <- root_dat
if (drop_outliers) root_dat <- filter(root_dat, !potid %in% outlier_ids)

# Association of the processing batch (washer) with each stressor
cramer <- function(a, b) {
  tab <- table(a, b)
  as.numeric(sqrt(suppressWarnings(chisq.test(tab, correct = FALSE)$statistic) /
                    (sum(tab) * (min(dim(tab)) - 1))))
}
cramers_v <- sapply(c(flood = "flood", drought = "drought", poll = "poll"),
                    function(v) cramer(root_dat$washer, root_dat[[v]]))
cramers_txt <- paste(names(cramers_v), sprintf("%.2f", cramers_v), sep = " = ", collapse = ", ")
cat("\nWasher x treatment, Cramer's V:", cramers_txt, "\n")
print(with(root_dat, table(washer, flood)))
print(with(root_dat, table(washer, drought)))
print(with(root_dat, table(washer, poll)))

s8_table <- root_dat %>%
  count(drought, flood, poll, washer) %>%
  pivot_wider(names_from = washer, values_from = n, values_fill = 0,
              names_prefix = "washer_") %>%
  right_join(cells, by = c("drought", "flood", "poll")) %>%
  mutate(across(starts_with("washer_"), ~ replace_na(.x, 0L)),
         poll = poll.labs[as.character(poll)], flood = flood.labs[as.character(flood)],
         drought = drought.labs[as.character(drought)]) %>%
  relocate(poll, flood, drought, n_pots)
print(s8_table)

# Processing batches in the order processed
batch_lab <- root_dat %>%
  group_by(washer) %>%
  summarise(from = min(wash_date), to = max(wash_date), .groups = "drop") %>%
  arrange(from) %>%
  mutate(label = sprintf("Batch %d (%s\u2013%s)", row_number(),
                         format(from, "%m/%Y"), format(to, "%m/%Y")))


### 8.4 Experimental unit: pair means (as for aboveground biomass) ##############

make_pairs <- function(d) d %>%
  group_by(aprop, drought, flood, poll) %>%
  summarise(n_pots = n(), across(c(root_conc, SRL, diam_mm, fine_frac), mean),
            .groups = "drop") %>%
  mutate(aprop_c = aprop - mean(aprop))
root_pair <- make_pairs(root_dat)
cat("\nPair means:", nrow(root_pair), "(", sum(root_pair$n_pots == 1),
    "of them based on a single pot)\n")


### 8.5 Models, transformation and diagnostics (S8 Table) #######################

root_rhs <- if (three_way_ok) "aprop_c + flood * drought * poll" else
                              "aprop_c + flood * drought + flood * poll"
cat("\nRoot model: response ~", root_rhs, "\n")

dharma_p <- function(m) {
  r <- simulateResiduals(m)
  c(dispersion = testDispersion(r, plot = FALSE)$p.value,
    uniformity = testUniformity(r, plot = FALSE)$p.value,
    outliers   = testOutliers(r,   plot = FALSE)$p.value)
}
lhs_of  <- function(tr, log_t) if (log_t) paste0("log(", tr, ")") else tr
fit_lm  <- function(tr, log_t, data, extra = NULL)
  lm(as.formula(paste(lhs_of(tr, log_t), "~", paste(c(extra, root_rhs), collapse = " + "))),
     data = data)
anova_tab <- function(m) {
  a <- car::Anova(m, type = "III")
  tibble(term = rownames(a), F = a[, "F value"], df1 = a[, "Df"],
         df2 = a["Residuals", "Df"], p = a[, "Pr(>F)"]) %>%
    filter(!term %in% c("(Intercept)", "Residuals"))
}
fmt_F <- function(F, df1, df2, p)
  sprintf("F%d,%d = %.2f, p %s", as.integer(df1), as.integer(df2), F,
          ifelse(p < 0.001, "< 0.001", paste("=", formatC(p, 3, format = "f"))))

root_fit <- list(); root_log <- c()
for (tr in names(root_traits)) {
  m_raw <- fit_lm(tr, FALSE, root_pair); p_raw <- dharma_p(m_raw)
  use_log <- if (is.na(force_log[[tr]])) any(p_raw < 0.05) else force_log[[tr]]
  m <- if (use_log) fit_lm(tr, TRUE, root_pair) else m_raw
  root_fit[[tr]] <- list(model = m, dharma = if (use_log) dharma_p(m) else p_raw)
  root_log[tr] <- use_log
  plot(simulateResiduals(m))
  cat("\n===", tr, if (use_log) "(log)" else "(untransformed)", "===\n")
  print(car::Anova(m, type = "III"))
  print(round(root_fit[[tr]]$dharma, 3))
}

s9_table <- imap_dfr(root_fit, function(f, tr) anova_tab(f$model) %>%
  mutate(trait = tr, transformation = if (root_log[[tr]]) "log" else "none",
         n_pairs = nobs(f$model),
         dharma_dispersion_p = f$dharma[["dispersion"]],
         dharma_uniformity_p = f$dharma[["uniformity"]],
         dharma_outliers_p   = f$dharma[["outliers"]],
         text = fmt_F(F, df1, df2, p), .before = 1))
print(as.data.frame(select(s9_table, trait, term, text, transformation)))


### 8.6 Simple effects (only where both compared cells contain data) ############

has_data <- cells %>% filter(n_pots > 0) %>% select(drought, flood, poll)
simple_effects <- function(tr, by_factor) {
  others <- setdiff(c("drought", "flood", "poll"), by_factor)
  emm <- emmeans(root_fit[[tr]]$model, as.formula(paste("pairwise ~", by_factor, "|",
                 paste(others, collapse = " * "))), type = "response")
  ok <- has_data %>% count(across(all_of(others))) %>% filter(n == 2) %>% select(-n)
  out <- as.data.frame(emm$contrasts) %>% semi_join(ok, by = others)
  mutate(out, trait = tr, factor = by_factor, .before = 1)
}
root_contrasts <- bind_rows(lapply(names(root_traits), function(tr)
  bind_rows(simple_effects(tr, "flood"), simple_effects(tr, "drought"),
            simple_effects(tr, "poll"))))
print(root_contrasts)
# Note: with a reduced model emmeans would also predict empty cells from the
# additive terms; those contrasts are removed above and must not be reported.


### 8.7 Sensitivity: washer (pot level) and outliers (S8 Table) #################

pot_c <- mutate(root_dat, aprop_c = aprop - mean(aprop))
# One 0/1 covariate per processing batch (the first batch is the reference).
# A batch that coincides completely with a treatment combination is aliased
# with the treatment terms: it cannot be separated from them and is left out.
batch_cols <- paste0("batch_", batch_lab$washer[-1])
for (b in batch_lab$washer[-1]) pot_c[[paste0("batch_", b)]] <- as.numeric(pot_c$washer == b)
# (checked by regressing each batch on the treatment terms: residuals of zero
# mean the batch is fully explained by them)
batch_est <- character(0)
for (b in batch_cols) {
  r <- residuals(lm(reformulate(c(root_rhs, batch_est), b), data = pot_c))
  if (sum(r^2) > 1e-8 * sum((pot_c[[b]] - mean(pot_c[[b]]))^2)) batch_est <- c(batch_est, b)
}
batch_alias <- setdiff(batch_cols, batch_est)
batch_note  <- if (length(batch_alias) == 0) "all batches separable from the treatments" else
  paste0("not separable from the treatments (completely confounded): ",
         paste(sub("^batch_", "", batch_alias), collapse = ", "))
cat("\nProcessing batches in the sensitivity model:",
    if (length(batch_est)) paste(sub("^batch_", "", batch_est), collapse = ", ") else "none",
    "|", batch_note, "\n")

sens_washer <- imap_dfr(root_traits, function(lab, tr) {
  a0 <- anova_tab(fit_lm(tr, root_log[[tr]], pot_c))
  a1 <- if (length(batch_est) == 0) mutate(a0, p = NA_real_) else
    tryCatch(anova_tab(fit_lm(tr, root_log[[tr]], pot_c, extra = batch_est)),
             error = function(e) { message("batch model for ", tr, ": ", conditionMessage(e))
                                   mutate(a0, p = NA_real_) })
  left_join(select(a0, term, p_pot = p),
            select(filter(a1, !startsWith(term, "batch_")), term, p_pot_washer = p),
            by = "term") %>%
    mutate(trait = tr, .before = 1)
})
pair_all <- make_pairs(root_dat_all); pair_wo <- make_pairs(filter(root_dat_all, !potid %in% outlier_ids))
sens_outl <- imap_dfr(root_traits, function(lab, tr) {
  left_join(select(anova_tab(fit_lm(tr, root_log[[tr]], pair_all)), term, p_with_outliers = p),
            select(anova_tab(fit_lm(tr, root_log[[tr]], pair_wo)),  term, p_without_outliers = p),
            by = "term") %>% mutate(trait = tr, .before = 1)
})
s10_table <- left_join(sens_washer, sens_outl, by = c("trait", "term"))
print(as.data.frame(mutate(s10_table, across(where(is.numeric), ~ signif(.x, 3)))))
# Interpretation rule: a stressor term is reported as a treatment effect only if
# it remains significant with the batch covariates (p_pot_washer < 0.05).


### 8.8 Above- vs belowground (exploratory) #####################################

ab <- root_pair %>%
  mutate(key = round(aprop, 2)) %>%
  inner_join(mutate(dat_bmm, key = round(aprop, 2)) %>% select(key, drought, flood, poll, bmm),
             by = c("key", "drought", "flood", "poll"))
cat("\nRoot mass vs aboveground biomass (pair means, n =", nrow(ab), "):\n")
print(cor.test(ab$root_conc, ab$bmm))


### 8.9 Figures: Fig 7 (SRL), root diameter and root traits vs composition #####

plot_root_trait <- function(tr, ylab, title)
  violin_panel(root_pair %>%
                 mutate(drought = factor(drought, c("0", "1"), drought.labs[c("0", "1")]),
                        flood   = factor(flood,   c("0", "1"), c("no flood", "flood")),
                        poll    = factor(poll,    c("0", "1"), poll.labs[c("0", "1")])),
               tr, ylab, title)
# One figure per trait, trait name as heading (as Fig 4-6 for SLA)
# Root mass has no figure of its own (shown as panel A of the composition figure)
root_figs <- setNames(list(
  plot_root_trait("SRL", expression("SRL (m g"^-1*")"), "Specific root length"),
  plot_root_trait("diam_mm", "Mean root diameter (mm)", "Mean root diameter")),
  fig_files[c("srl", "root_diameter")])
for (f in names(root_figs))
  save_plot(root_figs[[f]], f, width = 6.5, height = 3.6, final = roots_final)

mk_aprop_panel <- function(yvar, ylab) {    # mirrors Fig. 1 below ground
  r2 <- summary(lm(reformulate("aprop", yvar), root_pair))$r.squared
  y_r2 <- max(root_pair[[yvar]]) + 0.15 * diff(range(root_pair[[yvar]]))  # above data
  ggplot(root_pair, aes(aprop * 100, .data[[yvar]])) +
    geom_point(alpha = 0.6, size = 1.5, colour = "#0e6251") +
    geom_smooth(method = "lm", formula = y ~ x, colour = "black", linetype = "dashed",
                fill = "#ecf0f1", linewidth = 0.75) +
    annotate("text", x = 5, y = y_r2, label = sprintf("R² = %.2f", r2),
             hjust = 0, vjust = 1, size = 3.5) +
    expand_limits(y = y_r2) +
    scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
    labs(x = "Proportion of mesic species (%)", y = ylab) +
    theme_classic(base_size = 10) +
    theme(axis.line = element_line(linewidth = 0.5, colour = "black"),
          axis.text = element_text(colour = "black"))
}
p_figS2 <- (mk_aprop_panel("root_conc", expression("Root mass (mg g"^-1*" soil)")) |
            mk_aprop_panel("SRL", expression("SRL (m g"^-1*")")) |
            mk_aprop_panel("diam_mm", "Mean diameter (mm)")) +
  plot_layout(axis_titles = "collect") +          # one shared x-axis title
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(size = 12, face = "bold"))
save_plot(p_figS2, fig_files[["roots_composition"]], width = 7.5, height = 3, final = roots_final)


### 8.10 Numbers for the manuscript #############################################


root_means <- root_pair %>%
  group_by(poll, flood, drought) %>%
  summarise(n_pairs = n(), across(c(root_conc, SRL, diam_mm),
            list(mean = mean, se = ~ sd(.x) / sqrt(length(.x)))), .groups = "drop") %>%
  mutate(poll = poll.labs[as.character(poll)], flood = flood.labs[as.character(flood)],
         drought = drought.labs[as.character(drought)])
print(as.data.frame(root_means))

sink(file.path(output_dir, "root_results_for_text.txt"))
cat("ROOT RESULTS FOR THE MANUSCRIPT (", format(Sys.Date()), ")\n\n", sep = "")
cat("Pots with root data:", nrow(root_dat_all), "of", nrow(meta),
    "| pair means:", nrow(root_pair), "| model:", root_rhs, "\n")
cat("Outliers excluded:", drop_outliers, "| washer x treatment, Cramer's V:",
    cramers_txt, "\n")
cat("Batches:", paste(batch_lab$label, "=", batch_lab$washer, collapse = "; "), "\n")
cat("Batch sensitivity:", batch_note, "\n")
cat("Scans: all at ", round(2.54 / px), " dpi; analysed more than once (", multi_scan,
    " used): ", if (length(dup_pots)) paste(dup_pots, collapse = ", ") else "none", "\n", sep = "")
cat("Fine roots (< 1 mm):", sprintf("%.1f-%.1f%%", 100 * min(root_dat$fine_frac),
    100 * max(root_dat$fine_frac)), "of total root length\n\n")
for (tr in names(root_traits)) {
  cat(root_traits[[tr]], "(", if (root_log[[tr]]) "log" else "untransformed", ")\n")
  s <- filter(s9_table, trait == tr)
  for (i in seq_len(nrow(s))) cat("  ", s$term[i], ":", s$text[i], "\n")
  w <- filter(s10_table, trait == tr, term %in% c("flood", "drought", "poll"))
  for (i in seq_len(nrow(w)))
    cat("  ", w$term[i], "with batch covariates (pot level): p =",
        signif(w$p_pot_washer[i], 3), "\n")
  cat("\n")
}
cat("Root mass vs aboveground biomass: r =", round(cor(ab$root_conc, ab$bmm), 2),
    ", p =", signif(cor.test(ab$root_conc, ab$bmm)$p.value, 3), ", n =", nrow(ab), "\n")
sink()
cat("\nAll root numbers for the text: output/root_results_for_text.txt\n")
submission_status()


################################################################################
### END
################################################################################
