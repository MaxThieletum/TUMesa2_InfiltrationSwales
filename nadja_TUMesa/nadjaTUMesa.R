library(here)
library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(janitor)
library(lme4)      
library(emmeans)   

install.packages("lme4")

# Laden
library(lme4)

biomass_file  <- "C:/R/nadja_TUMesa/TUMmesa2_ShootBiomass_final.xlsx"
leafarea_file <- "C:/R/nadja_TUMesa/TUMmesa2_LeafArea_Biomass_Treatments2.xlsx"


df_biomass <- read_excel(biomass_file, sheet = 4) %>% 
  clean_names()    
df_leaf    <- read_excel(leafarea_file, sheet = 1) %>% 
  clean_names()

glimpse(df_biomass)
glimpse(df_leaf)

# -------------------------------------------------------------------
# 1 Biomasse
# -------------------------------------------------------------------
df_biomass <- df_biomass %>%
  mutate(bm = as.numeric(gsub(",", ".", bm)))

bm_summary <- df_biomass %>%
  summarise(
    n     = sum(!is.na(bm)),
    mean  = mean(bm, na.rm = TRUE),
    min   = min(bm, na.rm = TRUE),
    max   = max(bm, na.rm = TRUE)
  )
print(bm_summary)

# -------------------------------------------------------------------
# 2 Visualisierungen 
# -------------------------------------------------------------------
# Histogramm
ggplot(df_biomass, aes(x = bm)) +
  geom_histogram(bins = 30, alpha = 0.7, color = "black") +
  ggtitle("Verteilung der Biomasse (bm)") +
  xlab("bm") + theme_minimal()

# Boxplot
ggplot(df_biomass, aes(y = bm)) +
  geom_boxplot(fill = "#66c2a5", alpha = 0.8) +
  ggtitle("Boxplot der Biomasse (bm)") +
  ylab("bm") + theme_minimal()

# -------------------------------------------------------------------
# 3 Bm per pot
# -------------------------------------------------------------------
bm_by_pot <- df_biomass %>%
  group_by(pot_id) %>%
  summarise(
    mean_bm   = mean(bm,   na.rm = TRUE),
    median_bm = median(bm, na.rm = TRUE),
    n_obs     = sum(!is.na(bm)),
    .groups   = "drop"
  )

treatments <- df_biomass %>%
  select(pot_id, flood, drought, poll) %>%
  distinct()

# Merge
df_trt_bm <- bm_by_pot %>%
  left_join(treatments, by = "pot_id")

# Treatments in Faktoren 
df_trt_bm <- df_trt_bm %>%
  mutate(
    flood   = factor(flood,   levels = c(0,1), labels = c("no_flood",   "flood")),
    drought = factor(drought, levels = c(0,1), labels = c("no_drought", "drought")),
    poll    = factor(poll,    levels = c(0,1), labels = c("no_poll",    "poll"))
  )

head(df_trt_bm)

# -------------------------------------------------------------------
# 4 Treatment-Effekte
# -------------------------------------------------------------------
# Einzelne Treatments
ggplot(df_trt_bm, aes(x = flood, y = mean_bm, fill = flood)) +
  geom_boxplot() +
  ggtitle("Mean bm nach Flood") +
  theme_minimal() +
  guides(fill = "none")

ggplot(df_trt_bm, aes(x = drought, y = mean_bm, fill = drought)) +
  geom_boxplot() +
  ggtitle("Mean bm nach Drought") +
  theme_minimal() +
  guides(fill = "none")

ggplot(df_trt_bm, aes(x = poll, y = mean_bm, fill = poll)) +
  geom_boxplot() +
  ggtitle("Mean bm nach Pollution") +
  theme_minimal() +
  guides(fill = "none")

df_trt_bm <- df_trt_bm %>%
  mutate(
    treatment_combo = case_when(
      flood == "no_flood" & drought == "no_drought" & poll == "no_poll" ~ "none",
      TRUE ~ paste0(
        ifelse(flood   == "flood",   "F", ""),
        ifelse(drought == "drought", "D", ""),
        ifelse(poll    == "poll",    "P", "")
      )
    ),
    treatment_combo = factor(
      treatment_combo,
      levels = c("none", "F", "D", "P", "FD", "FP", "DP", "FDP")
    )
  )

# -------------------------------------------------------------------
# 5 lineare Modelle
# -------------------------------------------------------------------
df_trt_bm <- df_trt_bm %>%
  left_join(
    df_biomass %>% select(pot_id, com),
    by = "pot_id"
  ) %>%
  rename(community = com)

# Community als Faktor
df_trt_bm <- df_trt_bm %>%
  mutate(community = factor(community))

print(head(df_trt_bm))
df_trt_bm <- df_trt_bm %>% mutate(community = factor(community))


# Drought-Effekt je Community
ggplot(df_trt_bm, aes(x = drought, y = mean_bm, fill = drought)) +
  geom_boxplot() +
  facet_wrap(~ community) +
  ggtitle("Mean bm nach Drought, nach Community") +
  theme_minimal() +
  guides(fill = "none")


# Additives Modell ohne Community (für ANOVA mod_add)
mod_add <- lm(mean_bm ~ flood + drought + poll, data = df_trt_bm)
summary(mod_add)

#  Additives Modell 
mod_add_comm <- lm(mean_bm ~ flood + drought + poll + community, data = df_trt_bm)
summary(mod_add_comm)

# Drought stärkster Einzeleffekt, alle drei erhöhen jedoch bm?

# 4. Interaktions-Modell 

mod_int <- lm(mean_bm ~ flood * drought * poll, data = df_trt_bm)
summary(mod_int)

mod_mixed <- lmer(mean_bm ~ flood + drought + poll + (1 | community), data = df_trt_bm)
summary(mod_mixed)

# treatments sind domminierend,
#effekt konstant über communities hinweg

# ANOVA zum Vergleich
cat("=== ANOVA additiv ===\n"); anova(mod_add)
cat("=== ANOVA interaktiv ===\n"); anova(mod_int)

# Jeder Haupteffekt (Flood, Drought, Poll) ist signifikant.

# -------------------------------------------------------------------
# 6 SLA
# -------------------------------------------------------------------
print(names(df_leaf))

# Numeric konvertieren
df_leaf <- df_leaf %>%
  mutate(sla = as.numeric(specific_leaf_area_cm2_g))

# Durchschnittliche SLA je Topf
sla_by_pot <- df_leaf %>%
  group_by(pot_id) %>%
  summarise(
    mean_sla   = mean(sla,   na.rm = TRUE),
    median_sla = median(sla, na.rm = TRUE),
    n_obs      = sum(!is.na(sla)),
    .groups    = "drop"
  )

print(head(sla_by_pot, 10))
print(summary(sla_by_pot$mean_sla))

# Visualisierungen

sla_by_pot_clean <- sla_by_pot %>% filter(!is.na(mean_sla))

ggplot(sla_by_pot_clean, aes(x = mean_sla)) +
  geom_histogram(bins = 30, color = "black", aes(y = after_stat(count))) +
  ggtitle("Distribution of mean SLA per pot") +
  theme_minimal()

ggplot(sla_by_pot_clean, aes(y = mean_sla)) +
  geom_boxplot(fill = "red", alpha = 0.8) +
  ggtitle("Boxplot of mean SLA") +
  theme_minimal()


# -------------------------------------------------------------------
# 7 Korrelation SLA vs. Biomasse
# -------------------------------------------------------------------
df_corr <- df_trt_bm %>%
  mutate(pot_id = as.character(pot_id)) %>%
  inner_join(
    sla_by_pot %>% mutate(pot_id = as.character(pot_id)),
    by = "pot_id"
  )

# Scatter + Fit-Linie
ggplot(df_corr, aes(x = mean_sla, y = mean_bm)) +
  geom_point(alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE) +
  ggtitle("mean_sla vs. mean_bm") +
  theme_minimal()

lm_sla <- lm(mean_bm ~ mean_sla, data = df_corr)
summary(lm_sla)
cor.test(df_corr$mean_sla, df_corr$mean_bm)


# Pearson & Spearman
print(cor.test(df_corr$mean_sla, df_corr$mean_bm, method = "pearson"))
print(cor.test(df_corr$mean_sla, df_corr$mean_bm, method = "spearman"))

# -------------------------------------------------------------------
# 8 Normalitätstest 
# -------------------------------------------------------------------
shapiro_res <- shapiro.test(residuals(mod_add))
print(shapiro_res)

