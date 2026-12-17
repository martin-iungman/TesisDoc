# exploratorio_discordancia_hek (exploratorio: sin fila en
# docs/mapping_figuras.csv, salida en figures/exploratorio_discordancia_hek)
#
# Version alternativa de discordancia_features (R/59_discordancia_features)
# con la actividad endogena en HEK293 (hek_tpm, CAGE de HEK293) como lado
# endogeno, en lugar del maximo entre muestras de FANTOM5 (max_tpm).
#
# MOTIVO: discordancia_features filtra por hek_tpm > 0 pero compara contra
# max_tpm. Del lado de la subestimacion eso mezcla promotores que en HEK293
# necesitan algo que el ensayo no reproduce con promotores que se expresan en
# otro tipo celular y en HEK293 estan bajos en el genoma y en el reportero
# (caso de las TATA fuertes de baja actividad en exploratorio_tata_ruido).
#
# DISENO: mismo modelo que discordancia_features,
#   dif_signed ~ avg_rank + rep + caracteristica,
# con ajustar_discordancia_robusto() (errores robustos agrupados por promotor),
# mismas caracteristicas (build_tidy_features() sobre todos los promotores de
# alta confianza, antes del filtro, asi que los cortes de tercil son los
# mismos), mismo min_promotores y BH sobre las caracteristicas en figura.
# Mismo conjunto de promotores (hek_tpm > 0) en las dos versiones: la
# comparacion es entre referencias, no entre muestras.
#
# RANGOS: add_rank_discordance() calcula re con row_number(), que rompe los
# empates por orden de fila. hek_tpm tiene muchos empates (TPM discretos de
# una sola muestra de CAGE), asi que aca re usa rango promedio para empates
# en las DOS versiones (max_tpm y hek_tpm); rr queda igual que en
# discordancia_features (dense_rank(mean) / n()). Ademas se recalcula la
# version max_tpm con row_number() para verificar que reproduce
# tables/discordancia_features_lmm.tsv. El helper no se modifica.
#
# CARACTERISTICAS QUE CAMBIAN DE SENTIDO:
# - "Alta actividad en HEK293" (hek_tpm > mediana) es una funcion de re en la
#   version hek_tpm: tautologia, se saca del modelo. En la version max_tpm se
#   la ajusta pero queda fuera de BH, igual que en discordancia_features.
# - "Alta accesibilidad de cromatina (DNase-seq)": ENCFF165GHP es DNase-seq de
#   HEK293T (ENCODE ENCSR956YZJ), un correlato directo del lado endogeno en la
#   version hek_tpm. Se reporta, marcada como no comparable, y fuera de BH en
#   la version hek_tpm.
# - Especificidad tisular y "No detectado (FANTOM5)" salen de FANTOM5: son
#   las que mas deberian moverse si la mezcla descripta arriba es real.
#
# Requiere los mismos insumos que discordancia_features. Run from the
# TesisDoc repo root.

library(tidyverse)
source("R/functions/plot_helpers.R")
source("R/functions/discordancia_referencia.R")

out_dir <- "figures/exploratorio_discordancia_hek"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

min_promotores <- 100
umbral_discordante <- 0.2
feature_hek <- "Alta actividad en HEK293"
feature_dnase <- "Alta accesibilidad de cromatina (DNase-seq)"
features_fantom <- c("Alta especificidad tisular", "Baja especificidad tisular", "No detectado (FANTOM5)")

stats_highconf <- read_tsv("data/processed/activity_stats_highconf.tsv", show_col_types = FALSE)
prom_df <- read_tsv("data/processed/prom_df.tsv", show_col_types = FALSE) %>% filter(type == "promoter")
fantom_summary <- read_tsv("data/processed/fantom_endo_activity_summary.tsv", show_col_types = FALSE)

data_highconf <- inner_join(stats_highconf, prom_df, by = c("seq_id", "name")) %>%
  left_join(fantom_summary, by = "seq_id")

data <- data_highconf %>%
  filter(!is.na(hek_tpm), hek_tpm > 0) %>%
  mutate(max_tpm = replace_na(max_tpm, 0))

message(
  "n = ", n_distinct(data$seq_id), " promotores activos en HEK293 (",
  nrow(data), " mediciones)"
)

# --- Empates en la referencia endogena ------------------------------------------

resumen_empates <- function(x, referencia) {
  tab <- table(x)
  tibble(
    referencia,
    n_promotores = length(x),
    n_valores_distintos = length(tab),
    grupo_empatado_max = max(tab),
    valor_grupo_max = as.numeric(names(tab)[which.max(tab)]),
    frac_empatados = mean(duplicated(x) | duplicated(x, fromLast = TRUE))
  )
}
por_promotor <- distinct(data, seq_id, hek_tpm, max_tpm)
empates <- bind_rows(
  resumen_empates(por_promotor$hek_tpm, "hek_tpm"),
  resumen_empates(por_promotor$max_tpm, "max_tpm")
)
write_tsv(empates, file.path(out_dir, "empates_referencia.tsv"))
print(empates)

# --- Rangos por replica -----------------------------------------------------------

# rangos_discordancia() en R/functions/discordancia_referencia.R

versiones <- list(
  max_tpm_r59 = rangos_discordancia(data, "max_tpm", "row_number"),
  max_tpm = rangos_discordancia(data, "max_tpm"),
  hek_tpm = rangos_discordancia(data, "hek_tpm")
)

# --- Modelo por caracteristica ----------------------------------------------------

features_highconf <- build_tidy_features(data_highconf, keep = "seq_id")
caracteristicas <- setdiff(names(features_highconf), c("seq_id", "rep"))

# ajustar_discordancia_version() en R/functions/discordancia_referencia.R

resultados <- imap(versiones, ~ ajustar_discordancia_version(.x, .y, features_highconf, min_promotores, feature_hek, feature_dnase)) %>% list_rbind()

# Verificacion contra la tabla versionada de discordancia_features
r59 <- read_tsv("tables/discordancia_features_lmm.tsv", show_col_types = FALSE)
verif <- resultados %>%
  filter(version == "max_tpm_r59") %>%
  inner_join(r59 %>% select(caracteristica, estimate_r59 = estimate), by = "caracteristica")
message(
  "Reproduccion de discordancia_features (row_number): max |dif| en beta = ",
  signif(max(abs(verif$estimate - verif$estimate_r59)), 3), " (", nrow(verif), " caracteristicas)"
)
cmp_ties <- resultados %>%
  filter(version %in% c("max_tpm_r59", "max_tpm")) %>%
  select(caracteristica, version, estimate) %>%
  pivot_wider(names_from = version, values_from = estimate)
message(
  "max_tpm, rango promedio vs row_number: max |dif| en beta = ",
  signif(max(abs(cmp_ties$max_tpm - cmp_ties$max_tpm_r59), na.rm = TRUE), 3)
)

# --- Tabla comparativa --------------------------------------------------------------

ancho <- resultados %>%
  filter(version != "max_tpm_r59") %>%
  select(caracteristica, version, estimate, conf.low, conf.high, p_adj, n_promotores, motivo_exclusion) %>%
  pivot_wider(names_from = version, values_from = c(estimate, conf.low, conf.high, p_adj, n_promotores, motivo_exclusion))

# "se atenua a ~0": la version hek_tpm deja de ser significativa y conserva
# menos de la mitad del efecto; "se da vuelta": signo opuesto y IC hek_tpm sin 0.
comparativa <- ancho %>%
  mutate(
    delta_beta = estimate_hek_tpm - estimate_max_tpm,
    conserva_signo = sign(estimate_hek_tpm) == sign(estimate_max_tpm),
    sig_max = !is.na(p_adj_max_tpm) & p_adj_max_tpm < 0.05,
    sig_hek = (conf.low_hek_tpm > 0 | conf.high_hek_tpm < 0),
    categoria = case_when(
      caracteristica == feature_hek ~ "excluida (tautologia con hek_tpm)",
      caracteristica == feature_dnase ~ "no comparable (DNase de HEK293T)",
      n_promotores_max_tpm < min_promotores ~ paste0("menos de ", min_promotores, " promotores"),
      !conserva_signo & sig_hek ~ "se da vuelta",
      sig_max & abs(estimate_hek_tpm) < abs(estimate_max_tpm) / 2 & !sig_hek ~ "se atenua a ~0",
      sig_max & conserva_signo & abs(estimate_hek_tpm) < abs(estimate_max_tpm) / 2 ~ "conserva signo, se atenua",
      sig_max & conserva_signo ~ "conserva",
      !sig_max & sig_hek ~ "aparece con hek_tpm",
      TRUE ~ "ns en las dos"
    ),
    origen_fantom = caracteristica %in% features_fantom
  ) %>%
  select(-sig_max, -sig_hek) %>%
  arrange(desc(estimate_max_tpm))

write_tsv(comparativa, file.path(out_dir, "discordancia_hek_vs_max_comparativa.tsv"))
write_tsv(resultados, file.path(out_dir, "discordancia_hek_vs_max_modelos.tsv"))

# --- Figura: forest pareado ---------------------------------------------------------

etiquetas_version <- c(max_tpm = "Máximo FANTOM5 (max_tpm)", hek_tpm = "CAGE de HEK293 (hek_tpm)")
en_forest <- comparativa %>%
  filter(n_promotores_max_tpm >= min_promotores) %>%
  pull(caracteristica)

datos_forest <- resultados %>%
  filter(version != "max_tpm_r59", caracteristica %in% en_forest) %>%
  mutate(
    version = factor(etiquetas_version[version], levels = etiquetas_version),
    caracteristica = case_when(
      caracteristica == feature_dnase ~ paste0(caracteristica, " †"),
      caracteristica == feature_hek ~ paste0(caracteristica, " ‡"),
      TRUE ~ caracteristica
    )
  )
orden <- datos_forest %>%
  filter(version == etiquetas_version["max_tpm"]) %>%
  arrange(estimate) %>%
  pull(caracteristica)
datos_forest <- datos_forest %>% mutate(caracteristica = factor(caracteristica, levels = orden))

p_forest <- ggplot(datos_forest, aes(x = estimate, y = caracteristica, color = version)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_errorbar(aes(xmin = conf.low, xmax = conf.high), orientation = "y", width = 0.4,
                position = position_dodge(width = 0.6), alpha = 0.8) +
  geom_point(size = 2.2, position = position_dodge(width = 0.6)) +
  scale_color_manual(values = c("#2980b9", "#c0392b")) +
  labs(
    x = "Efecto (β) e IC 95% (positivo: el reportero sobreestima)", y = NULL, color = "Referencia endógena",
    caption = "† DNase-seq de HEK293T: no comparable entre versiones. ‡ Excluida de la versión hek_tpm (tautología)."
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

for (ext in c("jpg", "pdf")) {
  ggsave(file.path(out_dir, paste0("forest_hek_vs_max.", ext)), p_forest,
         width = 9, height = 9, units = "in", device = if (ext == "pdf") cairo_pdf else "jpeg")
}

# --- dif_signed por promotor: correlacion y cambios de signo -------------------------

pares <- versiones$max_tpm %>%
  select(seq_id, rep, dif_max = dif_signed) %>%
  inner_join(versiones$hek_tpm %>% select(seq_id, rep, dif_hek = dif_signed), by = c("seq_id", "rep"))

cambios <- pares %>%
  group_by(rep) %>%
  summarise(
    n = n(),
    pearson = cor(dif_max, dif_hek),
    spearman = cor(dif_max, dif_hek, method = "spearman"),
    cambia_signo = sum(sign(dif_max) != sign(dif_hek)),
    frac_cambia_signo = cambia_signo / n,
    sub_a_sobre = sum(dif_max < -umbral_discordante & dif_hek > umbral_discordante),
    sobre_a_sub = sum(dif_max > umbral_discordante & dif_hek < -umbral_discordante),
    sub_max = sum(dif_max < -umbral_discordante),
    sub_max_concordante_hek = sum(dif_max < -umbral_discordante & abs(dif_hek) <= umbral_discordante),
    .groups = "drop"
  )
write_tsv(cambios, file.path(out_dir, "dif_signed_hek_vs_max_por_replica.tsv"))
print(cambios, width = Inf)

p_scatter <- ggplot(pares, aes(x = dif_max, y = dif_hek)) +
  geom_hline(yintercept = 0, color = "grey60") +
  geom_vline(xintercept = 0, color = "grey60") +
  geom_point(alpha = 0.15, size = 0.6) +
  geom_abline(linetype = "dashed", color = "#c0392b") +
  facet_wrap(~rep) +
  labs(x = "dif_signed con max_tpm (FANTOM5)", y = "dif_signed con hek_tpm (CAGE de HEK293)") +
  coord_equal() +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank())

for (ext in c("jpg", "pdf")) {
  ggsave(file.path(out_dir, paste0("scatter_dif_signed_hek_vs_max.", ext)), p_scatter,
         width = 9, height = 5, units = "in", device = if (ext == "pdf") cairo_pdf else "jpeg")
}

message("Salidas en ", out_dir)
