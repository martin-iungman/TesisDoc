# discordancia_referencia_endogena (ver docs/mapping_figuras.csv para el numero
# de figura vigente)
# Como cambia el efecto de una caracteristica sobre la discordancia con signo
# segun la referencia endogena: maximo entre muestras de FANTOM5 (max_tpm) o
# CAGE de HEK293 (hek_tpm). Cuatro caracteristicas: TATA-box, Alta
# especificidad tisular, TCT y CCAAT.
#
# Calculo: el de R/70_exploratorio_discordancia_hek, promovido a
# R/functions/discordancia_referencia.R (rangos_discordancia() y
# ajustar_discordancia_version()) y no reimplementado:
#   - promotores de alta confianza activos en HEK293 (hek_tpm > 0), los mismos
#     en las dos referencias;
#   - dif_signed = rr - re (positivo = el reportero sobreestima), re con rango
#     promedio para empates en LAS DOS referencias. Por eso el beta de "maximo"
#     no es exactamente el de discordancia_features, que rompe empates con
#     row_number() (add_rank_discordance()); la diferencia se reporta abajo;
#   - dif_signed ~ avg_rank + rep + caracteristica, errores robustos agrupados
#     por promotor, caracteristicas de build_tidy_features() sobre todos los
#     promotores de alta confianza.
# Se exige que los coeficientes reproduzcan
# figures/exploratorio_discordancia_hek/discordancia_hek_vs_max_comparativa.tsv.
#
# Paneles: distribucion de dif_signed (una observacion por promotor, promedio de
# sus replicas, como el panel C de discordancia_remap_ora) por referencia y
# presencia de la caracteristica: violin + boxplot angosto sin outliers (mismo
# formato que ese panel C, tata_uso_endogeno y silentes_ltr). Etiqueta:
# beta del modelo e IC 95% por referencia, mismo formato que ese panel C.
#
# Control: la distribucion es marginal y el beta esta ajustado por avg_rank. Para
# cada caracteristica y referencia se compara el signo de la diferencia de
# medianas (con - sin) con el signo del beta. Si alguno no coincide, el panel de
# esa caracteristica pasa a discordancia media por bin de avg_rank, una linea
# con y otra sin (control_sentido.tsv registra el resultado).
#
# Requiere los mismos insumos que discordancia_features. Run from the TesisDoc
# repo root.

library(tidyverse)
library(patchwork)
source("R/functions/plot_helpers.R")
source("R/functions/fig_paths.R")
source("R/functions/discordancia_referencia.R")

slug <- "discordancia_referencia_endogena"
out_dir <- fig_dir(slug)

min_promotores <- 100
caracteristicas_fig <- c("TATA-box", "Alta especificidad tisular", "TCT", "CCAAT")
archivos_panel <- c("panel_a_tata", "panel_b_alta_especificidad", "panel_c_tct", "panel_d_ccaat")
referencias <- c(max_tpm = "Máximo FANTOM5", hek_tpm = "HEK293")
colores_ref <- c("Máximo FANTOM5" = "#2980b9", "HEK293" = "#c0392b")
n_bins_rango <- 10

save_panel <- function(plot, name, width, height) {
  for (ext in c("jpg", "pdf")) {
    ggsave(
      file.path(out_dir, paste0(name, ".", ext)), plot,
      width = width, height = height, units = "in",
      device = if (ext == "pdf") cairo_pdf else "jpeg"
    )
  }
}

# --- Datos y modelos (calculo de R/70) ------------------------------------------

stats_highconf <- read_tsv("data/processed/activity_stats_highconf.tsv", show_col_types = FALSE)
prom_df <- read_tsv("data/processed/prom_df.tsv", show_col_types = FALSE) %>% filter(type == "promoter")
fantom_summary <- read_tsv("data/processed/fantom_endo_activity_summary.tsv", show_col_types = FALSE)

data_highconf <- inner_join(stats_highconf, prom_df, by = c("seq_id", "name")) %>%
  left_join(fantom_summary, by = "seq_id")

data <- data_highconf %>%
  filter(!is.na(hek_tpm), hek_tpm > 0) %>%
  mutate(max_tpm = replace_na(max_tpm, 0))

versiones <- list(
  max_tpm = rangos_discordancia(data, "max_tpm"),
  hek_tpm = rangos_discordancia(data, "hek_tpm")
)

features_highconf <- build_tidy_features(data_highconf, keep = "seq_id")
resultados <- imap(versiones, ~ ajustar_discordancia_version(.x, .y, features_highconf, min_promotores)) %>%
  list_rbind()

# --- Verificacion contra el exploratorio 70 ---------------------------------------

comparativa_70 <- read_tsv(
  "figures/exploratorio_discordancia_hek/discordancia_hek_vs_max_comparativa.tsv",
  show_col_types = FALSE
)
verif <- resultados %>%
  select(caracteristica, version, estimate, conf.low, conf.high) %>%
  pivot_longer(c(estimate, conf.low, conf.high), names_to = "campo", values_to = "nuevo") %>%
  inner_join(
    comparativa_70 %>%
      select(caracteristica, matches("^(estimate|conf.low|conf.high)_(max|hek)_tpm$")) %>%
      pivot_longer(-caracteristica, names_to = c("campo", "version"), names_pattern = "^(.*)_(max_tpm|hek_tpm)$", values_to = "r70") %>%
      filter(!is.na(r70)),
    by = c("caracteristica", "version", "campo")
  )
dif_max <- max(abs(verif$nuevo - verif$r70))
message("Reproduccion de discordancia_hek_vs_max_comparativa.tsv: ", nrow(verif), " valores, max |dif| = ", signif(dif_max, 3))
stopifnot(nrow(verif) == sum(!is.na(select(comparativa_70, matches("^(estimate|conf.low|conf.high)_(max|hek)_tpm$")))))
stopifnot(dif_max < 1e-12)

# Diferencia con discordancia_features (row_number en re)
r59 <- read_tsv("tables/discordancia_features_lmm.tsv", show_col_types = FALSE)
vs_r59 <- resultados %>%
  filter(version == "max_tpm", caracteristica %in% caracteristicas_fig) %>%
  select(caracteristica, estimate) %>%
  inner_join(r59 %>% select(caracteristica, estimate_r59 = estimate), by = "caracteristica")
print(vs_r59)

coeficientes <- resultados %>%
  filter(caracteristica %in% caracteristicas_fig) %>%
  transmute(
    caracteristica, version, referencia = referencias[version],
    estimate, conf.low, conf.high, p_value, p_adj, n_promotores
  )

# --- Distribuciones por promotor ----------------------------------------------------

por_promotor <- imap(versiones, function(d, v) {
  d %>%
    transmute(seq_id, rep = factor(rep, levels = levels(features_highconf$rep)), dif_signed, avg_rank) %>%
    inner_join(features_highconf %>% select(seq_id, rep, all_of(caracteristicas_fig)), by = c("seq_id", "rep")) %>%
    pivot_longer(all_of(caracteristicas_fig), names_to = "caracteristica", values_to = "presente") %>%
    filter(!is.na(presente)) %>%
    mutate(presente = as.logical(as.character(presente)), version = v)
}) %>%
  list_rbind()

una_por_promotor <- por_promotor %>%
  group_by(version, caracteristica, seq_id, presente) %>%
  summarise(dif_signed = mean(dif_signed), .groups = "drop")

resumen <- una_por_promotor %>%
  group_by(version, caracteristica, presente) %>%
  summarise(
    n = n(), mediana = median(dif_signed),
    q1 = quantile(dif_signed, 0.25), q3 = quantile(dif_signed, 0.75),
    media = mean(dif_signed), .groups = "drop"
  )

# --- Control: sentido de la mediana vs. beta -----------------------------------------

control <- resumen %>%
  select(version, caracteristica, presente, mediana, media) %>%
  pivot_wider(names_from = presente, values_from = c(mediana, media)) %>%
  transmute(
    caracteristica, version, referencia = referencias[version],
    mediana_sin = mediana_FALSE, mediana_con = mediana_TRUE,
    dif_medianas = mediana_TRUE - mediana_FALSE,
    dif_medias = media_TRUE - media_FALSE
  ) %>%
  inner_join(coeficientes %>% select(caracteristica, version, estimate), by = c("caracteristica", "version")) %>%
  mutate(coincide = sign(dif_medianas) == sign(estimate)) %>%
  arrange(match(caracteristica, caracteristicas_fig), version)
print(control, width = Inf)

write_tsv(control, file.path(out_dir, "control_sentido.tsv"))
write_tsv(
  coeficientes %>% left_join(control %>% select(caracteristica, version, coincide), by = c("caracteristica", "version")),
  file.path(out_dir, "coeficientes.tsv")
)
write_tsv(resumen %>% mutate(referencia = referencias[version]), file.path(out_dir, "distribuciones.tsv"))

# --- Paneles -----------------------------------------------------------------------

niveles_fila <- c("HEK293 · con", "HEK293 · sin", "Máximo FANTOM5 · con", "Máximo FANTOM5 · sin")

etiqueta_coef <- function(car) {
  coeficientes %>%
    filter(caracteristica == car) %>%
    mutate(
      referencia = factor(referencia, levels = referencias),
      etiqueta = sprintf("%s: β = %.3f\nIC 95%%: %.3f a %.3f", referencia, estimate, conf.low, conf.high)
    ) %>%
    arrange(referencia)
}

panel_distribucion <- function(car) {
  con_fila <- function(x) {
    x %>%
      filter(caracteristica == car) %>%
      mutate(
        referencia = referencias[version],
        fila = factor(paste0(referencia, " · ", if_else(presente, "con", "sin")), levels = niveles_fila),
        y = as.numeric(fila)
      )
  }
  d <- con_fila(una_por_promotor)
  n_fila <- con_fila(resumen)
  etq <- etiqueta_coef(car) %>%
    mutate(y = if_else(referencia == "HEK293", 1.5, 3.5))
  ggplot(d, aes(x = dif_signed, y = y, group = fila)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_violin(aes(fill = referencia, alpha = presente), orientation = "y", color = NA, scale = "width", width = 0.85) +
    geom_boxplot(orientation = "y", width = 0.14, outlier.shape = NA, fill = "white", linewidth = 0.3) +
    geom_text(data = n_fila, aes(x = -0.98, y = y + 0.3, label = paste0("n = ", n)), inherit.aes = FALSE, hjust = 0, size = 3.2, color = "grey30") +
    geom_text(
      data = etq, aes(x = 1.16, y = y, label = etiqueta, color = referencia), inherit.aes = FALSE,
      hjust = 0, size = 3.5, lineheight = 0.9
    ) +
    scale_y_continuous(breaks = seq_along(niveles_fila), labels = niveles_fila, expand = expansion(add = 0.4)) +
    scale_x_continuous(breaks = seq(-1, 1, 0.5), expand = expansion(add = 0.05)) +
    scale_fill_manual(values = colores_ref) +
    scale_color_manual(values = colores_ref) +
    scale_alpha_manual(values = c("FALSE" = 0.35, "TRUE" = 0.75)) +
    coord_cartesian(xlim = c(-1, 1), clip = "off") +
    labs(x = "Discordancia (reportero - endógeno)", y = NULL, title = car) +
    theme_bw(base_size = 13) +
    theme(
      legend.position = "none",
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      plot.title = element_text(size = 13),
      plot.margin = margin(5.5, 175, 5.5, 5.5)
    )
}

# Alternativa si el control falla: discordancia media por bin de avg_rank
panel_rango <- function(car) {
  d <- por_promotor %>%
    filter(caracteristica == car) %>%
    group_by(version) %>%
    mutate(bin = ntile(avg_rank, n_bins_rango)) %>%
    group_by(version, presente, bin) %>%
    summarise(x = median(avg_rank), media = mean(dif_signed), se = sd(dif_signed) / sqrt(n()), .groups = "drop") %>%
    mutate(referencia = factor(referencias[version], levels = referencias), presente = if_else(presente, "con", "sin"))
  etq <- etiqueta_coef(car)
  ggplot(d, aes(x, media, color = presente)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(aes(ymin = media - 1.96 * se, ymax = media + 1.96 * se), width = 0, alpha = 0.6) +
    geom_line() +
    geom_point(size = 1.6) +
    geom_text(data = etq, aes(x = 0.5, y = Inf, label = etiqueta), inherit.aes = FALSE, vjust = 1.2, size = 3.3, lineheight = 0.9) +
    facet_wrap(~referencia) +
    scale_color_manual(values = c("con" = "black", "sin" = "grey60")) +
    labs(x = "Rango de actividad (avg_rank)", y = "Discordancia media\n(reportero - endógeno)", color = NULL, title = car) +
    theme_bw(base_size = 13) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom", plot.title = element_text(size = 13))
}

paneles <- map(caracteristicas_fig, function(car) {
  if (all(control$coincide[control$caracteristica == car])) panel_distribucion(car) else panel_rango(car)
})
walk2(paneles, archivos_panel, ~ save_panel(.x, .y, 9, 3.2))

# 2x2: las filas son las mismas en los cuatro paneles, asi que la columna
# derecha no repite las etiquetas del eje y
sin_eje_y <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
paneles_fig <- map2(paneles, seq_along(paneles), ~ if (.y %% 2 == 0) .x + sin_eje_y else .x)
figura <- wrap_plots(paneles_fig, ncol = 2) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 18, face = "bold"))
save_panel(figura, slug, 16, 7)

message("Salidas en ", out_dir)
