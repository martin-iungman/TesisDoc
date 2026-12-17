# exploratorio_enhancers_hek (exploratorio: sin fila en
# docs/mapping_figuras.csv, salida en figures/exploratorio_enhancers_hek)
#
# El gradiente de discordancia con el numero de enhancers de FANTOM5 a +-25 kb
# de discordancia_enhancers (R/63), repetido con el CAGE de HEK293 (hek_tpm) como
# referencia endogena. Pregunta: el gradiente sobrevive al cambio de referencia?
#
# Mismos promotores (hek_tpm > 0), terciles de Gini (calculados sobre los
# detectados, T1 = housekeeping, T3 = tejido-especifico), grupos de enhancers y
# modelos por clase y replica que R/63 (lm con IC clasico, como alli).
# Tres versiones de dif_signed:
#   - max_tpm_r63: add_rank_discordance() (row_number en re), la de R/63; se
#     exige que reproduzca tables/discordancia_enhancers.tsv;
#   - max_tpm: rango promedio para empates en re;
#   - hek_tpm: rango promedio para empates en re (rangos_discordancia() de
#     R/functions/discordancia_referencia.R, el calculo de R/70 y R/80).
# La comparacion que interesa es max_tpm vs hek_tpm (mismo tratamiento de
# empates); max_tpm_r63 queda para anclar a la figura de la tesis.
#
# Run from the TesisDoc repo root.

library(tidyverse)
source("R/functions/plot_helpers.R")
source("R/functions/discordancia_referencia.R")

out_dir <- "figures/exploratorio_enhancers_hek"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

grupo_niveles <- c("Sin enhancer", "1", "2", "3", "4-5", "≥6")
etiquetas_version <- c(max_tpm_r63 = "Máximo FANTOM5 (R4 actual)", max_tpm = "Máximo FANTOM5", hek_tpm = "HEK293")
colores_version <- c("Máximo FANTOM5" = "#2980b9", "HEK293" = "#c0392b")
clase_colors <- c("Housekeeping" = "#1B8C8E", "Tejido-específico" = "#0D2C54")

stats_highconf <- read_tsv("data/processed/activity_stats_highconf.tsv", show_col_types = FALSE)
prom_df <- read_tsv("data/processed/prom_df.tsv", show_col_types = FALSE) %>% filter(type == "promoter")
fantom_summary <- read_tsv("data/processed/fantom_endo_activity_summary.tsv", show_col_types = FALSE)

base <- inner_join(stats_highconf, prom_df, by = c("seq_id", "name")) %>%
  left_join(fantom_summary, by = "seq_id")

terciles <- base %>%
  filter(!is.na(sample_specificity_gini)) %>%
  group_by(rep) %>%
  mutate(tercil = as.numeric(cut_number(sample_specificity_gini, n = 3))) %>%
  ungroup() %>%
  select(seq_id, rep, tercil)

activos <- base %>%
  filter(!is.na(hek_tpm), hek_tpm > 0) %>%
  mutate(max_tpm = replace_na(max_tpm, 0))

versiones <- list(
  max_tpm_r63 = add_rank_discordance(activos),
  max_tpm = rangos_discordancia(activos, "max_tpm"),
  hek_tpm = rangos_discordancia(activos, "hek_tpm")
)

preparar <- function(d) {
  d %>%
    left_join(terciles, by = c("seq_id", "rep")) %>%
    filter(tercil %in% c(1, 3)) %>%
    mutate(
      clase = if_else(tercil == 1, "Housekeeping", "Tejido-específico"),
      grupo = case_when(
        enh50kb == 0 ~ "Sin enhancer",
        enh50kb %in% 1:3 ~ as.character(enh50kb),
        enh50kb %in% 4:5 ~ "4-5",
        TRUE ~ "≥6"
      ) %>% factor(grupo_niveles)
    )
}

coef_de <- function(fit, termino) {
  ci <- confint(fit)
  s <- summary(fit)$coefficients
  tibble(
    termino = termino, estimado = s[termino, "Estimate"], ic_inf = ci[termino, 1],
    ic_sup = ci[termino, 2], p = s[termino, "Pr(>|t|)"]
  )
}

# mismos modelos que R/63
modelos_de <- function(datos_clase) {
  datos_clase %>%
    group_by(rep, clase) %>%
    group_modify(function(d, k) {
      contraste <- lm(dif_signed ~ avg_rank + grupo, data = d)
      terminos <- paste0("grupo", grupo_niveles[-1])
      bind_rows(
        coef_de(lm(dif_signed ~ avg_rank + enh50kb, data = d), "enh50kb") %>%
          mutate(tipo = "pendiente por enhancer", n = nrow(d)),
        coef_de(lm(dif_signed ~ avg_rank + enh50kb, data = filter(d, enh50kb > 0)), "enh50kb") %>%
          mutate(tipo = "pendiente solo con enhancer", n = sum(d$enh50kb > 0)),
        coef_de(lm(dif_signed ~ avg_rank + I(enh50kb > 0), data = d), "I(enh50kb > 0)TRUE") %>%
          mutate(tipo = "con vs. sin enhancer", n = nrow(d)),
        map(terminos, ~ coef_de(contraste, .x)) %>%
          list_rbind() %>%
          mutate(tipo = paste0("contraste contra sin enhancer: ", sub("grupo", "", termino)), n = NA_integer_)
      )
    }) %>%
    ungroup() %>%
    select(-termino)
}

medias_de <- function(datos_clase) {
  datos_clase %>%
    group_by(rep, clase, grupo) %>%
    summarise(
      n = n(), media = mean(dif_signed), se = sd(dif_signed) / sqrt(n()),
      ic_inf = media - qt(0.975, n() - 1) * se, ic_sup = media + qt(0.975, n() - 1) * se,
      .groups = "drop"
    )
}

datos <- map(versiones, preparar)
modelos <- imap(datos, ~ modelos_de(.x) %>% mutate(version = .y)) %>% list_rbind()
medias <- imap(datos, ~ medias_de(.x) %>% mutate(version = .y)) %>% list_rbind()

# --- Verificacion contra R/63 -----------------------------------------------------

r63 <- read_tsv("tables/discordancia_enhancers.tsv", show_col_types = FALSE) %>%
  filter(!str_starts(tipo, "media cruda"))
verif <- modelos %>%
  filter(version == "max_tpm_r63") %>%
  inner_join(r63, by = c("rep", "clase", "tipo"), suffix = c("", "_r63"))
dif_r63 <- max(abs(c(verif$estimado - verif$estimado_r63, verif$ic_inf - verif$ic_inf_r63, verif$ic_sup - verif$ic_sup_r63)))
message("Reproduccion de tables/discordancia_enhancers.tsv: ", nrow(verif), " filas, max |dif| = ", signif(dif_r63, 3))
stopifnot(nrow(verif) == nrow(r63), dif_r63 < 1e-10)

# --- Tablas --------------------------------------------------------------------

write_tsv(modelos %>% mutate(referencia = etiquetas_version[version]), file.path(out_dir, "enhancers_hek_modelos.tsv"))
write_tsv(medias %>% mutate(referencia = etiquetas_version[version]), file.path(out_dir, "enhancers_hek_medias.tsv"))

comparativa <- modelos %>%
  filter(tipo %in% c("pendiente por enhancer", "pendiente solo con enhancer", "con vs. sin enhancer")) %>%
  select(rep, clase, tipo, version, estimado, ic_inf, ic_sup, p) %>%
  pivot_wider(names_from = version, values_from = c(estimado, ic_inf, ic_sup, p)) %>%
  arrange(tipo, clase, rep)
write_tsv(comparativa, file.path(out_dir, "enhancers_hek_comparativa.tsv"))
print(comparativa %>% select(rep, clase, tipo, starts_with("estimado"), starts_with("p_")), width = Inf)

# --- Figura exploratoria: medias por grupo, max_tpm vs hek_tpm -------------------

d_fig <- medias %>%
  filter(version %in% c("max_tpm", "hek_tpm")) %>%
  mutate(referencia = factor(etiquetas_version[version], levels = c("Máximo FANTOM5", "HEK293")))

rotulos <- modelos %>%
  filter(version %in% c("max_tpm", "hek_tpm"), tipo == "pendiente por enhancer") %>%
  mutate(
    referencia = factor(etiquetas_version[version], levels = c("Máximo FANTOM5", "HEK293")),
    rotulo = sprintf("%s: β = %.4f [%.4f, %.4f]", referencia, estimado, ic_inf, ic_sup),
    y = max(d_fig$ic_sup) + 0.05 * if_else(version == "max_tpm", 2, 1)
  )

p <- ggplot(d_fig, aes(grupo, media, color = referencia, group = referencia)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_line(data = ~ filter(.x, grupo != "Sin enhancer"), linewidth = 0.6, position = position_dodge(0.3)) +
  geom_errorbar(aes(ymin = ic_inf, ymax = ic_sup), width = 0.2, alpha = 0.8, position = position_dodge(0.3)) +
  geom_point(size = 1.8, position = position_dodge(0.3)) +
  geom_text(data = rotulos, aes(x = 6.45, y = y, label = rotulo), hjust = 1, size = 2.8, show.legend = FALSE) +
  facet_grid(clase ~ rep) +
  scale_x_discrete(limits = grupo_niveles) +
  scale_color_manual(values = colores_version) +
  labs(x = "Enhancers en ±25 kb", y = "Discordancia media (reportero - endógeno), IC 95%", color = "Referencia endógena") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

for (ext in c("jpg", "pdf")) {
  ggsave(file.path(out_dir, paste0("enhancers_hek_vs_max.", ext)), p,
         width = 10, height = 8, units = "in", device = if (ext == "pdf") cairo_pdf else "jpeg")
}

message("Salidas en ", out_dir)
