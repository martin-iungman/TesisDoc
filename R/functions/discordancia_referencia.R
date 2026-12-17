# Discordancia con signo entre reportero y endogeno con una referencia
# endogena elegible (max_tpm de FANTOM5 o hek_tpm de CAGE de HEK293).
# Promovido desde R/70_exploratorio_discordancia_hek/discordancia_hek.R, que
# lo usaba en linea; lo usan ese exploratorio y
# R/80_discordancia_referencia_endogena. Requiere plot_helpers.R
# (ajustar_discordancia_robusto()).
#
# Rangos: rr = dense_rank(mean) / n(), igual que add_rank_discordance(). re con
# rango promedio para empates (metodo "promedio": hek_tpm tiene muchos empates,
# TPM discretos de una sola muestra) o con row_number() (metodo "row_number":
# lo que hace add_rank_discordance(), y por lo tanto discordancia_features).

rangos_discordancia <- function(df, endo, metodo = c("promedio", "row_number")) {
  metodo <- match.arg(metodo)
  df %>%
    group_by(rep) %>%
    mutate(
      rr = dense_rank(mean) / n(),
      re = if (metodo == "promedio") rank(.data[[endo]], ties.method = "average") / n() else row_number(.data[[endo]]) / n(),
      avg_rank = (rr + re) / 2,
      dif_signed = rr - re
    ) %>%
    ungroup()
}

# dif_signed ~ avg_rank + rep + caracteristica para cada caracteristica de
# features_highconf (build_tidy_features() sobre todos los promotores de alta
# confianza), con errores robustos agrupados por promotor y BH sobre las que no
# quedan excluidas. `version` es el nombre de la referencia ("max_tpm",
# "hek_tpm", ...): con "hek_tpm" se saca feature_hek del modelo (tautologia) y
# feature_dnase queda fuera de BH.
ajustar_discordancia_version <- function(d, version, features_highconf,
                                         min_promotores = 100,
                                         feature_hek = "Alta actividad en HEK293",
                                         feature_dnase = "Alta accesibilidad de cromatina (DNase-seq)") {
  caracteristicas <- setdiff(names(features_highconf), c("seq_id", "rep"))
  tidy_data <- d %>%
    transmute(seq_id, rep = factor(rep, levels = levels(features_highconf$rep)), dif_signed, avg_rank) %>%
    inner_join(features_highconf, by = c("seq_id", "rep"), relationship = "one-to-one")
  stopifnot(nrow(tidy_data) == nrow(d))

  vars <- if (version == "hek_tpm") setdiff(caracteristicas, feature_hek) else caracteristicas
  res <- map(vars, function(var) {
    datos <- tidy_data %>%
      transmute(seq_id, rep, dif_signed, avg_rank, presente = as.character(.data[[var]])) %>%
      filter(!is.na(presente)) %>%
      mutate(presente = factor(presente, levels = c("FALSE", "TRUE")))
    ajustar_discordancia_robusto(datos) %>%
      mutate(
        caracteristica = var,
        n_promotores = n_distinct(datos$seq_id[datos$presente == "TRUE"])
      )
  }) %>%
    list_rbind() %>%
    mutate(
      motivo_exclusion = case_when(
        n_promotores < min_promotores ~ paste0("menos de ", min_promotores, " promotores"),
        caracteristica == feature_hek ~ "acoplada a re por construccion",
        version == "hek_tpm" & caracteristica == feature_dnase ~ "correlato del lado endogeno (DNase de HEK293T)",
        TRUE ~ NA_character_
      ),
      en_bh = is.na(motivo_exclusion)
    )
  res %>%
    left_join(
      res %>% filter(en_bh) %>% transmute(caracteristica, p_adj = p.adjust(p_value, method = "BH")),
      by = "caracteristica"
    ) %>%
    mutate(version = version)
}
