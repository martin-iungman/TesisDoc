# exploratorio_enhancers_hek — resumen

Script: `R/81_exploratorio_enhancers_hek/enhancers_hek.R`. Es el gradiente de
`discordancia_enhancers` (R/63) con `hek_tpm` como referencia endógena. Mantiene los mismos
promotores (activos en HEK293), los terciles de Gini, los grupos de enhancers y los modelos por
clase y réplica (lm, IC clásico).

- La versión con máximo de FANTOM5 y `row_number()` reproduce `tables/discordancia_enhancers.tsv`
  (32 filas, max |dif| = 5.6e-17).
- La versión con máximo de FANTOM5 y rango promedio para empates da los mismos coeficientes en
  4 decimales. Por eso la comparación con HEK293 (también con rango promedio) no depende de cómo
  se tratan los empates.

## Pendiente por enhancer (dif_signed ~ avg_rank + enh50kb), β [IC 95%]

| Clase | Rep | Máximo FANTOM5 (R4 actual) | HEK293 |
|---|---|---|---|
| Housekeeping | 1 | -0.0139 [-0.0219, -0.0059] | -0.0025 [-0.0105, 0.0056] |
| Housekeeping | 2 | -0.0169 [-0.0240, -0.0099] | -0.0038 [-0.0109, 0.0033] |
| Tejido-específico | 1 | -0.0311 [-0.0442, -0.0180] | -0.0047 [-0.0166, 0.0072] |
| Tejido-específico | 2 | -0.0249 [-0.0374, -0.0125] | -0.0018 [-0.0127, 0.0090] |

## Con vs. sin enhancer, β [IC 95%]

| Clase | Rep | Máximo FANTOM5 | HEK293 |
|---|---|---|---|
| Housekeeping | 1 | -0.042 [-0.067, -0.016] | -0.017 [-0.042, 0.009] |
| Housekeeping | 2 | -0.042 [-0.066, -0.019] | -0.019 [-0.042, 0.005] |
| Tejido-específico | 1 | -0.164 [-0.242, -0.086] | +0.018 [-0.053, 0.088] |
| Tejido-específico | 2 | -0.137 [-0.213, -0.062] | +0.033 [-0.033, 0.098] |

La pendiente calculada solo sobre promotores con enhancer tampoco es significativa con HEK293
(p ≥ 0.24 en las cuatro combinaciones).

## Conclusión

**El gradiente no sobrevive al cambio de referencia.** Con `hek_tpm` las cuatro pendientes caen a
entre 1/12 y 1/5 de su valor, con IC que incluyen 0. La caída más grande está en los
tejido-específicos, que es donde el gradiente era más fuerte. En ese grupo, con HEK293 todos los
grupos de enhancers quedan en discordancia positiva (el reportero sobreestima), sin tendencia. Con
el máximo de FANTOM5, en cambio, la discordancia bajaba de ~0 a ~-0.28.

Esto es coherente con lo que se ve en el forest del exploratorio 70: "Enhancers a 50kb" pasa de
-0.077 a -0.002 con HEK293. La lectura más simple es que, con el máximo de FANTOM5, el número de
enhancers marca promotores que alcanzan un uso endógeno alto en algún otro tejido. Lo que no se
sostiene es que en HEK293 esos promotores necesiten enhancers que el reportero no tiene.

Salidas: `enhancers_hek_comparativa.tsv` (pendientes y binaria, las tres versiones),
`enhancers_hek_modelos.tsv` (todos los modelos, incluidos los contrastes por grupo),
`enhancers_hek_medias.tsv` y `enhancers_hek_vs_max.{jpg,pdf}`.
