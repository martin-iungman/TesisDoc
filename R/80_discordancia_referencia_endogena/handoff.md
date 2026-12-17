# discordancia_referencia_endogena — handoff

Script: `discordancia_referencia_endogena.R`. Salida en `fig_dir("discordancia_referencia_endogena")`
(hoy `figures/R4.7_discordancia_referencia_endogena/`).

## Origen del cálculo

El cálculo con `hek_tpm` de `R/70_exploratorio_discordancia_hek` se promovió a
`R/functions/discordancia_referencia.R` (`rangos_discordancia()`,
`ajustar_discordancia_version()`). El exploratorio 70 ahora usa esas mismas funciones
(se sacó su copia en línea). Se volvió a correr con el helper y su
`discordancia_hek_vs_max_comparativa.tsv` sale idéntica byte a byte.

- Promotores de alta confianza activos en HEK293 (`hek_tpm > 0`): 6525, los mismos con las dos referencias.
- `dif_signed = rr - re` (positivo = el reportero sobreestima); `re` con rango promedio para
  empates con las dos referencias.
- `dif_signed ~ avg_rank + rep + característica`, errores robustos agrupados por promotor.

**Reproducción:** los 201 valores (β, IC inferior, IC superior × característica × referencia) de
`figures/exploratorio_discordancia_hek/discordancia_hek_vs_max_comparativa.tsv` se reproducen con
max |dif| = 2.8e-17. El script se detiene si la diferencia es mayor que 1e-12.

La referencia "máximo" usa rango promedio para empates, y `discordancia_features` usa
`row_number()`. Para estas cuatro características la diferencia con `discordancia_features` está por debajo de 1e-5
en β e IC (en tres decimales son idénticos).

## Números de los paneles

Una observación por promotor (promedio de sus réplicas), dibujada como violín + boxplot angosto
sin outliers, igual que el panel C de discordancia_remap_ora. Mediana [IQR] de dif_signed; β e IC 95% del modelo.

| Panel | Característica | Referencia | n sin / con | Mediana sin [IQR] | Mediana con [IQR] | β [IC 95%] | FDR |
|---|---|---|---|---|---|---|---|
| A | TATA-box | Máximo FANTOM5 | 6109 / 416 | -0.006 [-0.246, 0.222] | -0.059 [-0.345, 0.092] | -0.068 [-0.107, -0.030] | 1.1e-3 |
| A | TATA-box | HEK293 | 6109 / 416 | -0.019 [-0.246, 0.205] | 0.014 [-0.136, 0.279] | 0.101 [0.067, 0.135] | 3.9e-8 |
| B | Alta especificidad tisular | Máximo FANTOM5 | 5864 / 712 | -0.004 [-0.234, 0.220] | -0.119 [-0.408, 0.164] | -0.101 [-0.133, -0.070] | 7.2e-10 |
| B | Alta especificidad tisular | HEK293 | 5864 / 712 | -0.026 [-0.251, 0.191] | 0.110 [-0.111, 0.356] | 0.148 [0.120, 0.177] | 8.0e-24 |
| C | TCT | Máximo FANTOM5 | 5199 / 1326 | -0.008 [-0.244, 0.220] | -0.028 [-0.284, 0.200] | -0.030 [-0.051, -0.009] | 8.1e-3 |
| C | TCT | HEK293 | 5199 / 1326 | -0.006 [-0.229, 0.228] | -0.046 [-0.288, 0.151] | -0.058 [-0.078, -0.038] | 8.0e-8 |
| D | CCAAT | Máximo FANTOM5 | 5114 / 1411 | -0.027 [-0.273, 0.199] | 0.044 [-0.184, 0.284] | 0.085 [0.064, 0.106] | 1.5e-14 |
| D | CCAAT | HEK293 | 5114 / 1411 | -0.026 [-0.255, 0.191] | 0.031 [-0.189, 0.263] | 0.076 [0.055, 0.096] | 2.5e-12 |

FDR: BH de cada referencia sobre su conjunto de características, igual que en el exploratorio 70.
En "Alta especificidad tisular", "sin" son los terciles 1 y 2 de Gini, porque es la misma
binaria que usa el modelo. TATA-box y Alta especificidad tisular cambian de signo al cambiar de
referencia; CCAAT conserva signo y magnitud; TCT conserva el signo y con HEK293 el efecto casi se duplica.

## Control de sentido (punto 3)

Para cada característica y referencia se comparó el signo de (mediana con − mediana sin) con el
signo del β. **Coincide en los 8 casos**, así que los cuatro paneles quedan con el formato de
distribuciones (no hizo falta pasar ninguno a discordancia media por rango de actividad):

| Característica | Referencia | Δ medianas | Δ medias | β |
|---|---|---|---|---|
| TATA-box | Máximo FANTOM5 | -0.053 | -0.078 | -0.068 |
| TATA-box | HEK293 | +0.033 | +0.084 | +0.101 |
| Alta especificidad tisular | Máximo FANTOM5 | -0.115 | -0.103 | -0.101 |
| Alta especificidad tisular | HEK293 | +0.136 | +0.140 | +0.148 |
| CCAAT | Máximo FANTOM5 | +0.072 | +0.081 | +0.085 |
| CCAAT | HEK293 | +0.056 | +0.070 | +0.076 |
| TCT | Máximo FANTOM5 | -0.020 | -0.030 | -0.030 |
| TCT | HEK293 | -0.040 | -0.059 | -0.058 |

El caso más débil es TATA-box con HEK293: el sentido coincide, pero el corrimiento de la mediana
(+0.033) es un tercio del β (+0.101), y la mediana de "con" queda casi en cero. Ese corrimiento
es el que se ve en el panel. El panel alternativo sigue implementado en el script
(`panel_rango()`) y se activa solo si el control falla.

## Archivos

- `discordancia_referencia_endogena.{jpg,pdf}`: figura completa (A-D, 2x2).
- `panel_a_tata`, `panel_b_alta_especificidad`, `panel_c_tct`, `panel_d_ccaat` (`.jpg` y `.pdf`): paneles sueltos.
- `coeficientes.tsv`, `distribuciones.tsv`, `control_sentido.tsv`.
