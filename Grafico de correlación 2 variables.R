# ==========================================================================
# Gráfico de correlación entre dos variables
# ==========================================================================
# Autor: Dr. José Juan Torres Martínez
# Docente de Ciencias Químicas
# Universidad Autónoma de San Luis Potosí (UASLP)
# México
#
# Material académico para estudiantes
#
# Descripción: Análisis de correlación entre biomasa y una segunda variable, con gráfico en R.
# ==========================================================================


# Cargar las librerías necesarias
library(ggplot2)
library(tidyr)
library(dplyr)
library(scales)

# Preparación de datos
datos_biomasa <- data.frame(
  Dias = 0:12,
  B1 = c(0.0009, 0.0038, 0.0041, 0.0032, 0.0052, 0.0046, 0.0054, 0.0067, 0.0081, 0.0091, 0.0101, 0.012, 0.0108),
  B2 = c(0.0032, 0.0037, 0.0046, 0.0052, 0.0055, 0.0062, 0.0066, 0.0077, 0.0084, 0.01, 0.0111, 0.012, 0.0115),
  B3 = c(0.0044, 0.0035, 0.0036, 0.0046, 0.0037, 0.0043, 0.0053, 0.0086, 0.0081, 0.0101, 0.0116, 0.0115, 0.0142),
  OD1 = c(0.1, 0.13, 0.147666667, 0.134333333, 0.149, 0.163666667, 0.175666667,
          0.240666667, 0.236, 0.255666667, 0.269666667, 0.286, 0.287333333),
  OD2 = c(0.1, 0.128, 0.134333333, 0.174333333, 0.202666667, 0.206666667,
          0.222666667, 0.284, 0.278666667, 0.275666667, 0.293, 0.279333333, 0.261666667),
  OD3 = c(0.1, 0.099666667, 0.119, 0.119, 0.134, 0.141333333, 0.178666667,
          0.186, 0.238666667, 0.270666667, 0.315, 0.342, 0.378666667)
)

# Transformar datos a formato largo
datos_correlacion <- datos_biomasa %>%
  pivot_longer(cols = c(B1, B2, B3), names_to = "Biomasa_Rep", values_to = "Biomasa") %>%
  pivot_longer(cols = c(OD1, OD2, OD3), names_to = "OD_Rep", values_to = "OD") %>%
  filter(substr(Biomasa_Rep, 2, 2) == substr(OD_Rep, 3, 3)) %>%
  mutate(
    Réplica = factor(substr(Biomasa_Rep, 2, 2), levels = 1:3, labels = paste0("R", 1:3)),
    Biomasa = as.numeric(Biomasa),
    OD = as.numeric(OD)
  ) %>%
  dplyr::select(Dias, Biomasa, OD, Réplica)

# Calcular el modelo lineal para la correlación
modelo_correlacion <- lm(Biomasa ~ OD, data = datos_correlacion)
summary_modelo <- summary(modelo_correlacion)
r_squared <- summary_modelo$r.squared
pendiente <- coef(modelo_correlacion)[2]
intercepto <- coef(modelo_correlacion)[1]
signo_int <- ifelse(intercepto < 0, "-", "+")
ecuacion <- sprintf("y = %.4fx %s %.4f", pendiente, signo_int, abs(intercepto))
prueba_cor <- cor.test(datos_correlacion$OD, datos_correlacion$Biomasa)
r_pearson <- unname(prueba_cor$estimate)
p_valor <- prueba_cor$p.value

etiqueta_eq <- sprintf(
  "italic(y) == %.4f * italic(x) %s %.4f",
  pendiente, signo_int, abs(intercepto)
)
etiqueta_r2 <- sprintf(
  "italic(R)^2 == %.4f * ',' ~ italic(r) == %.3f * ',' ~ italic(p) %s",
  r_squared, r_pearson,
  ifelse(p_valor < 0.001, "< 0.001", sprintf("== %.3f", p_valor))
)

# Encontrar los límites para los ejes con un margen
margen_x <- (max(datos_correlacion$OD) - min(datos_correlacion$OD)) * 0.05
margen_y <- (max(datos_correlacion$Biomasa) - min(datos_correlacion$Biomasa)) * 0.06
limites_x <- c(min(datos_correlacion$OD) - margen_x, max(datos_correlacion$OD) + margen_x)
limites_y <- c(min(datos_correlacion$Biomasa) - margen_y, max(datos_correlacion$Biomasa) + margen_y)

# Gráfico de correlación (estilo EVA-01)
grafico <- ggplot(datos_correlacion, aes(x = OD, y = Biomasa)) +
  geom_smooth(
    method = "lm", formula = y ~ x, se = TRUE,
    fill = "#C5B4E3", alpha = 0.35, color = "#FF1493", linewidth = 1.1
  ) +
  geom_point(
    aes(fill = Réplica),
    shape = 21, color = "#1A1A1A", size = 3, stroke = 0.6, alpha = 0.9
  ) +
  annotate(
    "text",
    x = min(datos_correlacion$OD) + margen_x * 0.4,
    y = max(datos_correlacion$Biomasa) - margen_y * 0.2,
    label = etiqueta_eq,
    parse = TRUE,
    hjust = 0, vjust = 1, size = 4, color = "#5E4396"
  ) +
  annotate(
    "text",
    x = min(datos_correlacion$OD) + margen_x * 0.4,
    y = max(datos_correlacion$Biomasa) - margen_y * 2.1,
    label = etiqueta_r2,
    parse = TRUE,
    hjust = 0, vjust = 1, size = 4, color = "#5E4396"
  ) +
  scale_fill_manual(
    name = "Réplica",
    values = c("R1" = "#90EE90", "R2" = "#8E7CC3", "R3" = "#FF9F1C")
  ) +
  scale_x_continuous(limits = limites_x, expand = c(0, 0)) +
  scale_y_continuous(limits = limites_y, expand = c(0, 0)) +
  labs(
    title = "Correlación entre densidad óptica y biomasa seca",
    subtitle = bquote("Regresión lineal ordinaria con IC al 95% (" * italic(n) == .(nrow(datos_correlacion)) * ")"),
    x = expression("Densidad óptica (" * OD[600] * ")"),
    y = expression("Biomasa seca (g L"^{-1} * ")")
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14,
                              color = "#1A1A1A", margin = margin(b = 4)),
    plot.subtitle = element_text(hjust = 0.5, size = 10.5,
                                 color = "#4A4A4A", margin = margin(b = 10)),
    axis.title = element_text(face = "bold", size = 11.5, color = "#1A1A1A"),
    axis.text = element_text(size = 10.5, color = "#1A1A1A"),
    axis.line = element_line(color = "#1A1A1A", linewidth = 0.6),
    axis.ticks = element_line(color = "#1A1A1A", linewidth = 0.5),
    panel.grid.major = element_line(color = "#D8D8D8", linetype = "dotted",
                                    linewidth = 0.5),
    panel.grid.minor = element_blank(),
    legend.position = "top",
    legend.title = element_text(face = "bold", size = 10.5, color = "#1A1A1A"),
    legend.text = element_text(size = 10, color = "#1A1A1A"),
    legend.background = element_blank(),
    legend.key = element_blank(),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(14, 16, 12, 12)
  )

# Mostrar el gráfico
print(grafico)

# Exportación
ggsave("correlacion_OD_biomasa.png", plot = grafico,
       width = 16, height = 11, units = "cm",
       dpi = 300, bg = "white")

# --------------------------------------------------------------------------
# Interpretación: Correlación entre Densidad Óptica y Biomasa Seca
# --------------------------------------------------------------------------
# - Eje X: Densidad Óptica (OD) medida a 600 nm. La densidad óptica es una medida de
#   absorbancia: cuánta luz absorbe el cultivo. Es adimensional, es decir, no tiene
#   unidades: es un número sin unidad. El '600 nm' no es la unidad del eje, sino la
#   longitud de onda de la luz con la que se midió la absorbancia.
# - Eje Y: Biomasa Seca, en gramos por litro (g/L). Es el peso seco de las células
#   (biomasa) contenido en un litro de cultivo. Cada punto es una medición de un día
#   y una réplica (R1, R2 o R3, por color).
# - Lo que se aprecia: los puntos suben de izquierda a derecha formando una nube
#   alargada y bastante ordenada alrededor de una línea recta roja. Eso significa
#   que cuando la densidad óptica es mayor, la biomasa seca también es mayor. La
#   línea roja es la recta de regresión lineal ajustada a los datos y la banda
#   rosada alrededor es su intervalo de confianza. El ajuste da un R² de aprox.
#   0.89: es decir, alrededor del 89% de la variación de la biomasa se explica por
#   la densidad óptica. La ecuación anotada en el gráfico (y = 0.0405x - 0.0013)
#   dice que por cada unidad que sube la OD, la biomasa sube aprox. 0.0405 g/L.
# - Qué significa: la densidad óptica y la biomasa seca están fuertemente
#   relacionadas de forma lineal. En la práctica, esto permite estimar la biomasa de
#   un cultivo midiendo solo la densidad óptica, que es rápida y no destruye la
#   muestra, en lugar de secar y pesar la biomasa cada vez. Eso sí: correlación no
#   es lo mismo que causalidad; la recta describe cómo varían juntas, no que una
#   cause a la otra.

# --------------------------------------------------------------------------
# Qué aprendimos
# --------------------------------------------------------------------------
# - Qué es la densidad óptica (OD): una medida adimensional de absorbancia. El número
#   600 nm indica la longitud de onda de la medición, no una unidad del eje.
# - Cómo leer un gráfico de correlación: cada punto es una pareja de valores (OD y
#   biomasa) del mismo día y réplica; si los puntos suben juntos, hay correlación
#   positiva.
# - Qué es el R²: un número entre 0 y 1 que dice qué tan bien la recta resume la
#   relación. Aquí R² es aprox. 0.89, una relación fuerte: la OD predice bien la
#   biomasa.
# - Que la ecuación de la recta sirve para predecir: con la OD medida se puede
#   estimar la biomasa seca (en g/L) sin pesar la muestra.
