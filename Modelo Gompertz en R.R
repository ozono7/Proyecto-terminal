# ==========================================================================
# Análisis de crecimiento microbiano con modelo Gompertz
# ==========================================================================
# Autor: Dr. José Juan Torres Martínez
# Docente de Ciencias Químicas
# Universidad Autónoma de San Luis Potosí (UASLP)
# México
#
# Material académico para estudiantes
#
# Descripción: Ajuste del modelo de Gompertz a datos de crecimiento microbiano (densidad óptica a 750 nm).
# ==========================================================================


# SECCIÓN 1: CONFIGURACIÓN INICIAL
# ====================================================

# Instalar y cargar paquetes necesarios
# -----------------------------------
# pacman: Para gestión eficiente de paquetes
# ggplot2: Para visualización gráfica
# tidyr/dplyr: Para manipulación de datos
# minpack.lm: Para ajuste de modelos no lineales
# scales/broom: Para tratamiento de datos y resultados
if (!require("pacman")) install.packages("pacman")
pacman::p_load(ggplot2, tidyr, dplyr, minpack.lm, scales, broom)

# ====================================================
# SECCIÓN 2: PREPARACIÓN DE DATOS
# ====================================================

# Definición de datos experimentales
# ---------------------------------
# Datos de Densidad Óptica (OD) medidos a 750 nm
# Tres réplicas (OD1, OD2, OD3) durante 13 días (0-12)
datos <- data.frame(
  Dias = 0:12,
  OD1 = c(0.1, 0.13, 0.147666667, 0.134333333, 0.149, 0.163666667, 0.175666667, 
          0.240666667, 0.236, 0.255666667, 0.269666667, 0.286, 0.287333333),
  OD2 = c(0.1, 0.128, 0.134333333, 0.174333333, 0.202666667, 0.206666667, 
          0.222666667, 0.284, 0.278666667, 0.275666667, 0.293, 0.279333333, 0.261666667),
  OD3 = c(0.1, 0.099666667, 0.119, 0.119, 0.134, 0.141333333, 0.178666667, 
          0.186, 0.238666667, 0.270666667, 0.315, 0.342, 0.378666667)
)

# Transformación de datos a formato largo
# --------------------------------------
# pivot_longer: Convierte datos de ancho a largo
# mutate: Calcula horas (24*Dias) y log(N/N0)
# filter: Elimina valores NA si existen
datos_largos <- datos %>%
  pivot_longer(cols = starts_with("OD"), names_to = "Réplica", values_to = "OD") %>%
  mutate(Horas = Dias * 24) %>%
  filter(!is.na(OD))

# Valor inicial de OD (N0)
# ------------------------
# Se toma el valor de OD en tiempo 0 como referencia
OD0 <- 0.1  # Valor común a las tres réplicas en t=0

# Cálculo de log(N/N0)
# --------------------
# log(N/N0) representa el crecimiento logarítmico relativo
datos_largos <- datos_largos %>%
  mutate(log_NN0 = ifelse(OD > 0, log(OD / OD0), NA))

# Resumen estadístico
# -------------------
# Calcula media y desviación estándar para cada tiempo
resumen <- datos_largos %>%
  group_by(Horas) %>%
  summarise(
    Media_logNN0 = mean(log_NN0, na.rm = TRUE),
    DE = sd(log_NN0, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(!is.na(Media_logNN0))

# ====================================================
# SECCIÓN 3: MODELO GOMPERTZ
# ====================================================

# Función del modelo Gompertz
# ---------------------------
# Parámetros:
# t: tiempo
# A: Asíntota (máximo crecimiento posible)
# μ: Tasa máxima de crecimiento (μ_m de Zwietering et al. 1990, ver abajo)
# λ: Tiempo de latencia (retraso antes del crecimiento)
#
# Forma modificada de Gompertz (Zwietering et al. 1990, Appl. Environ.
# Microbiol. 56:1875-1881): y = A * exp(-exp((μ*e/A)*(λ - t) + 1)). En esta
# parametrización μ es directamente la tasa máxima de crecimiento: es la
# pendiente de la tangente a la curva en su punto de inflexión, donde y = A/e.
# Por eso μ_max = μ, sin multiplicar por A/e: la fórmula μ*A/e corresponde al
# Gompertz original (y = a*exp(-exp(b - c*t))), que es otra parametrización y
# no es la que usa este script.
gompertz_logNN0 <- function(t, A, mu, lambda) {
  A * exp(-exp((mu * exp(1) / A) * (lambda - t) + 1))
}

# Ajuste del modelo no lineal
# ---------------------------
# nlsLM: Algoritmo de mínimos cuadrados
# Valores iniciales estimados a partir de los datos
set.seed(123)  # Para reproducibilidad
ajuste <- nlsLM(
  Media_logNN0 ~ gompertz_logNN0(Horas, A, mu, lambda),
  data = resumen,
  start = list(A = max(resumen$Media_logNN0, na.rm = TRUE) * 1.1, 
               mu = 0.005, 
               lambda = 10),
  control = nls.lm.control(maxiter = 500)
)

# Extracción de parámetros
# ------------------------
# params: Coeficientes del modelo ajustado
# conf_int: Intervalos de confianza al 95%
params <- coef(ajuste)
conf_int <- confint(ajuste)

# Cálculo de parámetros derivados
# -------------------------------
# A: Asíntota (capacidad máxima de crecimiento)
# μ: Tasa máxima de crecimiento (μ_m)
# λ: Tiempo de latencia
# μ_max: Tasa máxima de crecimiento. En el Gompertz modificado μ ya es la
#   tasa máxima (μ_max = μ); ver el comentario de la función gompertz_logNN0.
# td: Tiempo de duplicación (td = ln(2)/μ_max)
A <- params["A"]
mu <- params["mu"]
lambda <- params["lambda"]
mu_max <- mu
td <- log(2) / mu_max

# ====================================================
# SECCIÓN 4: RESULTADOS
# ====================================================

# Mostrar resultados en consola
# -----------------------------
# Formato: Parámetro = valor (límite inferior - límite superior)
cat("\n----------------------------------------\n")
cat("RESULTADOS DEL MODELO GOMPERTZ\n")
cat("----------------------------------------\n")
cat(sprintf("A (asíntota) = %.4f (%.4f - %.4f)\n", A, conf_int["A",1], conf_int["A",2]))
cat(sprintf("μ (tasa crecimiento) = %.4f h⁻¹ (%.4f - %.4f)\n", mu, conf_int["mu",1], conf_int["mu",2]))
# El límite inferior del IC de λ puede ser NA: se muestra "NA" solo en ese caso
lambda_inf_txt <- if (is.na(conf_int["lambda", 1])) "NA" else sprintf("%.4f", conf_int["lambda", 1])
cat(sprintf("λ (tiempo latencia) = %.4f h (%s - %.4f)\n", lambda, lambda_inf_txt, conf_int["lambda", 2]))
cat(sprintf("μ_max (tasa máxima) = %.4f h⁻¹ (%.4f - %.4f)\n", mu_max, 
            conf_int["mu",1], 
            conf_int["mu",2]))
cat(sprintf("td (tiempo duplicación) = %.4f h (%.4f - %.4f)\n", td, 
            log(2)/conf_int["mu",2], 
            log(2)/conf_int["mu",1]))
cat("----------------------------------------\n")

# ====================================================
# SECCIÓN 5: VISUALIZACIÓN (ESTILO EVA-01)
# ====================================================

# Texto con parámetros para el gráfico (expresión nativa con cursivas científicas)
param_subtitulo <- bquote(
  italic(mu) == .(sprintf("%.4f", mu)) ~ "h"^{-1} ~ "|" ~
  italic(lambda) == .(sprintf("%.1f", lambda)) ~ "h" ~ "|" ~
  italic(mu)[max] == .(sprintf("%.4f", mu_max)) ~ "h"^{-1} ~ "|" ~
  italic(t)[d] == .(sprintf("%.1f", td)) ~ "h"
)

paleta_replicas <- c(
  "OD1" = "#90EE90",
  "OD2" = "#8E7CC3",
  "OD3" = "#FF9F1C"
)

# Construcción del gráfico principal
# ---------------------------------
grafico <- ggplot() +
  # Banda de error (desviación estándar)
  geom_ribbon(
    data = resumen,
    aes(x = Horas, ymin = Media_logNN0 - DE, ymax = Media_logNN0 + DE),
    fill = "#C5B4E3", alpha = 0.35
  ) +
  # Línea de medias experimentales
  geom_line(
    data = resumen,
    aes(x = Horas, y = Media_logNN0),
    color = "#FF1493", linewidth = 0.95, linetype = "dashed"
  ) +
  # Curva de Gompertz ajustada
  geom_line(
    data = data.frame(
      Horas = seq(0, max(resumen$Horas), length.out = 300),
      log_NN0 = gompertz_logNN0(seq(0, max(resumen$Horas), length.out = 300), A, mu, lambda)
    ),
    aes(x = Horas, y = log_NN0),
    color = "#5E4396", linewidth = 1.4
  ) +
  # Puntos experimentales
  geom_point(
    data = datos_largos,
    aes(x = Horas, y = log_NN0, fill = Réplica),
    shape = 21, color = "#1A1A1A", size = 3, stroke = 0.6, alpha = 0.9, na.rm = TRUE
  ) +
  # Eje X (tiempo en horas)
  scale_x_continuous(
    breaks = seq(0, 288, by = 48),
    limits = c(0, 300),
    expand = expansion(mult = c(0.03, 0.03))
  ) +
  # Eje Y (crecimiento logarítmico)
  scale_y_continuous(
    name = expression(ln(italic(N) / italic(N)[0])),
    limits = c(0, max(c(resumen$Media_logNN0, datos_largos$log_NN0), na.rm = TRUE) * 1.12),
    expand = expansion(mult = c(0.03, 0.04))
  ) +
  # Escala de colores para réplicas
  scale_fill_manual(
    values = paleta_replicas,
    labels = c("OD1", "OD2", "OD3")
  ) +
  # Etiquetas y títulos
  labs(
    title = "Ajuste del modelo modificado de Gompertz",
    subtitle = param_subtitulo,
    x = expression("Tiempo, " * italic(t) ~ "(h)"),
    fill = "Réplica"
  ) +
  # Estilo del gráfico (EVA-01 publicación clara)
  theme_classic(base_size = 12) +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 14, color = "#1A1A1A",
                              hjust = 0.5, margin = margin(b = 4)),
    plot.subtitle = element_text(size = 10.5, color = "#4A4A4A",
                                 hjust = 0.5, margin = margin(b = 10)),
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
    plot.margin = margin(14, 18, 12, 14)
  )

# Mostrar gráfico
print(grafico)

# Guardar gráfico en archivo
# --------------------------
# Formato PNG (300 dpi)
ggsave("modelo_gompertz_final.png",
       plot = grafico,
       width = 18, height = 14, units = "cm",
       dpi = 300, bg = "white")

# --------------------------------------------------------------------------
# Interpretación: Ajuste del modelo de Gompertz
# --------------------------------------------------------------------------
# - Eje X: Tiempo, en horas (de 0 a 300 horas, es decir, de 0 a 12 días, porque cada
#   día tiene 24 horas: el script calcula Horas = Días x 24).
# - Eje Y: log(N/N0), el logaritmo natural del crecimiento relativo. N es la densidad
#   óptica (OD) medida a 750 nm en cada tiempo y N0 es la densidad óptica inicial
#   (OD = 0.1 en el tiempo 0). Es adimensional, es decir, no tiene unidades: al
#   dividir N entre N0 las unidades se cancelan y queda solo un número, y el
#   logaritmo de ese número tampoco tiene unidades. Un valor de 0 significa que el
#   cultivo está igual que al inicio; un valor de 1 significa que la OD es unas
#   2.72 veces la inicial (porque es logaritmo natural). El '750 nm' es la longitud
#   de onda con la que se midió la OD, no la unidad del eje.
# - Lo que se aprecia: los puntos de colores son las mediciones reales de las tres
#   réplicas (OD1, OD2 y OD3). La línea roja punteada es la media de las réplicas
#   en cada tiempo y la banda rosada alrededor es la desviación estándar. La curva
#   oscura continua es el modelo de Gompertz ajustado a esos datos. La forma es una
#   'S' suave: al inicio sube despacio (fase de latencia o adaptación), luego sube
#   rápido (fase exponencial) y al final se aplana (el crecimiento se detiene y se
#   llega a un máximo). El subtítulo del gráfico resume el ajuste con tres
#   parámetros: μ (mu), λ (lambda) y μ máx.
# - Qué significa: el modelo de Gompertz resume toda la curva de crecimiento en tres
#   números con sentido biológico. μ es la tasa máxima de crecimiento (μ_m), en
#   1/horas (h⁻¹): qué tan rápido crece el cultivo en su punto más rápido. Como el
#   ajuste usa el Gompertz modificado de Zwietering et al. (1990), μ ya es la
#   pendiente máxima de la curva, así que μ_max = μ ≈ 0.0051 h⁻¹ y el tiempo de
#   duplicación es td = ln(2)/μ_max ≈ 136 h. λ es el tiempo de latencia, en horas (h):
#   cuánto tarda el cultivo en empezar a crecer. La asíntota A, en las mismas
#   unidades adimensionales que el eje Y, es el crecimiento máximo que alcanza el
#   cultivo. Que la curva del modelo pase cerca de los puntos y de la línea de la
#   media indica que el modelo describe bien el crecimiento observado.

# --------------------------------------------------------------------------
# Qué aprendimos
# --------------------------------------------------------------------------
# - Qué es log(N/N0): una forma de medir el crecimiento relativo. Como es un cociente
#   entre dos densidades ópticas, no tiene unidades (es adimensional), y el valor 0
#   significa 'igual que al inicio'.
# - Cómo leer una curva de crecimiento en escala logarítmica: la forma de 'S' muestra
#   las fases de latencia, crecimiento rápido y estabilización del cultivo.
# - Qué resume el modelo de Gompertz: tres parámetros con unidades claras, μ en h⁻¹
#   (qué tan rápido crece), λ en horas (cuánto tarda en arrancar) y la asíntota A
#   (hasta cuánto crece), además del tiempo de duplicación td, en horas.
# - Que un modelo no es solo una curva bonita: sirve para comparar cultivos con
#   números (por ejemplo, cuál tiene menor latencia o mayor velocidad) en lugar de
#   comparar curvas a ojo.
# - Que en el Gompertz modificado μ es ya la tasa máxima de crecimiento, así que
#   μ_max = μ y td = ln(2)/μ: aquí μ_max es aprox. 0.0051 h⁻¹ y td aprox. 136 h.
