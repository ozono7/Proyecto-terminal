# ==========================================================================
# Concentración de lípidos neutros por tratamiento
# ==========================================================================
# Autor: Dr. José Juan Torres Martínez
# Docente de Ciencias Químicas
# Universidad Autónoma de San Luis Potosí (UASLP)
# México
#
# Material académico para estudiantes
#
# Descripción: Análisis estadístico (prueba de Dunnett) y gráfico de la concentración de lípidos neutros por tratamiento.
# ==========================================================================


# 1. CARGAR PAQUETES Y DATOS
# ----------------------------------
library(tidyverse)
library(multcomp)

# Datos originales de concentración de lípidos neutros
datos_lipidos_neutros_raw <- data.frame(
  Tratamiento = c("Control", "-50%", "50%", "100%"),
  rep1_1 = c(0.192340172, 1.523091412, 1.832284179, 0.137062769),
  rep1_2 = c(0.466265326, 1.239003919, 2.41454331, 0.127472955),
  rep1_3 = c(0.466265326, 3.072862545, 2.049185725, 0.184582442),
  rep2_1 = c(0.386397923, 3.809560615, 0.012652829, 0.782929559),
  rep2_2 = c(0.386397923, 3.629901898, 0.207998763, 0.519767898),
  rep2_3 = c(0.512868957, 3.503831631, 0.272923233, 0.4853877),
  rep3_1 = c(0.757938791, 1.513072204, 1.127790707, 0.887358336),
  rep3_2 = c(0.240346493, 2.128280217, 0.232817774, 0.554892379),
  rep3_3 = c(0.264163582, 1.111530964, 0.240432372, 1.110071022)
)

# ----------------------------------
# 2. PREPARACIÓN DE DATOS (VERSIÓN CORREGIDA)
# ----------------------------------
# Cada repetición biológica (rep1, rep2, rep3) tiene 3 subrepeticiones técnicas
# (_1, _2, _3): son tres mediciones de la misma repetición, no 9 repeticiones
# independientes. Contarlas como independientes sería pseudorreplicación
# (Hurlbert 1984, Ecol. Monogr. 54:187-211): se inflan los grados de libertad
# y el ANOVA da significativo con demasiada facilidad. Por eso primero se
# promedia cada grupo de 3 subrepeticiones y el ANOVA y la prueba de Dunnett
# usan n = 3 repeticiones biológicas por tratamiento, igual que en los demás
# archivos. Los datos originales completos se conservan arriba, en
# datos_lipidos_neutros_raw.
datos_lipidos_neutros_long <- datos_lipidos_neutros_raw %>%
  pivot_longer(-Tratamiento,
               names_to = c("Repeticion", "Subrep"),
               names_sep = "_",
               values_to = "Concentracion_lipidos") %>%
  group_by(Tratamiento, Repeticion) %>%
  summarise(Concentracion_lipidos = mean(Concentracion_lipidos), .groups = "drop") %>%
  mutate(
    Tratamiento = factor(Tratamiento, 
                         levels = c("Control", "-50%", "50%", "100%"),
                         labels = c("Control", "Reducción 50%", "Aumento 50%", "Aumento 100%"))
  )

# ----------------------------------
# 3. ANÁLISIS ESTADÍSTICO
# ----------------------------------
dunnett_resultados <- datos_lipidos_neutros_long %>%
  mutate(Tratamiento = relevel(Tratamiento, ref = "Control")) %>%
  {
    modelo <- aov(Concentracion_lipidos ~ Tratamiento, data = .)
    dunnett <- glht(modelo, linfct = mcp(Tratamiento = "Dunnett"))
    resumen <- summary(dunnett)
    
    data.frame(
      contrast = names(coef(dunnett)),
      estimate = as.numeric(coef(dunnett)),
      p.value = as.numeric(resumen$test$pvalues),
      stringsAsFactors = FALSE
    )
  } %>%
  mutate(
    contrast = str_remove(contrast, " - Control"),
    p.adj = p.value,
    p.adj.signif = case_when(
      p.adj > 0.05 ~ "ns",
      p.adj <= 0.05 & p.adj > 0.01 ~ "*",
      p.adj <= 0.01 & p.adj > 0.001 ~ "**",
      p.adj <= 0.001 ~ "***"
    )
  )

# Preparar datos para gráfico
datos_resumen_lipidos_neutros <- datos_lipidos_neutros_long %>%
  group_by(Tratamiento) %>%
  summarise(
    Media_lipidos = mean(Concentracion_lipidos),
    DE_lipidos = sd(Concentracion_lipidos),
    n = n(),
    .groups = "drop"
  )

resultados_grafico <- datos_resumen_lipidos_neutros %>%
  filter(Tratamiento != "Control") %>%
  left_join(dunnett_resultados, by = c("Tratamiento" = "contrast")) %>%
  mutate(y.position = Media_lipidos + DE_lipidos + 0.5)

# ----------------------------------
# 4. GRÁFICO CON LEYENDA (ESTILO EVA-01)
# ----------------------------------
paleta_eva01 <- c(
  "Control"       = "#90EE90",
  "Reducción 50%" = "#8E7CC3",
  "Aumento 50%"   = "#FF1493",
  "Aumento 100%"  = "#FF9F1C"
)

grafico_final_leyenda <- ggplot(
  datos_resumen_lipidos_neutros,
  aes(x = Tratamiento, y = Media_lipidos, fill = Tratamiento)
) +
  geom_bar(
    stat = "identity", color = "#1A1A1A", linewidth = 0.6,
    position = position_dodge(), width = 0.62
  ) +
  geom_errorbar(
    aes(
      ymin = pmax(Media_lipidos - DE_lipidos, 0),
      ymax = Media_lipidos + DE_lipidos
    ),
    width = 0.22,
    position = position_dodge(0.62),
    linewidth = 0.75,
    color = "#1A1A1A"
  ) +
  scale_fill_manual(values = paleta_eva01, name = "Tratamientos:") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  geom_text(
    data = resultados_grafico %>% filter(!is.na(p.adj.signif)),
    aes(x = Tratamiento, y = y.position, label = p.adj.signif),
    size = 5.2, fontface = "bold", color = "#5E4396",
    position = position_dodge(width = 0.62)
  ) +
  guides(fill = guide_legend(nrow = 1)) +
  labs(
    title = "Concentración de lípidos neutros por tratamiento",
    subtitle = expression("Media \u00b1 DE (" * italic(n) == 3 * " réplicas biológicas); prueba de Dunnett frente al control"),
    x = NULL,
    y = expression("Concentración de lípidos neutros (mg L"^{-1} * ")")
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title.position = "plot",
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16,
                              color = "#1A1A1A", margin = margin(b = 4)),
    plot.subtitle = element_text(hjust = 0.5, size = 11,
                                 color = "#4A4A4A", margin = margin(b = 12)),
    axis.title.y = element_text(face = "bold", size = 12.5, color = "#1A1A1A"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 11.5, color = "#1A1A1A"),
    axis.line = element_line(color = "#1A1A1A", linewidth = 0.6),
    axis.ticks.y = element_line(color = "#1A1A1A", linewidth = 0.5),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 11.5, color = "#1A1A1A"),
    legend.text = element_text(size = 11, color = "#1A1A1A"),
    legend.background = element_blank(),
    legend.key = element_blank(),
    panel.grid.major.y = element_line(color = "#D8D8D8", linetype = "dotted",
                                      linewidth = 0.5),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(16, 18, 14, 14)
  )

# Mostrar gráfico
print(grafico_final_leyenda)

# Exportar en alta calidad
ggsave("concentracion_lipidos_neutros.png", plot = grafico_final_leyenda,
       dpi = 300, bg = "white",
       width = 8, height = 6, units = "in")

# --------------------------------------------------------------------------
# Interpretación: Concentración de Lípidos Neutros
# --------------------------------------------------------------------------
# - Eje X: Tratamiento (Control, Reducción 50%, Aumento 50% y Aumento 100%). Es una
#   variable categórica, sin unidades: cada barra es un tratamiento distinto. Ojo:
#   en este gráfico las etiquetas del eje X están ocultas a propósito y los
#   tratamientos se identifican por el color de cada barra y por la leyenda de abajo.
# - Eje Y: Concentración de Lípidos Neutros, en miligramos por litro (mg/L). La
#   altura de cada barra es la media de las repeticiones de ese tratamiento. La
#   línea vertical que cruza cada barra es la barra de error: muestra la desviación
#   estándar (DE), es decir, cuánto variaron las repeticiones alrededor de la media.
#   También está en mg/L, igual que el eje Y.
# - Lo que se aprecia: la barra más alta es la de Reducción 50% (media de aprox.
#   2.39 mg/L) y la más baja es el Control (media de aprox. 0.41 mg/L). Aumento 50%
#   queda en aprox. 0.93 mg/L y Aumento 100% en aprox. 0.53 mg/L. La barra de error
#   de Reducción 50% es muy grande: dentro de ese tratamiento las medias de las
#   3 repeticiones variaron mucho entre sí (de aprox. 1.58 a 3.65 mg/L).
# - Qué significa: en promedio, el tratamiento de Reducción 50% acumuló más lípidos
#   neutros que el control y que los demás tratamientos. Pero como la variación
#   entre repeticiones es grande, la media sola no basta para concluir: hay que
#   mirar los símbolos sobre cada barra, que son el resultado de la prueba de
#   Dunnett, que compara cada tratamiento contra el Control (ns = sin diferencia
#   significativa, p > 0.05; * p ≤ 0.05; ** p ≤ 0.01; *** p ≤ 0.001). Con n = 3
#   repeticiones biológicas por tratamiento, solo Reducción 50% difiere del
#   Control de forma significativa (p ≈ 0.034, *); Aumento 50% y Aumento 100% no
#   difieren del Control. La sección 'LEYENDA DE ANÁLISIS ESTADÍSTICO' al final
#   del script explica estos símbolos.


# ----------------------------------
# 5 LEYENDA DE ANÁLISIS ESTADÍSTICO
# ----------------------------------
cat("
ANÁLISIS ESTADÍSTICO
---------------------------------
Método: ANOVA unidireccional + prueba de Dunnett
Comparación: Cada tratamiento vs Control
n: 3 repeticiones biológicas por tratamiento (media de 3 subrepeticiones técnicas)

NIVELES DE SIGNIFICANCIA:
ns  = no significativo (p > 0.05)
* = p ≤ 0.05
** = p ≤ 0.01
*** = p ≤ 0.001
")

# --------------------------------------------------------------------------
# Qué aprendimos
# --------------------------------------------------------------------------
# - Cómo leer un gráfico de barras con media y desviación estándar: la altura de la
#   barra es el promedio de las repeticiones y la barra de error indica cuánto se
#   dispersaron esas repeticiones.
# - Que el eje X puede ser categórico (tratamientos) y no tener unidades, mientras
#   que el eje Y sí las tiene: aquí, miligramos por litro (mg/L).
# - Que en este gráfico los tratamientos no se leen en el eje X, sino en la leyenda
#   de colores de abajo, porque las etiquetas del eje X están ocultas.
# - Que una media alta con una barra de error grande es menos confiable, y por eso se
#   usa la prueba de Dunnett para comparar cada tratamiento contra el control antes
#   de sacar conclusiones.
# - Que las subrepeticiones técnicas no son repeticiones independientes: tres
#   mediciones de la misma repetición se promedian en un solo valor antes del
#   ANOVA, para no inflar la significancia (pseudorreplicación). Aquí el ANOVA
#   usa n = 3 por tratamiento, como en los demás análisis.
