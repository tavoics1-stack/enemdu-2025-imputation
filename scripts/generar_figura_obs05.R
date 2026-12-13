# Regenera la figura desde el CSV agregado de recuperación por categoría.

library(grid)

generar_figura <- function(archivo_datos, salida) {
  mecanismos <- c("MCAR", "MAR", "MNAR")
  tasas <- c(10L, 20L, 30L)
  metodos <- c("MICE_POLR", "MISSFOREST")
  nombres_metodos <- c("MICE-polr", "missForest")
  metricas <- c("recall_le20", "recall_21_39", "recall_ge40", "ge40_saldo")
  categorias <- c("\u226420 h", "21\u201339 h", "\u226540 h")
  colores <- c("#174A73", "#AC461E")
  simbolos <- c(16L, 15L)
  trazos <- c("solid", "dashed")
  color_ejes <- "#4C535C"
  color_texto <- "#20262D"
  color_rejilla <- "#DCE1E5"
  ancho <- 180 / 25.4
  alto <- 145 / 25.4
  ppp <- 600

  datos <- read.csv(archivo_datos,
                    colClasses = "character")
  condiciones <- paste0(rep(mecanismos, each = length(tasas)), tasas)
  grilla <- expand.grid(condicion = condiciones, metodo = metodos, metrica = metricas,
                       stringsAsFactors = FALSE)
  clave <- function(tabla) with(tabla, paste(condicion, metodo, metrica, sep = "|"))
  objetivo <- clave(grilla)
  recibidas <- clave(datos)
  stopifnot(
    identical(names(datos), c("condicion", "metodo", "metrica", "media")),
    nrow(datos) == 72L, anyDuplicated(recibidas) == 0L, setequal(recibidas, objetivo),
    capabilities("cairo"), capabilities("png")
  )
  proporcion <- as.numeric(datos$media)
  stopifnot(all(is.finite(proporcion)))
  valores <- array(proporcion[match(objetivo, recibidas)] * 100,
                    dim = c(length(tasas), length(mecanismos), length(metodos), length(metricas)),
                    dimnames = list(tasas, mecanismos, metodos, metricas))
  stopifnot(all(valores[, , , metricas[1:3]] >= 0 & valores[, , , metricas[1:3]] <= 100),
            all(valores[, , , "ge40_saldo"] > -5 & valores[, , , "ge40_saldo"] < 25))

  # Each viewport draws just one mechanism, so lines cannot cross mechanisms.
  subpanel <- function(izq, inferior, altura, indice_mecanismo, nombre_metrica,
                       marcas_y, limites_y, mostrar_y, mostrar_x, referencia_cero = FALSE) {
    pushViewport(viewport(x = izq, y = inferior, width = 0.24, height = altura,
                          just = c("left", "bottom"), xscale = c(7, 33),
                          yscale = limites_y, gp = gpar(fontfamily = "Arial")))
    on.exit(popViewport())

    y_nativo <- unit(marcas_y, "native")
    grid.segments(x0 = unit(0, "npc"), x1 = unit(1, "npc"), y0 = y_nativo, y1 = y_nativo,
                  gp = gpar(col = color_rejilla, lwd = 0.55))
    if (referencia_cero) {
      grid.lines(unit(c(0, 1), "npc"), unit(c(0, 0), "native"),
                 gp = gpar(col = "#727A82", lwd = 0.95))
    }
    grid.lines(c(0, 1), c(0, 0), gp = gpar(col = color_ejes, lwd = 0.65))
    grid.lines(c(0, 0), c(0, 1), gp = gpar(col = color_ejes, lwd = 0.65))
    grid.segments(x0 = unit(0, "npc"), x1 = unit(-2.2, "pt"), y0 = y_nativo, y1 = y_nativo,
                  gp = gpar(col = color_ejes, lwd = 0.65))
    if (mostrar_y) {
      grid.text(marcas_y, x = unit(-5.3, "pt"), y = y_nativo, just = "right",
                gp = gpar(col = color_texto, fontsize = 8))
    }
    x_nativo <- unit(tasas, "native")
    grid.segments(x0 = x_nativo, x1 = x_nativo, y0 = unit(0, "npc"), y1 = unit(-2.4, "pt"),
                  gp = gpar(col = color_ejes, lwd = 0.65))
    if (mostrar_x) {
      grid.text(tasas, x = x_nativo, y = unit(-5.7, "pt"), just = "top",
                gp = gpar(col = color_texto, fontsize = 8))
    }
    for (j in seq_along(metodos)) {
      y <- unit(valores[, indice_mecanismo, j, nombre_metrica], "native")
      grid.lines(x_nativo, y, gp = gpar(col = colores[j], lwd = 1.4, lty = trazos[j]))
      grid.points(x_nativo, y, pch = simbolos[j], size = unit(1.65, "mm"),
                  gp = gpar(col = colores[j], fill = colores[j]))
    }
  }

  dibujar <- function() {
    grid.newpage()
    pushViewport(viewport(gp = gpar(fontfamily = "Arial", col = color_texto)))
    on.exit(popViewport())
    grid.rect(gp = gpar(fill = "white", col = NA))

    # Common legend.
    for (j in seq_along(metodos)) {
      x <- c(0.300, 0.545)[j]
      grid.lines(c(x, x + 0.063), rep(0.957, 2),
                 gp = gpar(col = colores[j], lwd = 1.4, lty = trazos[j]))
      grid.points(x + 0.0315, 0.957, pch = simbolos[j], size = unit(1.65, "mm"),
                  gp = gpar(col = colores[j], fill = colores[j]))
      grid.text(nombres_metodos[j], x = x + 0.074, y = 0.957, just = "left",
                gp = gpar(fontsize = 9.2))
    }

    izquierdas <- c(0.170, 0.443, 0.716)
    bases <- c(0.693, 0.537, 0.381)
    altura_a <- 0.127
    titulo <- gpar(fontface = "bold", fontsize = 11.1)
    columna <- gpar(fontface = "bold", fontsize = 9.2)
    grid.text("A. Recuperaci\u00f3n por categor\u00eda", x = 0.034, y = 0.896,
              just = "left", gp = titulo)
    grid.text("Recall (%)", x = 0.035, y = 0.60, rot = 90, gp = gpar(fontsize = 9.1))
    for (i in seq_along(mecanismos)) {
      grid.text(mecanismos[i], x = izquierdas[i] + 0.12, y = 0.853, gp = columna)
    }
    for (k in seq_along(categorias)) {
      grid.text(categorias[k], x = 0.116, y = bases[k] + altura_a / 2, just = "right",
                gp = gpar(fontsize = 8.5, fontface = "bold"))
      for (i in seq_along(mecanismos)) {
        subpanel(izquierdas[i], bases[k], altura_a, i, metricas[k], c(0, 50, 100),
                 c(0, 100), mostrar_y = (i == 1L), mostrar_x = (k == 3L))
      }
    }

    grid.text("B. Saldo de asignaciones hacia \u226540 horas", x = 0.034, y = 0.295,
              just = "left", gp = titulo)
    grid.text("Saldo (pp)", x = 0.035, y = 0.158, rot = 90, gp = gpar(fontsize = 9.1))
    for (i in seq_along(mecanismos)) {
      grid.text(mecanismos[i], x = izquierdas[i] + 0.12, y = 0.257, gp = columna)
      subpanel(izquierdas[i], 0.088, 0.141, i, "ge40_saldo", seq(-5, 25, 5), c(-5, 25),
               mostrar_y = (i == 1L), mostrar_x = TRUE, referencia_cero = TRUE)
    }
    grid.text("Ausencia objetivo (%)", x = 0.563, y = 0.025, gp = gpar(fontsize = 9.1))
  }

  exportar <- function(abrir) {
    abrir()
    on.exit(invisible(dev.off()))
    dibujar()
  }
  exportar(function() cairo_pdf(file.path(salida, "FIGURA_OBS05.pdf"),
                                width = ancho, height = alto, family = "Arial", bg = "white"))
  exportar(function() png(file.path(salida, "FIGURA_OBS05.png"), type = "cairo",
                          width = round(ancho * ppp), height = round(alto * ppp),
                          units = "px", res = ppp, bg = "white"))
  invisible(valores)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) {
    stop("Uso: Rscript --vanilla scripts/generar_figura_obs05.R datos_csv salida_nueva", call. = FALSE)
  }
  datos <- normalizePath(args[1L], mustWork = TRUE)
  destino <- args[2L]
  if (file.exists(destino) || !dir.create(destino, recursive = FALSE)) {
    stop("La salida debe ser un directorio nuevo con carpeta padre existente", call. = FALSE)
  }
  generar_figura(datos, destino)
}
