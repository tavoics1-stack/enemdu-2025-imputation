# 01_PREPARACION_ENEMDU_2025.R
# Preparación reproducible de la base empírica de referencia
# ENEMDU Anual 2025

# ---- Utilidades de logging y validación ----
log_con <- NULL
log_linea <- function(...) {
  texto <- paste0(..., collapse = "")
  cat(texto, "\n")
  if (!is.null(log_con) && isOpen(log_con)) {
    writeLines(texto, log_con)
    flush(log_con)
  }
}

formatear_frecuencias <- function(x) {
  paste(sprintf("%s=%s", names(x), as.integer(x)), collapse = ", ")
}

registrar_niveles <- function(datos, variables, umbral_bajo = 100L) {
  for (variable in variables) {
    frecuencias <- table(datos[[variable]], useNA = "ifany")
    log_linea("Cardinalidad ", variable, ": ", length(frecuencias))
    log_linea("Frecuencias ", variable, ": ", formatear_frecuencias(frecuencias))
    escasos <- frecuencias[frecuencias < umbral_bajo]
    if (length(escasos) > 0L) {
      log_linea(
        "ATENCIÓN - niveles de ", variable, " con frecuencia < ", umbral_bajo,
        ": ", formatear_frecuencias(escasos)
      )
    }
  }
}

ejecutar_preparacion <- function(archivo_personas, ruta_resultados, carpeta_codigo) {
  archivo_personas <- entrada_existente(archivo_personas)
  sha_fuente <- "da372d29cae3cbf8ab121c1359fa0895144a1f74b68cc38d1cc332d4a3a022c4"
  if (!requireNamespace("digest", quietly = TRUE)) {
    stop("Falta digest para comprobar el archivo del INEC.", call. = FALSE)
  }
  if (!identical(digest::digest(file = archivo_personas, algo = "sha256"), sha_fuente)) {
    stop("El archivo del INEC difiere de la edición utilizada en el estudio.", call. = FALSE)
  }
  ruta_resultados <- destino_privado_nuevo(ruta_resultados, archivo_personas, carpeta_codigo)
  archivo_log <- file.path(ruta_resultados, "preparacion_enemdu_2025.log")
  salida_frecuencias <- file.path(ruta_resultados, "frecuencias_sexo_horas.csv")
  salida_estimados <- file.path(ruta_resultados, "estimados_ponderados_referencia.csv")
  salida_rds <- file.path(ruta_resultados, "enemdu2025_base_empirica.rds")

  inicio <- Sys.time()
  advertencias <- character()
  opcion_psu_anterior <- getOption("survey.lonely.psu")

  log_con <<- file(archivo_log, open = "wt", encoding = "UTF-8")

  on.exit({
    options(survey.lonely.psu = opcion_psu_anterior)
    if (!is.null(log_con) && isOpen(log_con)) close(log_con)
    log_con <<- NULL
  }, add = TRUE)

  withCallingHandlers(
    tryCatch({
      log_linea("Inicio: ", format(inicio, "%Y-%m-%d %H:%M:%S %Z"))
      log_linea(
        "Archivo fuente: ",
        normalizePath(archivo_personas, winslash = "/", mustWork = FALSE)
      )

      # Dependencias: comprobar y registrar el fallo, nunca instalar automáticamente.
      paquetes <- c("data.table", "dplyr", "survey")
      faltan <- paquetes[!vapply(paquetes, requireNamespace, logical(1L), quietly = TRUE)]
      if (length(faltan) > 0L) {
        stop(
          "Faltan paquetes requeridos: ", paste(faltan, collapse = ", "),
          ". Instálelos manualmente antes de ejecutar este script.",
          call. = FALSE
        )
      }
      suppressPackageStartupMessages({
        library(data.table)
        library(dplyr)
        library(survey)
      })
      log_linea("VALIDACIÓN SUPERADA: dependencias requeridas disponibles.")

      if (!file.exists(archivo_personas)) {
        stop("No existe el archivo fuente autorizado: ", archivo_personas, call. = FALSE)
      }

      info_fuente <- file.info(archivo_personas)
      log_linea("Tamaño del archivo fuente (bytes): ", info_fuente$size)
      log_linea(
        "Última modificación del archivo fuente: ",
        format(info_fuente$mtime, "%Y-%m-%d %H:%M:%S %Z")
      )

      # Se preservan como texto identificadores largos y posibles ceros iniciales.
      enemdu <- fread(
        archivo_personas,
        sep = ";",
        dec = ",",
        na.strings = c("", "NA"),
        encoding = "UTF-8",
        colClasses = list(character = c("id_persona", "upm", "mes", "periodo"))
      )

      columnas_necesarias <- c(
        "empleo", "p24", "p02", "p03", "area", "fexp", "estrato", "upm",
        "id_persona", "nnivins", "p46", "grupo1", "rama1", "mes", "periodo",
        "p05a", "p06", "p42"
      )
      columnas_faltantes <- setdiff(columnas_necesarias, names(enemdu))
      if (length(columnas_faltantes) > 0L) {
        stop(
          "Faltan columnas requeridas: ", paste(columnas_faltantes, collapse = ", "),
          call. = FALSE
        )
      }

      log_linea("Filas totales leídas: ", nrow(enemdu))
      if (nrow(enemdu) != 334786L) {
        stop(
          "Se esperaban 334786 filas y se obtuvieron ", nrow(enemdu), ".",
          call. = FALSE
        )
      }
      log_linea("VALIDACIÓN SUPERADA: total de filas = 334786.")

      base <- enemdu %>%
        filter(trimws(as.character(empleo)) == "1")

      log_linea("Personas con empleo: ", nrow(base))
      if (nrow(base) != 161906L) {
        stop(
          "Se esperaban 161906 ocupados y se obtuvieron ", nrow(base), ".",
          call. = FALSE
        )
      }
      log_linea("VALIDACIÓN SUPERADA: empleo = 1 produce 161906 registros.")

      p24_numerica <- as.numeric(gsub(
        ",", ".", as.character(base$p24), fixed = TRUE
      ))
      missing_p24 <- sum(is.na(p24_numerica))
      log_linea("Missing de p24 en empleo = 1: ", missing_p24)
      if (missing_p24 != 0L) {
        stop(
          "p24 tiene ", missing_p24,
          " valores faltantes/no numéricos en empleo = 1.", call. = FALSE
        )
      }
      log_linea("VALIDACIÓN SUPERADA: p24 no tiene missing antes de categorizar.")

      codigos_sexo <- sort(unique(trimws(as.character(base$p02))))
      if (!identical(codigos_sexo, c("1", "2"))) {
        stop(
          "Sexo debe contener únicamente 1 y 2; se observaron: ",
          paste(codigos_sexo, collapse = ", "), call. = FALSE
        )
      }

      base <- base %>%
        mutate(
          p24 = p24_numerica,
          fexp = as.numeric(gsub(
            ",", ".", as.character(fexp), fixed = TRUE
          )),
          sexo = factor(
            trimws(as.character(p02)),
            levels = c("1", "2"), labels = c("Hombre", "Mujer")
          )
        )

      if (anyNA(base$sexo)) stop("La recodificación de sexo produjo NA.", call. = FALSE)
      log_linea("VALIDACIÓN SUPERADA: sexo usa solo 1 y 2 y no produce NA.")

      variables_completas <- c("p03", "area", "fexp", "estrato", "upm")
      tienen_na <- vapply(base[, variables_completas, with = FALSE], anyNA, logical(1L))
      if (any(tienen_na)) {
        stop(
          "Hay missing en: ", paste(names(tienen_na)[tienen_na], collapse = ", "),
          call. = FALSE
        )
      }
      if (any(!is.finite(base$fexp)) || any(base$fexp <= 0)) {
        stop("fexp debe ser finito y estrictamente positivo.", call. = FALSE)
      }
      log_linea("VALIDACIÓN SUPERADA: p03, area, fexp, estrato y upm completos.")
      log_linea("VALIDACIÓN SUPERADA: fexp finito y > 0.")

      base <- base %>%
        mutate(
          horas_cat = case_when(
            p24 <= 20 ~ "≤20",
            p24 >= 21 & p24 <= 39 ~ "21-39",
            p24 >= 40 ~ "≥40",
            TRUE ~ NA_character_
          ),
          horas_cat = ordered(horas_cat, levels = c("≤20", "21-39", "≥40")),
          log_fexp = log(fexp)
        )

      if (anyNA(base$horas_cat)) {
        stop("La categorización de p24 produjo NA.", call. = FALSE)
      }

      tab_n <- with(base, table(sexo, horas_cat))
      referencia_tabla <- matrix(
        c(14362L, 20331L, 17410L, 14847L, 58583L, 36373L),
        nrow = 2L,
        dimnames = list(
          sexo = c("Hombre", "Mujer"),
          horas_cat = c("≤20", "21-39", "≥40")
        )
      )
      log_linea("Tabla sexo × horas:")
      for (sexo_actual in rownames(tab_n)) {
        log_linea("  ", sexo_actual, ": ", formatear_frecuencias(tab_n[sexo_actual, ]))
      }

      diferencias <- which(tab_n != referencia_tabla, arr.ind = TRUE)
      if (nrow(diferencias) > 0L) {
        detalle <- apply(diferencias, 1L, function(i) {
          paste0(
            rownames(tab_n)[i[[1L]]], " × ", colnames(tab_n)[i[[2L]]],
            ": observado=", tab_n[i[[1L]], i[[2L]]],
            ", esperado=", referencia_tabla[i[[1L]], i[[2L]]]
          )
        })
        stop(
          "Tabla sexo × horas distinta de la referencia: ",
          paste(detalle, collapse = "; "), call. = FALSE
        )
      }
      log_linea("VALIDACIÓN SUPERADA: tabla sexo × horas idéntica a la referencia.")

      total_id <- length(base$id_persona)
      unicos_id <- data.table::uniqueN(base$id_persona, na.rm = FALSE)
      duplicados_id <- total_id - unicos_id
      log_linea("id_persona - total: ", total_id)
      log_linea("id_persona - valores únicos: ", unicos_id)
      log_linea("id_persona - duplicados: ", duplicados_id)
      if (duplicados_id > 0L) {
        log_linea("ATENCIÓN: hay duplicados; no se eliminaron ni recodificaron registros.")
      }

      for (variable in c("id_persona", "p03", "area", "estrato", "upm", "mes", "periodo")) {
        log_linea(
          "Tipo de ", variable, ": class=", paste(class(base[[variable]]), collapse = "/"),
          "; typeof=", typeof(base[[variable]])
        )
      }
      registrar_niveles(base, c("p46", "grupo1", "rama1", "p42"))

      # Estimación ponderada de referencia: definición congelada por el protocolo.
      options(survey.lonely.psu = "adjust")
      base <- base %>%
        mutate(
          y_le20 = as.numeric(horas_cat == "≤20"),
          y_2139 = as.numeric(horas_cat == "21-39"),
          y_ge40 = as.numeric(horas_cat == "≥40")
        )

      diseno <- svydesign(
        ids = ~upm, strata = ~estrato, weights = ~fexp,
        nest = TRUE, data = base
      )
      estimados <- svyby(
        ~y_le20 + y_2139 + y_ge40, ~sexo, diseno, svymean,
        vartype = c("se", "ci"), na.rm = TRUE
      )

      print(tab_n)
      print(round(prop.table(tab_n, 1) * 100, 2))
      print(estimados)

      # Auxiliares candidatos. NO introducir p40/p41 detallados por alta cardinalidad.
      vars_sim <- c(
        "id_persona", "sexo", "p02", "p03", "p05a", "p06",
        "p42", "p46", "nnivins", "grupo1", "rama1", "area",
        "p24", "horas_cat", "fexp", "log_fexp",
        "estrato", "upm", "mes", "periodo"
      )
      base_sim <- base %>%
        select(all_of(vars_sim)) %>%
        mutate(
          p05a = factor(p05a), p06 = factor(p06), p42 = factor(p42),
          p46 = factor(p46), nnivins = factor(nnivins),
          grupo1 = factor(grupo1), rama1 = factor(rama1),
          area = factor(area), sexo = factor(sexo)
        )

      # p42 se conserva únicamente para auditoría; está excluida del conjunto
      # auxiliar inicial según Protocolo Maestro v1.3.

      salidas <- c(salida_frecuencias, salida_estimados, salida_rds)
      write.csv(as.data.frame(tab_n), salida_frecuencias, row.names = FALSE)
      write.csv(estimados, salida_estimados, row.names = FALSE)
      saveRDS(base_sim, salida_rds)
      for (salida in salidas) log_linea("Producto escrito: ", salida)

      log_linea("Warnings relevantes registrados: ", length(unique(advertencias)))
      if (length(advertencias) == 0L) log_linea("  Ninguno.")
      fin <- Sys.time()
      log_linea(
        "Tiempo total de ejecución (segundos): ",
        round(as.numeric(difftime(fin, inicio, units = "secs")), 3)
      )
      log_linea("Fin: ", format(fin, "%Y-%m-%d %H:%M:%S %Z"))
      log_linea("sessionInfo():")
      for (linea in capture.output(sessionInfo())) log_linea(linea)
      log_linea("Preparación finalizada correctamente.")
      invisible(base_sim)
    }, error = function(e) {
      log_linea("ERROR: ", conditionMessage(e))
      fin_error <- Sys.time()
      log_linea(
        "Tiempo hasta el error (segundos): ",
        round(as.numeric(difftime(fin_error, inicio, units = "secs")), 3)
      )
      log_linea("Fin con error: ", format(fin_error, "%Y-%m-%d %H:%M:%S %Z"))
      log_linea("sessionInfo():")
      for (linea in capture.output(sessionInfo())) log_linea(linea)
      stop(e)
    }),
    warning = function(w) {
      advertencias <<- c(advertencias, conditionMessage(w))
      log_linea("WARNING: ", conditionMessage(w))
    }
  )
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) {
    stop("Uso: Rscript --vanilla ciencia/01_PREPARACION_ENEMDU_2025.R <csv> <directorio-nuevo>", call. = FALSE)
  }
  archivo_script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  carpeta_codigo <- dirname(normalizePath(archivo_script, winslash = "/", mustWork = TRUE))
  eval(parse(file.path(carpeta_codigo, "rutas.R"), encoding = "UTF-8"), envir = environment())
  ejecutar_preparacion(args[[1]], args[[2]], carpeta_codigo)
}
