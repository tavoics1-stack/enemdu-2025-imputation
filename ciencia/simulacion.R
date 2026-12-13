# Punto de entrada local derivado del código productivo.
versiones_simulacion <- c(
  digest = "0.6.37", mice = "3.19.0", missForest = "1.6.1",
  ranger = "0.18.0", MASS = "7.3.65", nnet = "7.3.20"
)
versiones_preparacion <- c(data.table = "1.18.4", dplyr = "1.2.1", survey = "4.5")

versiones_disponibles <- function(paquetes) {
  vapply(paquetes, function(p) {
    ubicacion <- find.package(p, quiet = TRUE)
    if (!length(ubicacion)) return(NA_character_)
    version <- read.dcf(file.path(ubicacion[[1]], "DESCRIPTION"), fields = "Version")[1, 1]
    as.character(package_version(version))
  }, character(1))
}

crear_banco <- function(condiciones, replicas, tipos_rng, semilla, state_valid, componentes) {
  claves <- data.frame(
    condition = rep(condiciones, each = replicas),
    replicate = rep(seq_len(replicas), length(condiciones))
  )
  rng_anterior <- RNGkind()
  habia_semilla <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  if (habia_semilla) semilla_anterior <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(rng_anterior))
    if (habia_semilla) assign(".Random.seed", semilla_anterior, .GlobalEnv)
    else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)

  do.call(RNGkind, as.list(tipos_rng))
  set.seed(semilla)
  estado <- .Random.seed
  estados <- vector("list", nrow(claves) * length(componentes))
  for (i in seq_along(estados)) {
    estado <- parallel::nextRNGStream(estado)
    stopifnot(state_valid(estado))
    estados[[i]] <- estado
  }
  stopifnot(!anyDuplicated(vapply(estados, paste, collapse = ";", FUN.VALUE = character(1))))
  list(claves = claves, estados = estados)
}

simular <- function(carpeta_codigo, args) {
  uso <- paste(
    "Uso: Rscript --vanilla ciencia/simulacion.R entorno | verificar-rng <semilla>\n",
    "La acción reconstruir exige: <rds-preparado> <directorio-nuevo> <semilla> --ejecutar-imputaciones",
    sep = ""
  )
  if (!length(args) || !args[[1]] %in% c("verificar-rng", "entorno", "reconstruir")) {
    stop(uso, call. = FALSE)
  }
  accion <- args[[1]]
  if (accion == "entorno" && length(args) != 1L) stop(uso, call. = FALSE)
  if (accion == "verificar-rng" && length(args) != 2L) stop(uso, call. = FALSE)
  if (accion == "reconstruir" &&
      (length(args) != 5L || !identical(args[[5]], "--ejecutar-imputaciones"))) {
    stop(uso, call. = FALSE)
  }

  if (accion == "entorno") {
    dependencias <- c(versiones_preparacion, versiones_simulacion)
    version_actual <- versiones_disponibles(names(dependencias))
    cat(R.version.string, "\n")
    print(data.frame(paquete = names(dependencias), historica = unname(dependencias),
                     disponible = unname(version_actual)), row.names = FALSE)
    return(invisible(NULL))
  }

  semilla_texto <- args[[if (accion == "verificar-rng") 2L else 4L]]
  semilla <- suppressWarnings(as.integer(semilla_texto))
  if (!grepl("^[0-9]{1,10}$", semilla_texto) || is.na(semilla)) {
    stop("La semilla debe ser un entero entre 0 y 2147483647.", call. = FALSE)
  }
  eval(parse(file.path(carpeta_codigo, "SCIENCE.R"), encoding = "UTF-8"), envir = environment())
  configuracion <- candidate_config()
  ids_condicion <- conditions()$condition_id
  componentes <- c("SAMPLE", "MISSINGNESS", "MICE", "MISSFOREST")
  banco <- crear_banco(ids_condicion, configuracion$R, configuracion$rng,
                       semilla, state_valid, componentes)
  if (accion == "verificar-rng") {
    cat("RNG: ", nrow(banco$claves), " pares, ", length(banco$estados),
        " estados para la semilla indicada.\n", sep = "")
    return(invisible(NULL))
  }

  esperado <- versiones_simulacion
  disponible <- versiones_disponibles(names(esperado))
  if (getRversion() != package_version("4.5.1") || !identical(disponible, esperado)) {
    stop("El entorno difiere de R 4.5.1 y las versiones históricas. Consulte la acción entorno.",
         call. = FALSE)
  }
  eval(parse(file.path(carpeta_codigo, "rutas.R"), encoding = "UTF-8"), envir = environment())
  archivo <- entrada_existente(args[[2]])
  Sys.setlocale("LC_ALL", "C")
  for (paquete in names(esperado)) {
    suppressPackageStartupMessages(library(paquete, character.only = TRUE))
  }
  versiones_cargadas <- vapply(names(esperado), function(p) {
    as.character(package_version(getNamespaceVersion(p)))
  }, character(1))
  ck(identical(versiones_cargadas, esperado), "ENVIRONMENT_NAMESPACE_VERSION_MISMATCH")
  ck(identical(native_diag_source_hash(get("remove.lindep", asNamespace("mice"))),
               native_diag_source_expected()), "NATIVE_SOURCE_CHANGED")

  # El núcleo utiliza la etiqueta PRODUCTION para su contrato científico
  # de n = 5000. El permiso de esta ejecución local no es una autorización histórica.
  autorizacion <- list(n = 5000L, mode = "RECONSTRUCCION_LOCAL")
  test_gate <- function(origin, authorization) {
    ck(identical(origin, "PRODUCTION") && identical(authorization, autorizacion),
       "RECONSTRUCCION_LOCAL_NO_HABILITADA")
  }
  huella_archivo <- hfile(archivo)
  huella_esperada <- "3d70c9a8b70368ae117d7d1122782a031932b5e494df0f5269e2e54b6ed172af"
  product_source_check <- function(d, authorization) {
    test_gate("PRODUCTION", authorization)
    validate_schema(d)
    ck(identical(class(d), "data.frame") && nrow(d) == 161906L &&
         identical(attr(d, "origin"), "ENEMDU_2025_PREPARED") &&
         is.character(d$id_persona) && !anyNA(d$id_persona) && !anyDuplicated(d$id_persona) &&
         identical(source_semantic_hash(d), huella_esperada), "SOURCE_MISMATCH")
  }
  source_identity_record <- function(d, authorization) {
    test_gate("PRODUCTION", authorization)
    list(algorithm = source_identity_algorithm(), file_sha256 = huella_archivo,
         semantic_sha256 = source_semantic_hash(d))
  }

  plan <- list(origin = "PRODUCTION", authorization = autorizacion, banco = banco)
  plan_state <- function(plan, condition, replicate, component) {
    test_gate(plan$origin, plan$authorization)
    i <- match(condition, ids_condicion)
    j <- match(component, componentes)
    ck(!is.na(i) && !is.na(j) && is.integer(replicate) && length(replicate) == 1L &&
         replicate %in% seq_len(configuracion$R), "STREAM_IDENTITY_MISMATCH")
    k <- length(componentes) * ((i - 1L) * configuracion$R + replicate - 1L) + j
    plan$banco$estados[[k]]
  }
  # La comparación de marcos de datos ignora solo los nombres de fila externos.
  frame_content_equal <- function(a, b) {
    if (!is.data.frame(a) || !is.data.frame(b) || !identical(dim(a), dim(b)) ||
        !identical(names(a), names(b))) return(FALSE)
    rownames(a) <- NULL
    rownames(b) <- NULL
    identical(a, b)
  }
  completion_content_equal <- function(a, b) {
    is.list(a) && is.list(b) && length(a) == length(b) &&
      all(vapply(seq_along(a), function(i) frame_content_equal(a[[i]], b[[i]]), logical(1)))
  }

  observed_mask_equal <- function(a,b,row_identity) {
    is.logical(a)&&is.logical(b)&&!anyNA(a)&&!anyNA(b)&&identical(unname(a),unname(b))&&
      (is.null(names(a))||identical(names(a),row_identity))
  }

  d <- normalize_source_frame(readRDS(archivo))
  ck(identical(hfile(archivo), huella_archivo), "SOURCE_BYTES_CHANGED_WHILE_READING")
  attr(d, "origin") <- "ENEMDU_2025_PREPARED"
  product_source_check(d, autorizacion)
  destino <- destino_privado_nuevo(args[[3]], archivo, carpeta_codigo)
  ctx <- list(origin = plan$origin, config = configuracion, plan = plan)
  registros <- vector("list", nrow(banco$claves))
  diagnosticos <- vector("list", nrow(banco$claves))

  for (i in seq_len(nrow(banco$claves))) {
    condition <- banco$claves$condition[i]
    replicate <- banco$claves$replicate[i]
    par <- prepare_pair(d, condition, replicate, "RECONSTRUCCION_LOCAL", plan,
                        configuracion, configuracion$n)
    metrics <- list()
    for (metodo in c("MICE_POLR", "MISSFOREST")) {
      component <- if (metodo == "MICE_POLR") "MICE" else "MISSFOREST"
      salida <- execute_with_rng_evidence(par, metodo,
                   plan_state(plan, condition, replicate, component), configuracion)
      validate_result(salida$result, par, metodo, ctx, salida$evidence)
      metrics[[metodo]] <- salida$result$metrics
      if (metodo == "MICE_POLR") {
        fit <- salida$result
        diagnosticos[[i]] <- data.frame(
          condition = condition, replicate = replicate, estado = mice_diagnostic_status(fit),
          llamadas_polr = fit$diagnostics$mass, llamadas_multinom = fit$diagnostics$multinom,
          eventos = if (is.null(fit$loggedEvents)) 0L else nrow(fit$loggedEvents)
        )
        rm(fit)
      }
      rm(salida)
    }
    metrics$CCA <- cca_score(par)
    registros[[i]] <- do.call(rbind, lapply(names(metrics), function(metodo) {
      m <- metrics[[metodo]]
      data.frame(condition = condition, replicate = replicate, method = metodo,
                 estimand = names(par$truth), estimate = unname(m$estimate),
                 truth = unname(par$truth), error = unname(m$error),
                 PFC = if (metodo == "CCA") NA_real_ else m$PFC)
    }))
    cat("Par validado ", condition, " ", replicate, "\n", sep = "")
  }

  ck(identical(hfile(archivo), huella_archivo), "SOURCE_BYTES_CHANGED")
  utils::write.csv(do.call(rbind, diagnosticos), file.path(destino, "diagnosticos_mice.csv"),
                   row.names = FALSE)
  destino_csv <- file.path(destino, "REPLICATE_ESTIMANDS.csv")
  temporal <- paste0(destino_csv, ".partial")
  utils::write.csv(do.call(rbind, registros), temporal, row.names = FALSE)
  ck(!file.exists(destino_csv) && file.rename(temporal, destino_csv), "RESULTADOS_NO_PUBLICADOS")
}

if (sys.nframe() == 0L) {
  archivo_script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  carpeta_codigo <- dirname(normalizePath(archivo_script, winslash = "/", mustWork = TRUE))
  simular(carpeta_codigo, commandArgs(trailingOnly = TRUE))
}
