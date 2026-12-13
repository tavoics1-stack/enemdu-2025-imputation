entrada_existente <- function(ruta) {
  if (length(ruta) != 1L || !file.exists(ruta) || dir.exists(ruta)) {
    stop("Indique un archivo de entrada local existente.", call. = FALSE)
  }
  normalizePath(ruta, winslash = "/", mustWork = TRUE)
}

destino_privado_nuevo <- function(ruta, entrada, carpeta_codigo) {
  ruta <- path.expand(ruta)
  base <- basename(ruta)
  if (base %in% c("", ".", "..") || file.exists(ruta) || dir.exists(ruta)) {
    stop("El destino debe ser un directorio nuevo.", call. = FALSE)
  }
  padre <- normalizePath(dirname(ruta), winslash = "/", mustWork = TRUE)
  destino <- file.path(padre, base)
  privado <- if (.Platform$OS.type == "windows") tolower else identity
  ruta_codigo <- dirname(carpeta_codigo)
  dentro_codigo <- privado(padre) == privado(ruta_codigo) ||
    startsWith(privado(padre), paste0(privado(ruta_codigo), "/"))
  if (dentro_codigo || identical(privado(destino), privado(entrada))) {
    stop("Use un destino separado de la entrada y del repositorio.", call. = FALSE)
  }
  ancestro <- padre
  repeat {
    if (all(dir.exists(file.path(ancestro, c("00_Documentacion", "01_Datos",
                                            "02_Scripts", "03_Resultados"))))) {
      stop("Use un destino fuera del expediente histórico.", call. = FALSE)
    }
    superior <- dirname(ancestro)
    if (identical(superior, ancestro)) break
    ancestro <- superior
  }
  if (!dir.create(destino, mode = "0700", showWarnings = FALSE)) {
    stop("No se pudo reservar un destino privado nuevo.", call. = FALSE)
  }
  destino
}
