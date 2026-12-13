# Estadísticas exploratorias por par a partir de completaciones bajo custodia.
# Cargar SCIENCE.R en el mismo entorno antes de utilizar estas funciones.

predicciones_ocultadas <- function(completions, pair, cantidad) {
  ck(is.list(completions) && length(completions) == cantidad, "COMPLETION_COUNT")
  A <- pair$A
  ck(is.logical(A) && length(A) == nrow(pair$input) && !anyNA(A) && any(A) &&
       length(pair$true_y) == length(A) && !anyNA(pair$true_y) &&
       is.ordered(pair$true_y) && identical(enc2utf8(levels(pair$true_y)), hours_levels()),
     "MASK_TRUTH_MISMATCH")
  votos <- vapply(completions, function(d) {
    validate_schema(d)
    ck(identical(dim(d), dim(pair$input)) && identical(names(d), names(pair$input)) &&
         identical(rownames(d), rownames(pair$input)) && identical(d[-1L], pair$input[-1L]) &&
         identical(d$horas_cat[!A], pair$true_y[!A]), "COMPLETION_ALIGNMENT_MISMATCH")
    as.integer(d$horas_cat[A])
  }, integer(sum(A)))
  matrix(votos, nrow = sum(A), ncol = cantidad)
}

consenso_modal <- function(completions, pair) {
  # Sobre cada ocultado se cuentan sus 50 votos. MENOR fue la regla original.
  votos <- predicciones_ocultadas(completions, pair, 50L)
  counts <- cbind(rowSums(votos == 1L), rowSums(votos == 2L), rowSums(votos == 3L))
  top <- apply(counts, 1L, max)
  is_top <- counts == top
  n_top <- rowSums(is_top)
  ck(all(rowSums(counts) == 50L) && !any(n_top == 3L), "VOTE_DENOMINATOR")
  menor <- max.col(counts, ties.method = "first")
  mayor <- max.col(counts, ties.method = "last")
  ties <- n_top == 2L
  ck(identical(menor != mayor, ties), "CHANGES_EXACTLY_TIES")

  evaluar <- function(chosen) {
    y <- pair$true_y
    y[pair$A] <- hours_levels()[chosen]
    delta <- estimands(y, pair$sex, pair$weights)[["Delta_ge40"]]
    c(PFC = mean(y[pair$A] != pair$true_y[pair$A]), Delta_ge40 = delta,
      error = delta - pair$truth[["Delta_ge40"]])
  }
  list(MENOR = evaluar(menor), MAYOR = evaluar(mayor),
       ties_count = sum(ties), ties_le20_mid = sum(ties & is_top[, 1L] & is_top[, 2L]),
       ties_le20_ge40 = sum(ties & is_top[, 1L] & is_top[, 3L]),
       ties_mid_ge40 = sum(ties & is_top[, 2L] & is_top[, 3L]))
}

perfiles_categoria <- function(completions, pair, method) {
  # Filas verdaderas y columnas imputadas, entre registros ocultados.
  n <- switch(method, MICE_POLR = 50L, MISSFOREST = 1L, stop("NOT_AN_IMPUTER"))
  pred <- predicciones_ocultadas(completions, pair, n)
  truth <- as.integer(pair$true_y[pair$A])
  celdas <- vapply(seq_len(n), function(j) {
    tabulate(truth + 3L * (pred[, j] - 1L), nbins = 9L)
  }, integer(9L))
  classes <- c("le20", "21_39", "ge40")
  counts <- matrix(rowMeans(celdas), 3L, 3L, dimnames = list(verdad = classes, imputada = classes))
  true <- rowSums(counts)
  predicted <- colSums(counts)
  total <- sum(true)
  profile <- counts / replace(true, true == 0, NA_real_)
  recall <- diag(profile)
  actual <- true[3L] / total
  imputed <- predicted[3L] / total
  balance <- imputed - actual
  scalar <- setNames(unname(c(recall, actual, imputed, balance)),
                     c(paste0("recall_", classes), "ge40_verdadera", "ge40_imputada", "ge40_saldo"))
  list(counts = counts, true = true, predicted = predicted, profile = profile,
       scalar = scalar, PFC = (total - sum(diag(counts))) / total)
}

resumen_anidado_m150 <- function(completions, pair) {
  # Los tres grupos son prefijos del mismo ajuste de 150 completaciones.
  votos <- predicciones_ocultadas(completions, pair, 150L)
  truth <- as.integer(pair$true_y[pair$A])
  per <- do.call(rbind, lapply(seq_len(150L), function(j) {
    y <- completions[[j]]$horas_cat
    c(PFC = mean(votos[, j] != truth), estimands(y, pair$sex, pair$weights))
  }))
  verdad <- c(PFC = NA_real_, pair$truth)
  ck(identical(names(verdad), colnames(per)) && all(is.finite(pair$truth)), "TRUTH_SCHEMA")
  do.call(rbind, lapply(c(50L, 100L, 150L), function(k) {
    x <- per[seq_len(k), , drop = FALSE]
    estimate <- colMeans(x)
    varianza <- apply(x, 2L, var)
    data.frame(k = k, metric = names(estimate), estimate = unname(estimate),
               variance_completions = unname(varianza), truth = unname(verdad),
               error = unname(estimate - verdad), q_s2_over_k = unname(varianza / k))
  }))
}
