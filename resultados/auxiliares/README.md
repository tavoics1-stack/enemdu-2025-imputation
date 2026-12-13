# Resultados complementarios por condición

Los momentos contienen el tamaño del grupo, la media y la suma de cuadrados centrados. Para una diferencia pareada, la observación que se agrega es la diferencia dentro de cada réplica. Su error estándar Monte Carlo usa la dispersión de esas diferencias y el número de pares. El MCSE delta del contraste de RMSE usa los momentos de las contribuciones linealizadas pareadas. Los archivos de esta carpeta conservan estadísticas por condición.

## Consenso modal

Las reglas MENOR y MAYOR eligen la categoría ordinal más baja o más alta entre las más votadas en las 50 completaciones. `MOMENTOS_CONSENSO.csv` contiene los momentos del desempeño por regla y comparador. `MOMENTOS_PAREADOS_CONSENSO.csv` conserva los momentos de las diferencias por par de procedimientos y la descomposición del cambio de MSE entre reglas. Junto con los conteos agregados de empates, se pueden reconstruir las medidas, los 54 contrastes descriptivos y los 36 órdenes archivados. Los votos por registro y los resultados por réplica quedan bajo custodia.

## Sensibilidad con 150 completaciones

Los prefijos de 50, 100 y 150 completaciones se obtuvieron de los mismos ajustes de sensibilidad para las primeras 50 réplicas de cada condición al 30 %. La comparación con las 50 completaciones originales incluye el cambio de flujo aleatorio. `MOMENTOS_M150.csv`, `MOMENTOS_PAREADOS_M150.csv` y `MOMENTOS_PRECISION_M150.csv` permiten comprobar las medias, la dispersión, el sesgo y el RMSE. También respaldan el cotejo de los contrastes, su covariación, sus intervalos y los cálculos de precisión. Las medianas entre completaciones son referencias archivadas. Los intervalos de compatibilidad se comprueban desde sus medias y MCSE archivados. El cálculo desde los ajustes y los extremos por réplica quedan bajo custodia.

## Perfiles por categoría

Las filas de la matriz corresponden a la categoría verdadera y las columnas a la imputada entre los registros ocultados. Se promedian las 50 matrices de MICE-polr dentro de cada réplica. El recall usa el soporte de la fila verdadera y el saldo de ≥40 es la proporción imputada menos la verdadera.

Los momentos escalares, los totales de transiciones y los soportes agregados permiten reconstruir los perfiles, el recall, el saldo y los 72 valores de figura. Se coteja la PFC agregada con las tablas principales. Las matrices y la comprobación por par quedan bajo custodia.

## Diagnósticos de MICE-polr

Se incluyen recuentos de eventos y resúmenes por condición. Los bloques de completaciones agrupan las 267 réplicas de cada condición por métrica y prefijo o partición de completaciones. El verificador coteja recuentos y cobertura, campos del bloque `all50` con los resultados principales y el cociente de ruido respecto del umbral histórico. Las trayectorias, la dispersión y los resultados de los otros bloques se ofrecen como referencias archivadas. Los estratos de eventos, detalles de adaptaciones por predictor y extremos individuales se mantienen bajo custodia.
