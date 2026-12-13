# Reconstrucción desde los microdatos

Esta carpeta contiene la preparación de la base de personas, el núcleo científico de la simulación y el generador de estados aleatorios. La comprobación de resultados archivados descrita en el [README principal](../README.md) funciona con los CSV de resultados y es independiente de esta ruta.

## Datos y diseño

El insumo es `BDDenemdu_personas_2025_anual.csv`, la base de personas de enero a diciembre de 2025. Su SHA-256 es `da372d29cae3cbf8ab121c1359fa0895144a1f74b68cc38d1cc332d4a3a022c4`. La preparación utiliza separador punto y coma, coma decimal y UTF-8. Conserva el orden de las filas, el universo de 161.906 personas con `empleo = 1`, las horas de `p24` y los pesos `fexp`. En la base de origen, `p02` vale 1 para Hombre y 2 para Mujer. `sexo` es el factor derivado con niveles en ese orden. Todas las brechas usan Hombre menos Mujer. [Portal ENEMDU Anual](https://www.ecuadorencifras.gob.ec/enemdu-anual/) · [Guía anual 2025 del INEC](https://www.ecuadorencifras.gob.ec/documentos/web-inec/EMPLEO/2025/anual/Guia_de_usuario_BDD_ENEMDU_anual_2025.pdf) · [ZIP de datos abiertos 2025](https://www.ecuadorencifras.gob.ec/documentos/web-inec/EMPLEO/2025/anual/2_BDD_DATOS_ABIERTOS_ENEMDU_2025_CSV.zip)

`SCIENCE.R` conserva las definiciones de las categorías ≤20, 21–39 y ≥40, la muestra aleatoria simple de 5.000 ocupados sin reemplazo, los mecanismos de ausencia y la configuración de los imputadores. MCAR oculta un número fijo de observaciones. MAR calibra el intercepto con sexo, edad estandarizada y área. MNAR añade la categoría de horas con 21–39 como referencia. Los OR de MAR son 1,50 para Mujer frente a Hombre, 0,80 por una desviación estándar de edad y 1,35 para rural frente a urbano. MNAR añade 1,50 para ≤20 y 0,85 para ≥40. En MAR y MNAR las tasas objetivo calibran la probabilidad media y la máscara se obtiene por Bernoulli. Ambos métodos usan la misma muestra, la misma máscara y los mismos valores originales antes de introducir la ausencia.

Los ocho predictores de P1 son `sexo`, `p03`, `nnivins`, `p46`, `grupo1`, `rama1`, `area` y `log_fexp`. Se mantienen MICE-polr con `m = 50` y `maxit = 20` y missForest con `ntree = 300`, `maxiter = 10`, `ranger` y un hilo. Los seis estimandos sexo×categoría y las tres brechas usan `fexp`. En MICE se calculan los nueve estimandos y la PFC por completación y se promedian dentro de cada réplica. CCA calcula los estimandos con los casos observados y sus pesos originales.

## Código y estados aleatorios

| Archivo | Procedencia y función |
| --- | --- |
| `01_PREPARACION_ENEMDU_2025.R` | Adaptación de la preparación original. Recibe el CSV de personas y el destino local. Conserva lectura, filtros, clases, orden, controles del universo y resultados descriptivos. |
| `SCIENCE.R` | Núcleo derivado de P1-R8 Native A03, utilizado para la simulación principal. Conserva mecanismos, imputaciones y diagnósticos nativos. La copia completa retiró una escritura a un marcador de prueba. En esta alternativa solo se revisaron comentarios del núcleo. |
| `simulacion.R` y `rutas.R` | Entrada local derivada del contrato y del ejecutor histórico. Genera el plan RNG en memoria a partir de una semilla explícita y conserva las comprobaciones de versiones, huella semántica del RDS y diagnósticos nativos. Puede escribir estadísticas por réplica en un destino privado nuevo, fuera del repositorio. |
| `complementos.R` | Funciones por par extraídas de consenso modal, perfiles por categoría y sensibilidad m = 150. Reciben completaciones ya disponibles en memoria y calculan estadísticas agregadas. |

Se usa `L'Ecuyer-CMRG` con `Inversion` y `Rejection`. El plan recorre las condiciones en orden MCAR, MAR y MNAR, cada una al 10 %, 20 % y 30 %, y dentro de cada condición recorre las 267 réplicas. Por par, los flujos siguen el orden muestra, ausencia, MICE y missForest, con un salto `parallel::nextRNGStream` por estado. La copia completa mantiene bajo custodia los bancos de la simulación principal y de m = 150, además de las estadísticas con clave de réplica. Las bases por persona, máscaras realizadas, índices de selección, pesos individuales y completaciones quedan fuera de esta alternativa.

La sensibilidad m = 150 reutilizó las muestras y máscaras de las unidades originales y cambió el flujo del imputador. Para aplicar el código de consenso y de perfiles por categoría se requieren las completaciones y la máscara de cada par. Para m = 150 se requieren los ajustes separados de la sensibilidad. El adaptador de simulación principal emite estadísticas por réplica y diagnósticos de MICE resumidos. Reconstruir las ramas exploratorias requiere disponer de las completaciones en un espacio autorizado o incorporarlas a otra ejecución autorizada. Los resultados disponibles se verifican desde estadísticas archivadas.

## Entorno y comprobaciones

La preparación histórica usó R 4.5.1 x64, `data.table` 1.18.4, `dplyr` 1.2.1 y `survey` 4.5. La comprobación del CSV emplea `digest`. La simulación usó R 4.5.1 x64 y `digest` 0.6.37, `mice` 3.19.0, `missForest` 1.6.1, `ranger` 0.18.0, `MASS` 7.3-65 y `nnet` 7.3-20. El entorno de binarios y bibliotecas transitivas requiere reconstrucción para una corrida integral. La biblioteca elegida se puede hacer visible mediante la configuración de R, por ejemplo con la variable de entorno R_LIBS.

Los siguientes comandos funcionan con R base desde la raíz de la copia.

```text
Rscript --vanilla ciencia/simulacion.R verificar-rng 104729
Rscript --vanilla ciencia/simulacion.R entorno
```

`verificar-rng` comprueba el plan de 2.403 pares y 9.612 estados generado en memoria. 104729 es una semilla de ejemplo ajena a la ejecución archivada. La comprobación prescinde de datos de la encuesta y no ejecuta ajustes. `entorno` muestra las versiones históricas y las disponibles para el intérprete activo.

El recorrido previsto parte del CSV oficial de huella comprobada. La preparación recibe el CSV y una carpeta privada nueva y genera el RDS `enemdu2025_base_empirica.rds`. La acción `reconstruir` de `simulacion.R` recibe ese RDS, otra carpeta privada nueva, una semilla elegida por el usuario y la opción explícita `--ejecutar-imputaciones`. Es una ejecución secuencial de los 2.403 pares con validación antes de guardar resultados. Comprueba la huella semántica del RDS con independencia de su serialización y detiene el cálculo ante desviaciones. Genera `REPLICATE_ESTIMANDS.csv` después de completar el plan. El adaptador realiza la corrida en un espacio local independiente del supervisor histórico.

En esta alternativa se comprobó la sintaxis, la identidad de las expresiones ejecutables de preparación y del núcleo científico y el plan RNG con una semilla de ejemplo. La ejecución desde microdatos, la portabilidad binaria y la coincidencia de los ajustes en otro equipo quedan por comprobar. Esta ruta implica nuevos ajustes y requiere autorización específica.
