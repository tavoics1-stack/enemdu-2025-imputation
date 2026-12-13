# Imputación de horas trabajadas en la ENEMDU Anual 2025

El estudio examina si el método que obtiene menor error al imputar las categorías de horas trabajadas también preserva mejor la brecha ponderada entre hombres y mujeres en la proporción que trabaja 40 horas o más. Se comparan MICE-polr y missForest en la base de personas de la ENEMDU Anual 2025.

## Datos y diseño

La fuente es la base de personas de enero a diciembre de 2025 del Instituto Nacional de Estadística y Censos de Ecuador. El archivo utilizado, `BDDenemdu_personas_2025_anual.csv`, es un miembro del ZIP anual de datos abiertos y tiene 135.879.985 bytes. Su SHA-256 es `da372d29cae3cbf8ab121c1359fa0895144a1f74b68cc38d1cc332d4a3a022c4`. Una descarga oficial nueva coincidió en tamaño y huella con el CSV utilizado en el estudio. Los microdatos se obtienen por separado y se guardan fuera de este repositorio. [Portal ENEMDU Anual](https://www.ecuadorencifras.gob.ec/enemdu-anual/) · [Descarga CSV anual](https://www.ecuadorencifras.gob.ec/documentos/web-inec/EMPLEO/2025/anual/2_BDD_DATOS_ABIERTOS_ENEMDU_2025_CSV.zip) · [Guía de la base anual](https://www.ecuadorencifras.gob.ec/documentos/web-inec/EMPLEO/2025/anual/Guia_de_usuario_BDD_ENEMDU_anual_2025.pdf)

El universo analítico comprende 161.906 personas con `empleo=1`. Las categorías de `p24` son ≤20, 21–39 y ≥40 horas. En el archivo fuente `p02` codifica 1 para Hombre y 2 para Mujer. La preparación deriva el factor `sexo` en ese orden y las brechas se expresan como Hombres menos Mujeres.

La simulación toma muestras aleatorias simples de 5.000 personas sin reemplazo en la ENEMDU observada. Combina ausencia completamente al azar (MCAR), ausencia al azar (MAR) y ausencia no al azar (MNAR) con tasas objetivo de 10 %, 20 % y 30 %, con 267 réplicas por condición. Cada par comparte la muestra, la máscara y los valores originales antes de introducir la ausencia. Los predictores P1 son `sexo`, `p03`, `nnivins`, `p46`, `grupo1`, `rama1`, `area` y `log_fexp`. Los estimandos usan los pesos originales.

MICE-polr usa 50 completaciones y 20 iteraciones. missForest usa 300 árboles, hasta 10 iteraciones y el backend `ranger`. La proporción de clasificaciones falsas (PFC) se calcula en registros ocultados. En MICE se calcula por completación y se promedia dentro de cada réplica, igual que las estimaciones ponderadas. Se evalúan seis proporciones y tres brechas con sesgo y RMSE. Los casos completos (CCA) son un comparador secundario de preservación. Las 18 decisiones principales aplican intervalos Monte Carlo pareados con ajuste de Bonferroni. Los 72 contrastes complementarios forman una familia posterior. El consenso modal, m = 150 y la recuperación por categoría son análisis exploratorios o descriptivos.

## Verificación de resultados archivados

Desde la raíz del repositorio, con Python 3.12 o posterior en PATH, ejecute el siguiente comando. Solo requiere la biblioteca estándar. La comprobación local de esta alternativa se ejecutó con Python 3.12.14.

```powershell
python -B scripts/verificar.py
```

El comando coteja el manifiesto SHA-256, la cobertura y las claves. Reconstruye las tablas principales, los 243 resúmenes de preservación, los 81 resultados de CCA y los 72 contrastes complementarios. También coteja los análisis complementarios a partir de los agregados disponibles, los controles de precisión marginal y los datos de las figuras. El informe de ejecución y la nota de los análisis complementarios identifican las referencias archivadas y el alcance de cada comprobación. Para guardar las seis tablas reconstruidas y el informe JSON, especifique una carpeta nueva fuera del repositorio.

```powershell
python -B scripts/verificar.py --salida ../tablas-reconstruidas
```

La entrada principal, `resultados/MOMENTOS_PRINCIPALES.csv`, contiene una fila por condición, serie, método y estimando. Para cada grupo guarda `R`, la media `mean` y la suma de cuadrados respecto de la media `m2`. Las series son el error, el error al cuadrado, la PFC de cada imputador, y las diferencias pareadas de PFC y de error cuadrado. Estas últimas se calcularon como MICE-polr menos missForest dentro de cada par antes de resumirlas por condición. El MCSE se recupera como la raíz de `m2 / [R(R−1)]`. Cada réplica aporta una sola PFC por imputador y CCA queda fuera de PFC y de las decisiones.

El verificador conserva las familias de 18 y 72 decisiones. Los intervalos se calculan con los críticos Bonferroni originales y el signo se decide respecto a cero exacto. El cotejo usa una tolerancia absoluta de 10⁻¹² en las escalas archivadas, con las excepciones documentadas de precisión impresa y serialización. La versión completa conserva bajo custodia las estadísticas con clave de réplica y los bancos de estados históricos. Esta alternativa verifica las cifras a partir de sus agregados por condición. El cotejo del pareamiento fila a fila requiere las estadísticas por réplica de la copia completa. [Estadísticas complementarias](resultados/auxiliares/README.md)

## Archivos

| Ubicación | Contenido |
| --- | --- |
| `ciencia/` | Preparación, núcleo científico y punto de entrada con semilla explícita. La nota adjunta documenta el origen y las adaptaciones. |
| `resultados/` | Momentos y resultados por condición, tablas archivadas de referencia y datos de figura. |
| `scripts/` | Verificación desde agregados y generadores de figuras. |
| `figuras/` | PNG de desempeño y sesgo. PDF y PNG de recuperación por categoría. |
| `MANIFIESTO_SHA256.txt` | Relación y huellas de los archivos de esta versión. |

La numeración de las diez tablas que sigue corresponde al manuscrito extenso. La Tabla 1 se apoya en `UNIVERSO_SEXO_HORAS.csv`. Las tablas internas `TABLA_1_PFC.csv`, `TABLA_2_RMSE_DELTA_GE40.csv` y `TABLA_3_CONCORDANCIA.csv` corresponden a las Tablas 2, 3 y 4 del artículo. La Tabla 5 resume `CONTRASTES_COMPLEMENTARIOS_72.csv` y la Tabla 6 usa las filas de `Delta_ge40` de `CCA_BENCHMARK.csv`. Las Tablas 7 y 8 corresponden al consenso y a m = 150. Las Tablas 9 y 10 tienen como referencias archivadas `TIEMPOS_POR_METODO.csv` y `TIEMPOS_POR_CONDICION.csv`. Las figuras del artículo son, en orden, `figura1_desempeno.png`, `FIGURA_OBS05.pdf` y `figura2_sesgos.png`. Los CSV respaldan los resultados de S1 y S2. Sus archivos editoriales permanecen bajo custodia.

La figura de recuperación por categoría se regeneró con R 4.5.1, `grid`, Cairo y Arial. Desde la raíz, con `Rscript` en PATH y una carpeta de destino aún inexistente, use el siguiente comando.

```powershell
Rscript --vanilla scripts/generar_figura_obs05.R resultados/auxiliares/DATOS_FIGURA_OBS05.csv ../figura-recuperacion
```

En la revisión externa del ZIP completo se comprobaron las 63 huellas SHA-256 y se ejecutó `scripts/verificar.py` con Python 3.13.5. La máxima discrepancia absoluta reportada para las tablas principales fue `1.0547118733938987e-15`. La revisión externa también ejecutó `scripts/generar_figuras.py` con NumPy 2.3.5 y Matplotlib 3.10.8. Los PNG coincidieron exactamente con los archivados en dimensiones y píxeles RGB. La figura de desempeño mide 4350 × 2550 y la de sesgos 4350 × 3060 píxeles.

En el entorno local se comprobó el verificador de esta alternativa desde momentos y referencias por condición. Las dos regeneraciones externas corresponden al ZIP completo. Esta copia conserva el generador, las tablas que utiliza y las dos imágenes archivadas con los mismos bytes.

## Reconstrucción desde microdatos

La [nota del código científico](ciencia/README.md) documenta las versiones históricas de la preparación y de la simulación, los parámetros y el manejo de los estados aleatorios. La copia conserva el código científico y genera el plan RNG con una semilla explícita. Los estados y los datos enlazables del estudio quedan bajo custodia. La reconstrucción integral desde microdatos requiere recrear el entorno y comprobar los resultados de una ejecución autorizada. Los controles locales de esta entrega se limitaron a verificaciones archivadas, sintaxis y un plan RNG de ejemplo, sin imputaciones.

## Licencias

El código científico propio de `ciencia/` y los scripts propios de `scripts/`, incluidos los verificadores y generadores de figuras, se distribuyen bajo MIT. [Texto de la licencia MIT](LICENSE)

La documentación, los resultados agregados y las figuras propios se distribuyen bajo Creative Commons Atribución 4.0 Internacional (CC BY 4.0). Al reutilizarlos, atribuya la autoría a Gustavo Israel Chaglla Salazar y cite este repositorio. [Texto de la licencia CC BY 4.0](LICENSES/CC-BY-4.0.txt)

El INEC conserva la atribución y los derechos sobre los microdatos y la documentación de la ENEMDU. Los materiales de terceros y las dependencias conservan sus términos y atribuciones.
