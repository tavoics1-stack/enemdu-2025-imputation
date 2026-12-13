"""Coteja los controles de precisión y la evidencia descriptiva del artículo."""

from collections import Counter
from itertools import product
from math import isclose

from verificar_principales import CONDICIONES, METODOS, R, TOLERANCIA, exigir, leer_csv, real


def verificar_contexto(raiz, tablas):
    ruta = raiz / "resultados" / "tablas"
    universo = leer_csv(ruta / "UNIVERSO_SEXO_HORAS.csv", ("etiqueta", "horas_cat", "n", "sum_fexp"))
    claves = {(f["etiqueta"], f["horas_cat"]) for f in universo}
    categorias = ("≤20", "21-39", "≥40")
    exigir(len(universo) == 6 and claves == set(product(("Hombre", "Mujer"), categorias)),
           "Cobertura del universo inválida")
    exigir(sum(int(f["n"]) for f in universo) == 161906 and all(
        int(f["n"]) > 0 and real(f["sum_fexp"], "sum_fexp") > 0 for f in universo), "Universo inválido")

    refs = leer_csv(ruta / "PRECISION_MONTE_CARLO_54.csv",
                    ("condicion", "metodo", "criterio", "valor_observado", "umbral", "estado"))
    original = {
        (fila["condition"], fila["method"]): fila
        for fila in tablas["TABLA_S1_NUEVE_ESTIMANDOS_MCSE_CCA.csv"][0]
        if fila["estimand"] == "Delta_ge40" and fila["method"] != "CCA"
    }
    esperadas = set(product(CONDICIONES, METODOS[:2], ("PFC", "Bias", "RMSE")))
    exigir(len(refs) == len(esperadas)
           and {(x["condicion"], x["metodo"], x["criterio"]) for x in refs} == esperadas,
           "Cuadrícula de MCSE marginal inválida")
    estados = Counter()
    for f in refs:
        x = original[f["condicion"], f["metodo"]]
        observados = {"PFC": x["MCSE_PFC"] / x["mean_PFC"], "Bias": x["MCSE_Bias"],
                      "RMSE": x["MCSE_RMSE"] / x["RMSE"]}
        valor = observados[f["criterio"]]
        exigir(abs(real(f["valor_observado"], "valor_observado") - valor) <= TOLERANCIA,
               "Valor MCSE marginal discrepante")
        cumple = valor <= real(f["umbral"], "umbral")
        exigir((f["estado"] == "CUMPLE") == cumple and f["estado"] in ("CUMPLE", "NO_CUMPLE"),
               "Dictamen de precisión marginal discrepante")
        estados[f["estado"]] += 1

    tasas = leer_csv(ruta / "TASAS_AUSENCIA_REALIZADAS.csv",
                     ("condicion", "R", "n_por_replica", "tasa_objetivo", "media",
                      "desviacion_estandar", "total_ocultados", "prob_media_esperada"))
    exigir(len(tasas) == len(CONDICIONES) and {f["condicion"] for f in tasas} == set(CONDICIONES),
           "Cuadrícula de tasas inválida")
    for f in tasas:
        n = int(f["n_por_replica"])
        tasa = int(f["condicion"][-2:]) / 100
        media = real(f["media"], "media")
        exigir(int(f["R"]) == R and n == 5000 and real(f["tasa_objetivo"], "tasa_objetivo") == tasa
               and isclose(media, int(f["total_ocultados"]) / (R * n), rel_tol=0, abs_tol=TOLERANCIA)
               and abs(real(f["prob_media_esperada"], "prob_media_esperada") - tasa) <= TOLERANCIA,
               "Tasa archivada o denominador inválido")
        if f["condicion"].startswith("MCAR"):
            exigir(real(f["desviacion_estandar"], "desviacion_estandar") == 0 and media == tasa,
                   "MCAR debe tener número fijo de ocultados")

    return {"universo_ocupados": 161906, "controles_precision": dict(estados), "tasas_archivadas": len(tasas)}
