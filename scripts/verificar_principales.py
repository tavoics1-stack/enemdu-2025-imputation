"""Reconstruye los resultados principales y complementarios desde momentos por condición."""

import csv
from collections import Counter
from itertools import product
from math import isfinite, sqrt

TOLERANCIA = 1e-12
R = 267
CONDICIONES = tuple(f"{m}{t}" for m, t in product(("MCAR", "MAR", "MNAR"), (10, 20, 30)))
METODOS = ("MICE_POLR", "MISSFOREST", "CCA")
CATEGORIAS = ("le20", "21_39", "ge40")
ESTIMANDOS = tuple(f"theta_{s}_{k}" for s, k in product(("H", "M"), CATEGORIAS))
ESTIMANDOS += tuple(f"Delta_{k}" for k in CATEGORIAS)
PRINCIPAL = "Delta_ge40"
# Cuantiles de qt(1 - 0.05/(2*familia), df=266) registrados en ambos cierres.
CRITICOS = {18: 3.0195259685586815, 72: 3.4320501692242789}
CONTRASTE = "MICE_POLR_MENOS_MISSFOREST"
COLUMNAS_MOMENTOS = ("condition", "serie", "method", "estimand", "R", "mean", "m2")


def exigir(condicion, detalle):
    if not condicion:
        raise ValueError(detalle)


def leer_csv(ruta, columnas):
    with ruta.open(encoding="utf-8-sig", newline="") as archivo:
        lector = csv.DictReader(archivo, strict=True)
        exigir(lector.fieldnames == list(columnas), f"{ruta.name}: encabezado inválido")
        filas = []
        for fila in lector:
            exigir(None not in fila and None not in fila.values(),
                   f"{ruta.name}: estructura inválida en línea {lector.line_num}")
            filas.append(fila)
        return filas


def real(valor, campo):
    try:
        numero = float(valor)
    except (ValueError, TypeError) as error:
        raise ValueError(f"{campo}: valor numérico inválido") from error
    exigir(isfinite(numero), f"{campo}: valor no finito")
    return numero


def cargar_momentos(ruta):
    claves = {(c, s, m, e)
              for c, s, m, e in product(CONDICIONES, ("error", "error_cuadrado"), METODOS, ESTIMANDOS)}
    claves |= {(c, "pfc", m, "PFC") for c, m in product(CONDICIONES, METODOS[:2])}
    claves |= {(c, "diferencia_error_cuadrado_pareada", CONTRASTE, e)
               for c, e in product(CONDICIONES, ESTIMANDOS)}
    claves |= {(c, "diferencia_pfc_pareada", CONTRASTE, "PFC") for c in CONDICIONES}

    momentos = {}
    for fila in leer_csv(ruta, COLUMNAS_MOMENTOS):
        clave = tuple(fila[c] for c in COLUMNAS_MOMENTOS[:4])
        exigir(clave in claves, f"Grupo de momentos desconocido: {clave}")
        exigir(clave not in momentos, f"Grupo de momentos duplicado: {clave}")
        exigir(fila["R"] == str(R), f"Número de réplicas inválido: {clave}")
        media = real(fila["mean"], "mean")
        m2 = real(fila["m2"], "m2")
        exigir(m2 >= 0, f"Momento central negativo: {clave}")
        if fila["serie"] == "pfc":
            exigir(0 <= media <= 1, f"Media PFC fuera de rango: {clave}")
        momentos[clave] = media, m2
    exigir(set(momentos) == claves, "Cobertura incompleta de los grupos de momentos")
    return momentos


def error_estandar(m2):
    return sqrt(m2 / (R * (R - 1)))


def intervalo(momento, familia):
    promedio, m2 = momento
    mcse = error_estandar(m2)
    inferior = promedio - CRITICOS[familia] * mcse
    superior = promedio + CRITICOS[familia] * mcse
    # La tolerancia de cotejo no modifica la regla de decisión sobre el cero.
    decision = "NO_RESUELTO_MC"
    if superior < 0:
        decision = "MICE_POLR"
    elif inferior > 0:
        decision = "MISSFOREST"
    return promedio, mcse, inferior, superior, decision


def resumir(momentos):
    resumenes = {}
    for condicion, metodo, estimando in product(CONDICIONES, METODOS, ESTIMANDOS):
        bias, m2_error = momentos[condicion, "error", metodo, estimando]
        mse, m2_cuadrado = momentos[condicion, "error_cuadrado", metodo, estimando]
        exigir(mse > 0, "RMSE nulo o inválido: el MCSE delta requiere RMSE positivo")
        exigir(abs(mse - (m2_error / R + bias**2)) <= TOLERANCIA,
               f"Momentos del error y del error cuadrado incompatibles: {condicion}, {metodo}, {estimando}")
        rmse = sqrt(mse)
        mcse_mse = error_estandar(m2_cuadrado)
        resumenes[condicion, metodo, estimando] = {
            "condition": condicion, "method": metodo, "estimand": estimando, "R": R,
            "Bias": bias, "MCSE_Bias": error_estandar(m2_error), "RMSE": rmse,
            "MCSE_RMSE": mcse_mse / (2 * rmse), "MSE": mse, "MCSE_MSE": mcse_mse,
            "mean_PFC": None, "SD_PFC": None, "MCSE_PFC": None,
        }

    for condicion, metodo in product(CONDICIONES, METODOS[:2]):
        media, m2 = momentos[condicion, "pfc", metodo, "PFC"]
        margen = {"mean_PFC": media, "SD_PFC": sqrt(m2 / (R - 1)), "MCSE_PFC": error_estandar(m2)}
        for estimando in ESTIMANDOS:
            resumenes[condicion, metodo, estimando].update(margen)

    def contraste_mse(condicion, estimando, familia):
        momento = momentos[condicion, "diferencia_error_cuadrado_pareada", CONTRASTE, estimando]
        a, b = (resumenes[condicion, m, estimando]["MSE"] for m in METODOS[:2])
        exigir(abs(momento[0] - (a - b)) <= TOLERANCIA,
               f"Media del contraste de MSE incompatible: {condicion}, {estimando}")
        return intervalo(momento, familia)

    tabla_pfc, tabla_ge40, concordancia, complementarias = [], [], [], []
    for condicion in CONDICIONES:
        comun = {"condition": condicion}
        mecanismo, tasa = condicion[:-2], int(condicion[-2:]) / 100
        a = resumenes[condicion, "MICE_POLR", PRINCIPAL]
        b = resumenes[condicion, "MISSFOREST", PRINCIPAL]
        momento = momentos[condicion, "diferencia_pfc_pareada", CONTRASTE, "PFC"]
        exigir(abs(momento[0] - (a["mean_PFC"] - b["mean_PFC"])) <= TOLERANCIA,
               f"Media del contraste de PFC incompatible: {condicion}")
        dp, mp, lp, up, p = intervalo(momento, 18)
        dq, mq, lq, uq, q = contraste_mse(condicion, PRINCIPAL, 18)
        p_resuelto, q_resuelto = p != "NO_RESUELTO_MC", q != "NO_RESUELTO_MC"
        clase = "U" if not (p_resuelto and q_resuelto) else ("S" if p == q else "D")
        tabla_pfc.append({
            **comun, "mechanism": mecanismo, "missingness": tasa, "R": R,
            "MICE": a["mean_PFC"], "MICE_SD": a["SD_PFC"], "MICE_MCSE": a["MCSE_PFC"],
            "missForest": b["mean_PFC"], "missForest_SD": b["SD_PFC"], "missForest_MCSE": b["MCSE_PFC"],
            "difference_MICE_minus_missForest": dp, "MCSE_difference": mp,
            "IMC_lower": lp, "IMC_upper": up, "decision": p,
            "resolved": p_resuelto, "exact_point_tie": dp == 0,
        })
        tabla_ge40.append({
            **comun, "R": R, "RMSE_MICE": a["RMSE"], "MCSE_RMSE_MICE": a["MCSE_RMSE"],
            "RMSE_missForest": b["RMSE"], "MCSE_RMSE_missForest": b["MCSE_RMSE"],
            "RMSE_difference_MICE_minus_missForest": a["RMSE"] - b["RMSE"],
            "MSE_difference": dq, "MCSE_MSE_difference": mq, "IMC_MSE_lower": lq, "IMC_MSE_upper": uq,
            "decision": q, "resolved": q_resuelto, "exact_point_tie": dq == 0,
        })
        concordancia.append({**comun, "PFC_decision": p, "PFC_resolved": p_resuelto,
                              "RMSE_decision": q, "RMSE_resolved": q_resuelto, "SDU": clase})
        for estimando in ESTIMANDOS:
            if estimando == PRINCIPAL:
                continue
            ca, cb = (resumenes[condicion, metodo, estimando]["RMSE"] for metodo in METODOS[:2])
            efecto, mcse, lo, hi, decision = contraste_mse(condicion, estimando, 72)
            complementarias.append({
                **comun, "mechanism": mecanismo, "missingness": tasa, "estimand": estimando, "R": R,
                "RMSE_MICE": ca, "RMSE_missForest": cb, "RMSE_difference_MICE_minus_missForest": ca - cb,
                "RMSE_MICE_pp": 100 * ca, "RMSE_missForest_pp": 100 * cb,
                "RMSE_difference_pp": 100 * (ca - cb), "delta_MSE": efecto, "MCSE_delta_MSE": mcse,
                "family": 72, "alpha_family": 0.05, "df": R - 1, "critical": CRITICOS[72],
                "IMC_lower": lo, "IMC_upper": hi, "decision": decision,
            })

    return {
        "TABLA_1_PFC.csv": (tabla_pfc, ("condition",)),
        "TABLA_2_RMSE_DELTA_GE40.csv": (tabla_ge40, ("condition",)),
        "TABLA_3_CONCORDANCIA.csv": (concordancia, ("condition",)),
        "TABLA_S1_NUEVE_ESTIMANDOS_MCSE_CCA.csv": (list(resumenes.values()), ("condition", "method", "estimand")),
        "CCA_BENCHMARK.csv": ([r for r in resumenes.values() if r["method"] == "CCA"], ("condition", "method", "estimand")),
        "CONTRASTES_COMPLEMENTARIOS_72.csv": (complementarias, ("condition", "estimand")),
    }


def cotejar(ruta, calculadas, claves):
    esperadas = {}
    for fila in leer_csv(ruta, calculadas[0]):
        clave = tuple(fila[k] for k in claves)
        exigir(clave not in esperadas, f"{ruta.name}: clave de referencia duplicada {clave}")
        esperadas[clave] = fila
    exigir(set(esperadas) == {tuple(f[k] for k in claves) for f in calculadas},
           f"{ruta.name}: cobertura distinta de la referencia")
    maxima_diferencia = 0
    for fila in calculadas:
        clave = tuple(fila[k] for k in claves)
        for campo, calculado in fila.items():
            esperado = esperadas[clave][campo]
            coincide = True
            if isinstance(calculado, bool):
                coincide = esperado == ("TRUE" if calculado else "FALSE")
            elif calculado is None:
                coincide = esperado == "NA"
            elif isinstance(calculado, int):
                coincide = esperado == str(calculado)
            elif isinstance(calculado, float):
                diferencia = abs(real(esperado, campo) - calculado)
                coincide = diferencia <= TOLERANCIA
                maxima_diferencia = max(maxima_diferencia, diferencia)
            else:
                coincide = esperado == calculado
            exigir(coincide, f"{ruta.name}: discrepancia en {clave}, {campo}")
    return maxima_diferencia


def verificar_principales(raiz):
    resultados = raiz / "resultados"
    momentos = cargar_momentos(resultados / "MOMENTOS_PRINCIPALES.csv")
    tablas = resumir(momentos)
    diferencias = {
        archivo: cotejar(resultados / "tablas" / archivo, filas, claves)
        for archivo, (filas, claves) in tablas.items()
    }
    decisiones = Counter(f["SDU"] for f in tablas["TABLA_3_CONCORDANCIA.csv"][0])
    complementarias = Counter(f["decision"] for f in tablas["CONTRASTES_COMPLEMENTARIOS_72.csv"][0])
    comprobaciones = {
        "unidades_pareadas_representadas": len(CONDICIONES) * R,
        "grupos_de_momentos": len(momentos),
        "decisiones_principales": 2 * len(CONDICIONES),
        "S_D_U": {k: decisiones[k] for k in ("S", "D", "U")},
        "resumenes_preservacion": len(tablas["TABLA_S1_NUEVE_ESTIMANDOS_MCSE_CCA.csv"][0]),
        "resultados_CCA": len(tablas["CCA_BENCHMARK.csv"][0]),
        "contrastes_complementarios": dict(complementarias),
        "maxima_diferencia_absoluta_por_tabla": diferencias,
    }
    return comprobaciones, tablas
