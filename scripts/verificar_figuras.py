"""Comprueba los datos de las figuras de desempeño y sesgo."""

from verificar_principales import CONDICIONES, ESTIMANDOS, METODOS, exigir, leer_csv, real

METODO_S1 = {"MICE-polr": "MICE_POLR", "missForest": "MISSFOREST",
             "Análisis de casos completos (CCA)": "CCA"}
CATEGORIA_S1 = {"≤20": "le20", "21–39": "21_39", "≥40": "ge40"}
SEXO_S1 = {"θH": "theta_H", "θM": "theta_M", "Δ": "Delta"}
CAMPOS_S1 = {"bias": "Bias", "mcse_bias": "MCSE_Bias", "rmse": "RMSE",
             "mcse_rmse": "MCSE_RMSE", "mse": "MSE", "mcse_mse": "MCSE_MSE"}
# La fuente de la figura conserva la precisión impresa en el suplemento (seis decimales).
TOLERANCIA_IMPRESION = 0.5e-6 + 1e-12

COLUMNAS_RESUMEN = ("condition", "method", "estimand", "R", "Bias", "MCSE_Bias", "RMSE",
                    "MCSE_RMSE", "MSE", "MCSE_MSE", "mean_PFC", "SD_PFC", "MCSE_PFC")
COLUMNAS_PFC = ("condition", "mechanism", "missingness", "R", "MICE", "MICE_SD", "MICE_MCSE",
                "missForest", "missForest_SD", "missForest_MCSE", "difference_MICE_minus_missForest",
                "MCSE_difference", "IMC_lower", "IMC_upper", "decision", "resolved", "exact_point_tie")
COLUMNAS_RMSE = ("condition", "R", "RMSE_MICE", "MCSE_RMSE_MICE", "RMSE_missForest",
                 "MCSE_RMSE_missForest", "RMSE_difference_MICE_minus_missForest", "MSE_difference",
                 "MCSE_MSE_difference", "IMC_MSE_lower", "IMC_MSE_upper", "decision", "resolved",
                 "exact_point_tie")


def datos_figuras(raiz):
    tablas = raiz / "resultados" / "tablas"
    marginales = {
        (r["condition"], r["method"], r["estimand"]): r
        for r in leer_csv(tablas / "TABLA_S1_NUEVE_ESTIMANDOS_MCSE_CCA.csv", COLUMNAS_RESUMEN)
    }

    datos_s1 = {}
    ruta = raiz / "resultados" / "S1_extraccion_verificable.csv"
    for fila in leer_csv(ruta, ("cond", "met", "sex", "cat", *CAMPOS_S1)):
        estimando = f"{SEXO_S1[fila['sex']]}_{CATEGORIA_S1[fila['cat']]}"
        clave = (fila["cond"], METODO_S1[fila["met"]], estimando)
        exigir(clave not in datos_s1 and clave in marginales, f"Clave S1 inválida: {clave}")
        datos_s1[clave] = {}
        for campo, columna in CAMPOS_S1.items():
            valor = real(fila[campo], campo)
            original = real(marginales[clave][columna], columna)
            exigir(abs(valor - original) <= TOLERANCIA_IMPRESION,
                   f"Dato impreso de la figura discrepante: {clave}, {campo}")
            datos_s1[clave][campo] = valor
    exigir(len(datos_s1) == len(CONDICIONES) * len(METODOS) * len(ESTIMANDOS)
           and datos_s1.keys() == marginales.keys(), "Cobertura de S1 inválida")

    pfc = {r["condition"]: r for r in leer_csv(tablas / "TABLA_1_PFC.csv", COLUMNAS_PFC)}
    rmse = {r["condition"]: r for r in leer_csv(tablas / "TABLA_2_RMSE_DELTA_GE40.csv", COLUMNAS_RMSE)}

    def impreso_en_pp(fila, campo):
        return float(f"{real(fila[campo], campo):.6f}") * 100

    desempeno_pfc = [[impreso_en_pp(pfc[c], f) for f in ("MICE", "missForest")] for c in CONDICIONES]
    desempeno_rmse = [[impreso_en_pp(rmse[c], f) for f in ("RMSE_MICE", "RMSE_missForest")] for c in CONDICIONES]
    cca = [100 * datos_s1[c, "CCA", "Delta_ge40"]["rmse"] for c in CONDICIONES]
    sesgos = [
        [[100 * datos_s1[c, m, e]["bias"] for c in CONDICIONES] for e in ESTIMANDOS[:6]]
        for m in METODOS[:2]
    ]
    return desempeno_pfc, desempeno_rmse, cca, sesgos


def verificar_figuras(raiz):
    pfc, rmse, cca, sesgos = datos_figuras(raiz)
    return {"figura_1_puntos": sum(map(len, pfc + rmse)) + len(cca),
            "figura_3_celdas": sum(len(fila) for bloque in sesgos for fila in bloque)}
