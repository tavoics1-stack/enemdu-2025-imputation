"""Cotejo de los análisis complementarios desde momentos por condición."""

import csv
import math
import sys
from itertools import combinations, product
from pathlib import Path

TOL = 1e-12
CONDICIONES = tuple(f"{m}{t}" for m in ("MCAR", "MAR", "MNAR") for t in (10, 20, 30))
CONDICIONES_M150 = ("MCAR30", "MAR30", "MNAR30")
CLASES = ("le20", "21_39", "ge40")
ESTIMANDOS = tuple(f"theta_{s}_{k}" for s, k in product(("H", "M"), CLASES)) + tuple(
    f"Delta_{k}" for k in CLASES
)
METRICAS = ("PFC", *ESTIMANDOS)
METODOS = ("MICE_POLR", "MISSFOREST")
CRITICO_DESCRIPTIVO_49 = 2.0095752371292397

def exigir(condicion, mensaje):
    if not condicion:
        raise ValueError(mensaje)

def numero(valor):
    x = float(valor)
    exigir(math.isfinite(x), f"Valor no finito: {valor!r}")
    return x

def leer_indice(carpeta, nombre, claves, esperadas, columnas=None):
    indice = {}
    with (carpeta / nombre).open(encoding="utf-8-sig", newline="") as archivo:
        lector = csv.DictReader(archivo, strict=True)
        campos = lector.fieldnames or ()
        exigir(len(campos) == len(set(campos)) and set(claves) <= set(campos),
               f"{nombre}: encabezado inválido")
        if columnas is not None:
            exigir(tuple(campos) == tuple(columnas), f"{nombre}: columnas inesperadas")
        for fila in lector:
            exigir(None not in fila and all(v is not None for v in fila.values()),
                   f"{nombre}: fila truncada o con campos extra")
            llave = tuple(fila[k] for k in claves)
            exigir(llave not in indice, f"{nombre}: clave duplicada {llave}")
            indice[llave] = fila
    if set(indice) != set(esperadas):
        raise ValueError(f"{nombre}: cobertura incorrecta de {claves}")
    return indice

class Cotejo:
    def __init__(self):
        self.comparaciones = 0
        self.diferencia_maxima = 0.0

    def fila(self, real, esperado, etiqueta, tolerancia=TOL):
        for campo, valor in esperado.items():
            observado = real[campo]
            self.comparaciones += 1
            if valor is None:
                exigir(observado in ("", "NA"), f"{etiqueta} {campo}: se esperaba NA")
            elif isinstance(valor, float):
                diferencia = abs(numero(observado) - valor)
                exigir(diferencia <= tolerancia, f"{etiqueta} {campo}: {observado} ≠ {valor:.17g}")
                self.diferencia_maxima = max(self.diferencia_maxima, diferencia)
            else:
                exigir(observado == str(valor), f"{etiqueta} {campo}: {observado} ≠ {valor}")

    def informe(self):
        return {"comparaciones": self.comparaciones,
                "max_diferencia_absoluta": self.diferencia_maxima}

def sd_m2(n, m2):
    exigir(n > 1 and m2 >= 0, "Tamaño o momento inválido")
    return math.sqrt(m2/(n-1))

def mcse_m2(n, m2):
    return sd_m2(n,m2)/math.sqrt(n)

def momentos(fila, n):
    exigir(int(fila["n"]) == n, "Tamaño de grupo incorrecto")
    media, m2 = numero(fila["media"]), numero(fila["m2"])
    exigir(m2 >= 0,"Momento central negativo")
    return media, m2

def cercano(a, b, tema):
    exigir(abs(a-b) <= TOL, f"{tema}: agregados incompatibles")

def marginal(momentos_est, error, cuadrados, n):
    media, m2 = momentos_est
    salida = {"n":n,"estimate_mean":media,"sd_between_units":sd_m2(n,m2),
              "mcse_estimate_mean":mcse_m2(n,m2),"bias":None,"mcse_bias":None,
              "mse":None,"mcse_mse":None,"rmse":None,"mcse_rmse":None,"delta_applicable":"FALSE"}
    if error is not None:
        sesgo, mse = error[0], cuadrados[0]
        cercano(mse, sesgo**2+error[1]/n, "MSE frente a sesgo y dispersión")
        exigir(mse >= 0,"MSE negativo")
        rmse = math.sqrt(mse)
        se_mse = mcse_m2(n,cuadrados[1])
        salida.update(bias=sesgo,mcse_bias=mcse_m2(n,error[1]),mse=mse,
                      mcse_mse=se_mse,rmse=rmse,mcse_rmse=se_mse/(2*rmse) if rmse else None,
                      delta_applicable="TRUE" if rmse else "FALSE")
    return salida

def verificar_consenso(carpeta, tablas):
    auditor=Cotejo()
    metodos=("MICE_original","missForest","MENOR","MAYOR")
    pares=tuple(combinations(metodos,2))
    variables=("PFC","Delta","error","error2")
    variables_par=("pfc","delta","error","mse","rmse_delta")
    descomp=("mse_lineal","mse_cuadratico")
    claves=("condition","method","variable")
    estad=leer_indice(carpeta,"MOMENTOS_CONSENSO.csv",claves,product(CONDICIONES,metodos,variables),
                      (*claves,"n","media","m2"))
    claves=("condition","a","b","variable")
    pareados=leer_indice(carpeta,"MOMENTOS_PAREADOS_CONSENSO.csv",claves,
                         ((c,a,b,v) for c,(a,b) in product(CONDICIONES,pares)
                          for v in (*variables_par,*descomp) if v not in descomp or (a,b)==("MENOR","MAYOR")),
                         (*claves,"n","media","m2"))
    empates=leer_indice(carpeta,"EMPATES_POR_CONDICION.csv",("condition",),product(CONDICIONES))
    resumen=leer_indice(carpeta,"RESUMEN_CONSENSO_DESEMPATES.csv",("condition",),product(CONDICIONES))
    refs_pares=leer_indice(carpeta,"CONTRASTES_CONSENSO.csv",("condition","a","b"),
                          ((c,*ab) for c,ab in product(CONDICIONES,pares)))
    ordenes=leer_indice(carpeta,"ORDENES_CONSENSO.csv",("condition","metric","reference"),
                       product(CONDICIONES,("PFC","RMSE"),metodos[:2]))
    resumen_principal={(f["condition"],f["method"]):f for f in tablas["TABLA_S1_NUEVE_ESTIMANDOS_MCSE_CCA.csv"][0]
                       if f["method"] in METODOS and f["estimand"]=="Delta_ge40"}

    conteos_campos=("ties_le20_mid","ties_le20_ge40","ties_mid_ge40")
    for c in CONDICIONES:
        n=267
        fila=resumen[c,]
        control=empates[c,]
        ocultados=int(control["hidden_total"])
        conteos={k:int(control[k]) for k in conteos_campos}
        cantidad=sum(conteos.values())
        exigir(all(x>=0 for x in conteos.values()) and ocultados>0 and cantidad<=ocultados,
               f"{c}: totales de empate inválidos")
        auditor.fila(control,{"replicates":n,"observed_changed":0,"nontied_changed":0,"changes_count":cantidad},c)
        auditor.fila(fila,{"replicates":n,"hidden_total":ocultados,"ties_count":cantidad,
                           "changes_count":cantidad,"ties_rate_pooled":cantidad/ocultados,**conteos},c)
        grupos={}
        for m in metodos:
            pfc, delta, e, e2 = [momentos(estad[c,m,k],n) for k in variables]
            exigir(0 <= pfc[0] <= 1 and -1 <= delta[0] <= 1, f"{c} {m}: dominio inválido")
            a=marginal(pfc,e,e2,n)
            grupos[m]={"PFC":a["estimate_mean"],"Delta":delta[0],"RMSE":a["rmse"],"MSE":a["mse"],"error":a["bias"]}
            campos={"mean_PFC":a["estimate_mean"],"MCSE_PFC":a["mcse_estimate_mean"],
                    "Bias":a["bias"],"MCSE_Bias":a["mcse_bias"],"MSE":a["mse"],"MCSE_MSE":a["mcse_mse"],
                    "RMSE":a["rmse"],"MCSE_RMSE":a["mcse_rmse"],
                    "mean_Delta":delta[0],"MCSE_Delta":mcse_m2(n,delta[1])}
            auditor.fila(fila,{f"{k}_{m}":v for k,v in campos.items()},(c,m))
            if m in metodos[:2]:
                p=resumen_principal[c,METODOS[metodos.index(m)]]
                for k,v in (("mean_PFC","mean_PFC"),("MCSE_PFC","MCSE_PFC"),("MSE","MSE"),("Bias","Bias")):
                    cercano(campos[k],p[v],f"{c} {m}, referencia principal")
        for a,b in pares:
            dp,dd,de,dm,dz=[momentos(pareados[c,a,b,t],n) for t in variables_par]
            for momentos_d,metrica in ((dp,"PFC"),(dd,"Delta"),(de,"error"),(dm,"MSE")):
                cercano(momentos_d[0],grupos[a][metrica]-grupos[b][metrica],f"{c} {a} {b} {metrica}")
            cercano(dd[0],de[0],f"{c} {a} {b}: referencia común")
            cercano(dd[1],de[1],f"{c} {a} {b}: dispersión con referencia común")
            auditor.fila(refs_pares[c,a,b],{"mean_PFC_difference":dp[0],"MCSE_PFC_difference":mcse_m2(n,dp[1]),
                         "mean_error_difference":de[0],"MCSE_error_difference":mcse_m2(n,de[1]),
                         "mean_MSE_difference":dm[0],"MCSE_MSE_difference":mcse_m2(n,dm[1]),
                         "RMSE_difference":grupos[a]["RMSE"]-grupos[b]["RMSE"],
                         "MCSE_RMSE_difference_delta":mcse_m2(n,dz[1])},(c,a,b))
            if (a,b)==("MENOR","MAYOR"):
                componentes=[momentos(pareados[c,a,b,k],n) for k in descomp]
                cercano(-dm[0],sum(j[0] for j in componentes),f"{c}: descomposición de MSE")
                for nombre,(media,m2),s in (
                    ("Delta_shift",dd,-1),("PFC_shift",dp,-1),("MSE_shift",dm,-1),
                    ("MSE_linear_term",componentes[0],1),("MSE_quadratic_term",componentes[1],1),
                ):
                    auditor.fila(fila,{f"mean_{nombre}":s*media,f"MCSE_{nombre}":mcse_m2(n,m2)},(c,nombre))
        for t,ref in product(("PFC","RMSE"),metodos[:2]):
            menor,mayor,referencia=[grupos[m][t] for m in ("MENOR","MAYOR",ref)]
            def relacion(x):
                return "LESS" if x<referencia else "GREATER" if x>referencia else "EXACT_POINT_EQUAL"
            estilo_menor,estilo_mayor=relacion(menor),relacion(mayor)
            auditor.fila(ordenes[c,t,ref],{"MENOR":menor,"MAYOR":mayor,"original":referencia,
                         "MENOR_minus_original":menor-referencia,"MAYOR_minus_original":mayor-referencia,
                         "MAYOR_minus_MENOR":mayor-menor,"relation_MENOR":estilo_menor,
                         "relation_MAYOR":estilo_mayor,"order_changed":str(estilo_menor!=estilo_mayor).upper()},
                         (c,t,ref))
    return {"contrastes_pareados":len(refs_pares),"ordenes":len(ordenes),**auditor.informe()}

def contraste_m150(fila, a, b):
    n=50
    exigir(int(fila["n"])==n,"Tamaño de grupo incorrecto para m150")
    media, m2, d2, m2_d2=[numero(fila[k]) for k in ("media_d","m2_d","media_d2","m2_d2")]
    cercano(media,a["estimate_mean"]-b["estimate_mean"],"Diferencia pareada de estimaciones")
    cercano(d2,media**2+m2/n,"Cuadrados de diferencias de estimaciones")
    positivas,negativas=[int(fila[k]) for k in ("positivas","negativas")]
    exigir(d2>=0 and min(positivas,negativas)>=0 and positivas+negativas<=n,"Momentos o signos de diferencia inválidos")
    rms=math.sqrt(d2)
    resultado={"n":n,"mean_difference":media,"mcse_mean_difference":mcse_m2(n,m2),
               "rms_unit_change":rms,"mcse_rms_unit_change":mcse_m2(n,m2_d2)/(2*rms) if rms else None,
               "positive_fraction":positivas/n,"negative_fraction":negativas/n,
               "mse_difference":None,"mcse_mse_difference":None,"rmse_difference":None,"mcse_rmse_difference":None,
               "covariance_squared_errors":None}
    claves_mse=("media_d_mse","m2_d_mse","m2_rmse_delta","cov_errores_cuadrados")
    if a["mse"] is None:
        exigir(all(fila[k]=="" for k in claves_mse),"No corresponden errores de preservación para PFC")
    else:
        d_mse,m2_mse,m2_rmse,cov=[numero(fila[k]) for k in claves_mse]
        cercano(d_mse,a["mse"]-b["mse"],"Diferencia pareada de MSE")
        sa,sb=[m["mcse_mse"]*math.sqrt(n) for m in (a,b)]
        cercano(m2_mse/(n-1),sa*sa+sb*sb-2*cov,"Covariación de errores cuadrados")
        ra,rb=a["rmse"],b["rmse"]
        if ra and rb:
            cercano(m2_rmse/(n-1),
                    (sa/(2*ra))**2+(sb/(2*rb))**2-2*cov/(4*ra*rb),
                    "MCSE delta pareado de RMSE")
        resultado.update(mse_difference=d_mse,mcse_mse_difference=mcse_m2(n,m2_mse),
                         rmse_difference=ra-rb,mcse_rmse_difference=mcse_m2(n,m2_rmse) if ra and rb else None,
                         covariance_squared_errors=cov)
    for nombre in ("mean_difference","mse_difference","rmse_difference"):
        centro,se=resultado[nombre],resultado[f"mcse_{nombre}"]
        ancho=CRITICO_DESCRIPTIVO_49*se if se is not None else None
        resultado.update({f"{nombre}_lower_descriptive95":centro-ancho if ancho is not None else None,
                          f"{nombre}_upper_descriptive95":centro+ancho if ancho is not None else None})
    return resultado

def verificar_m150(carpeta):
    auditor=Cotejo()
    valores_k=("50","100","150")
    nombres=tuple(f"NEW_K{k}" for k in valores_k)
    metodos=("ORIGINAL_M50",*nombres,"MISSFOREST")
    cambios=(("NEW_K100","NEW_K50"),("NEW_K150","NEW_K100"),("NEW_K50","NEW_K150"),("NEW_K100","NEW_K150"))
    comparadores=(("NEW_K150","ORIGINAL_M50"),("NEW_K50","MISSFOREST"),("NEW_K100","MISSFOREST"),
                  ("NEW_K150","MISSFOREST"),("ORIGINAL_M50","MISSFOREST"))
    claves=("condition","metric","method","variable")
    esperadas=((c,t,m,v) for c,t,m in product(CONDICIONES_M150,METRICAS,metodos)
               for v in ("estimate","error","error2","within_sd","within_var")
               if v=="estimate" or (v in ("error","error2") and t!="PFC")
               or (v in ("within_sd","within_var") and m in nombres))
    estad=leer_indice(carpeta,"MOMENTOS_M150.csv",claves,esperadas,(*claves,"n","media","m2"))
    claves=("condition","metric","comparison")
    def grilla(pares):
        return ((c,t,f"{a}_MINUS_{b}") for c,t,(a,b) in product(CONDICIONES_M150,METRICAS,pares))
    pares=leer_indice(carpeta,"MOMENTOS_PAREADOS_M150.csv",claves,grilla((*cambios,*comparadores)),
                     (*claves,"n","media_d","m2_d","media_d2","m2_d2","positivas","negativas","media_d_mse",
                      "m2_d_mse","m2_rmse_delta","cov_errores_cuadrados"))
    momentos_precision=leer_indice(carpeta,"MOMENTOS_PRECISION_M150.csv",("condition","k"),
                                   product(CONDICIONES_M150,valores_k),("condition","k","n","media","m2","m3"))
    resumen=leer_indice(carpeta,"SENSIBILIDAD_K_50_100_150.csv",("condition","metric","k"),
                         product(CONDICIONES_M150,METRICAS,valores_k))
    archivos_pares=((cambios,leer_indice(carpeta,"CAMBIOS_K_PAREADOS.csv",claves,grilla(cambios))),
                    (comparadores,leer_indice(carpeta,"CONTRASTES_SENSIBILIDAD_COMPARADORES.csv",claves,grilla(comparadores))))
    signos=leer_indice(carpeta,"SIGNOS_EXPLORATORIOS_M150_MISSFOREST.csv",("condition","criterion"),
                       product(CONDICIONES_M150,("PFC","MSE_Delta_ge40")))
    precision=leer_indice(carpeta,"PRECISION_PROMEDIO_IMPUTACIONAL.csv",("condition","k"),
                         product(CONDICIONES_M150,valores_k))
    compatibilidad=leer_indice(carpeta,"COMPATIBILIDAD_S2_M.csv",("condition","diagnostic"),
                               product(CONDICIONES_M150,("CONTIGUOUS_3X50","MOD3_3X50","ORIGINAL50_VS_NEW50")))
    panela=leer_indice(carpeta,"TABLA_RESUMEN_PFC_BRECHA.csv",("condition","method"),product(CONDICIONES_M150,metodos))
    panelb=leer_indice(carpeta,"TABLA_NUEVE_ESTIMANDOS.csv",("condition","metric","method"),
                       product(CONDICIONES_M150,ESTIMANDOS,("ORIGINAL_M50","NEW_K150","MISSFOREST")))

    diag_ok={c:True for c in CONDICIONES_M150}
    for (c,d),fila in compatibilidad.items():
        centro,se=[numero(fila[k]) for k in ("mean_observed_minus_predicted_variance","mcse")]
        exigir(se>0,f"{(c,d)}: MCSE diagnóstico inválido")
        critico=2.90108659089506
        inferior,superior=centro-critico*se,centro+critico*se
        compatible=inferior<=0<=superior
        diag_ok[c]=diag_ok[c] and compatible
        auditor.fila(fila,{"n":50,"family_size":9,"critical":critico,"lower":inferior,"upper":superior,
                           "status":"NO_INCOMPATIBILITY_DETECTED" if compatible else "INCOMPATIBLE_WITH_APPROXIMATION"},(c,d))

    calculados={}
    for c,t in product(CONDICIONES_M150,METRICAS):
        for m in metodos:
            est=momentos(estad[c,t,m,"estimate"],50)
            exigir((-1 if t.startswith("Delta_") else 0)<=est[0]<=1,f"{(c,t,m)}: dominio inválido")
            error=momentos(estad[c,t,m,"error"],50) if t!="PFC" else None
            error2=momentos(estad[c,t,m,"error2"],50) if t!="PFC" else None
            g=marginal(est,error,error2,50)
            calculados[c,m,t]=g
            if (c,t,m) in panelb:
                auditor.fila(panelb[c,t,m],{"n":50,**{col:100*g[k] for col,k in (
                    ("estimate_mean_pp","estimate_mean"),("bias_pp","bias"),("MCSE_bias_pp","mcse_bias"),
                    ("RMSE_pp","rmse"),("MCSE_RMSE_pp","mcse_rmse"))}},(c,t,m))
            if m in nombres:
                k=m.removeprefix("NEW_K")
                centro_de,m2_de=momentos(estad[c,t,m,"within_sd"],50)
                centro_v,m2_v=momentos(estad[c,t,m,"within_var"],50)
                cercano(centro_v,centro_de**2+m2_de/50,"Varianza entre completaciones")
                auditor.fila(resumen[c,t,k],{**g,"method":m,"within_completion_sd_mean":centro_de,
                             "within_completion_variance_mean":centro_v},(c,t,k))
                if t=="Delta_ge40":
                    q=momentos_precision[c,k]
                    media,m2=momentos(q,50)
                    cercano(centro_v/int(k),media,"Varianza media escalada")
                    cercano(m2_v/(int(k)**2),m2,"Dispersión de varianza escalada")
                    comprobar_precision(auditor,precision[c,k],q,k,diag_ok[c],c)
        for familias, archivo in archivos_pares:
            for a,b in familias:
                etiqueta=(c,t,f"{a}_MINUS_{b}")
                salida=contraste_m150(pares[etiqueta],calculados[c,a,t],calculados[c,b,t])
                auditor.fila(archivo[etiqueta],salida,etiqueta)
                if (a,b)==("NEW_K150","MISSFOREST") and t in ("PFC","Delta_ge40"):
                    comprobar_signo_m150(auditor,signos,c,t,salida)

    for c,m in product(CONDICIONES_M150,metodos):
        pfc,delta=[calculados[c,m,t] for t in ("PFC","Delta_ge40")]
        auditor.fila(panela[c,m],{"n":50,"PFC_pp":100*pfc["estimate_mean"],"MCSE_PFC_pp":100*pfc["mcse_estimate_mean"],
                     "bias_Delta_ge40_pp":100*delta["bias"],"MCSE_bias_pp":100*delta["mcse_bias"],
                     "RMSE_Delta_ge40_pp":100*delta["rmse"],"MCSE_RMSE_pp":100*delta["mcse_rmse"]},(c,m))
    return {"resumenes":len(resumen),"contrastes_pareados":len(pares),"signos_exploratorios":len(signos),
            "precisiones":len(precision),"intervalos_diagnosticos_recalculados":len(compatibilidad),
            **auditor.informe()}

def comprobar_precision(auditor, fila, fila_q, k, diag_ok, condicion):
    centro, m2 = momentos(fila_q,50)
    de = sd_m2(50,m2)
    escala = math.sqrt(centro)
    exigir(escala > 0 and de > 0, f"{(condicion,k)}: escala de precisión inválida")
    se = mcse_m2(50,m2)/(2*escala)
    principal = k == "150"
    critico = 2.18974931618314 if principal else None
    semiancho_relativo = critico*se/escala if principal else None
    superior = escala+critico*se if principal else None
    pantalla = principal and semiancho_relativo >= .5
    ref = 0.00170468285589026
    estados = (
        (not principal,"DESCRIPTIVE_ONLY"),
        (pantalla,"INCONCLUSIVE_DELTA_HEURISTIC_SCREEN"),
        (not diag_ok,"INCONCLUSIVE_DIAGNOSTIC"),
        (principal and superior < ref,"REFERENCE_SUPPORTED_CONDITIONAL_ON_ASSUMPTIONS"),
        (True,"INCONCLUSIVE_UPPER_NOT_BELOW_REFERENCE"),
    )
    auditor.fila(fila,{
        "n":50,"metric":"Delta_ge40","q_mean":centro,"q_sd":de,
        "S_hat":escala,"mcse_delta":se,"relative_mcse":se/escala,
        "q_skewness_descriptive":numero(fila_q["m3"])/(50*de**3),
        "primary_family":str(principal).upper(),"family_size":3 if principal else None,
        "critical":critico,"upper_one_sided":superior,"reference_T":ref,"ratio_S_T":escala/ref,
        "delta_relative_halfwidth":semiancho_relativo,"delta_screen_threshold":0.5,
        "delta_heuristic_screen":str(pantalla).upper(),"diagnostic_compatibility":str(diag_ok).upper(),
        "status":next(s for ok,s in estados if ok),"historical_P0_criterion_replicated":"FALSE",
        "independence_demonstrated":"FALSE","analysis_status":"COMPLETE",
    },(condicion,k))

def comprobar_signo_m150(auditor, signos, condicion, metrica, salida):
    if metrica == "PFC":
        centro, se = (salida[c] for c in ("mean_difference","mcse_mean_difference"))
        criterio = "PFC"
    else:
        centro, se = (salida[c] for c in ("mse_difference","mcse_mse_difference"))
        criterio = "MSE_Delta_ge40"
    critico = 2.74961130864745
    inferior, superior = centro-critico*se, centro+critico*se
    decision = "FAVORS_MICE" if superior < 0 else "FAVORS_MISSFOREST" if inferior > 0 else "UNRESOLVED_MC"
    direccion = "MICE_LOWER" if centro < 0 else "MISSFOREST_LOWER" if centro > 0 else "EXACT_TIE"
    auditor.fila(signos[condicion,criterio],{
        "comparison":"NEW_K150_MINUS_MISSFOREST","n":50,"difference":centro,"mcse":se,
        "family_size":6,"critical":critico,"lower":inferior,"upper":superior,"decision":decision,
        "descriptive_direction":direccion,"confirmatory_original_family_updated":"FALSE","analysis_status":"COMPLETE",
    },(condicion,criterio))

def verificar_obs05(carpeta, principal):
    auditor = Cotejo()
    cotejo_soportes = Cotejo()
    escalares = ("recall_le20","recall_21_39","recall_ge40","ge40_verdadera","ge40_imputada","ge40_saldo")
    escala_figura = (*escalares[:3], "ge40_saldo")
    campos_soporte = tuple(f"{p}_{k}" for p,k in product(("verdadero","imputado"),CLASES))
    grilla_medidas = set(product(CONDICIONES,METODOS,escalares))
    grilla_trans = set(product(CONDICIONES,METODOS,CLASES,CLASES))
    grilla_soporte = set(product(CONDICIONES,METODOS,campos_soporte))
    claves = ("condicion","metodo","metrica")
    k_trans = ("condicion","metodo","verdad","imputada")
    k_soporte = ("condicion","metodo","soporte")
    momentos = leer_indice(carpeta,"MOMENTOS_OBS05.csv",claves,product(CONDICIONES,METODOS,(*escalares,"PFC")),
                           (*claves,"validas","suma","m2"))
    suma_trans = leer_indice(carpeta,"TOTALES_TRANSICIONES_OBS05.csv",k_trans,grilla_trans,(*k_trans,"validas","suma"))
    suma_soportes = leer_indice(carpeta,"SOPORTES_AGREGADOS_OBS05.csv",k_soporte,grilla_soporte,
                                (*k_soporte,"validas","suma","ceros"))
    res_trans = leer_indice(carpeta,"TRANSICIONES_POR_CONDICION.csv",k_trans,grilla_trans)
    res_escalar = leer_indice(carpeta,"METRICAS_POR_CONDICION.csv",claves,grilla_medidas)
    res_soporte = leer_indice(carpeta,"SOPORTES_POR_CONDICION.csv",k_soporte,grilla_soporte,
                             (*k_soporte,"media","ceros"))
    figura = leer_indice(carpeta,"DATOS_FIGURA_OBS05.csv",claves,product(CONDICIONES,METODOS,escala_figura),
                         (*claves,"media"))
    medias = {}
    for clave, fila in momentos.items():
        c,m,t = clave
        n = int(fila["validas"])
        total, m2 = [numero(fila[k]) for k in ("suma","m2")]
        exigir(n == 267 and m2 >= 0, f"{clave}: momentos o cobertura inválidos")
        media, de = total/n, math.sqrt(m2/(n-1))
        se = de / math.sqrt(n)
        exigir((-1 if t=="ge40_saldo" else 0) <= media <= 1, f"{clave}: media fuera de dominio")
        medias[clave] = media
        if t=="PFC":
            agregados = principal[c,m]
            auditor.fila({"media":str(media),"mcse":str(se)},
                         {"media":agregados["mean_PFC"],"mcse":agregados["MCSE_PFC"]},clave)
        else:
            auditor.fila(res_escalar[clave],{"media":media,"de":de,"mcse":se,"validas":n,"indefinidas":0},clave)
    for (c,m,actual), grupo in ((k,[suma_trans[(*k,b)] for b in CLASES]) for k in product(CONDICIONES,METODOS,CLASES)):
        ns = {int(u["validas"]) for u in grupo}
        exigir(ns=={267}, f"{(c,m,actual)}: cobertura de fila incoherente")
        n = next(iter(ns))
        props = [numero(u["suma"])/n for u in grupo]
        exigir(all(0 <= v <= 1 for v in props) and abs(math.fsum(props)-1) <= TOL,
               f"{(c,m,actual)}: perfil de fila fuera de dominio")
        exigir(abs(props[CLASES.index(actual)]-medias[c,m,f"recall_{actual}"])<=TOL,
               f"{(c,m,actual)}: diagonal de perfil incoherente")
        for b,v in zip(CLASES,props,strict=True):
            auditor.fila(res_trans[c,m,actual,b],
                         {"proporcion_media":v,"validas":n,"indefinidas":267-n},(c,m,actual,b))
    for clave, fila in suma_soportes.items():
        n, ceros = [int(fila[k]) for k in ("validas","ceros")]
        total = numero(fila["suma"])
        exigir(n==267 and 0 <= ceros <= n and total >= 0, f"{clave}: soporte inválido")
        media = total/n
        # El CSV histórico de soportes usa 15 cifras significativas.
        unidad_decimal = 10**(math.floor(math.log10(media))-14) if media else 0
        limite = unidad_decimal/2 + 2*sys.float_info.epsilon*media
        cotejo_soportes.fila(res_soporte[clave],{"media":media,"ceros":ceros},clave,limite)
    for c,m in product(CONDICIONES,METODOS):
        v,p,s = [medias[c,m,k] for k in ("ge40_verdadera","ge40_imputada","ge40_saldo")]
        exigir(abs((p-v)-s)<=TOL, f"{(c,m)}: saldo incoherente")
        exigir(abs(v-medias[c,METODOS[0],"ge40_verdadera"])<=TOL, f"{(c,m)}: margen verdadero no pareado")
        sumas = []
        for pref in ("verdadero","imputado"):
            valores = [numero(suma_soportes[c,m,f"{pref}_{k}"]["suma"]) for k in CLASES]
            sumas.append(math.fsum(valores))
        exigir(abs(sumas[0]-sumas[1]) <= TOL * max(1,sumas[0]) and sumas[0]>0,
               f"{(c,m)}: totales de soportes de fila y columna distintos")
    for clave, fila in figura.items():
        auditor.fila(fila,{"media":medias[clave]},clave)
        auditor.fila(fila,{"media":numero(res_escalar[clave]["media"])},clave)
    return {"perfiles":len(res_trans),"escalares":len(res_escalar),"soportes":len(res_soporte),
            "pfc_agregadas":len(CONDICIONES)*len(METODOS),"puntos_figura":len(figura),
            "serializacion_soportes":cotejo_soportes.informe(),**auditor.informe()}

def verificar_diagnosticos(carpeta, tablas):
    auditor=Cotejo()
    eventos=leer_indice(carpeta,"EVENTOS_MICE_POR_CONDICION.csv",("condition",),product(CONDICIONES))
    trazas=leer_indice(carpeta,"RESUMEN_TRAZAS_POR_CONDICION.csv",("condition","trace"),
                        product(CONDICIONES,("chainMean","chainVar")))
    completaciones=leer_indice(carpeta,"RESUMEN_COMPLETACIONES_POR_CONDICION.csv",("condition","metric"),
                                product(CONDICIONES,METRICAS))
    particiones={"all50":50,"even25":25,"first10":10,"first20":20,"first25":25,"last25":25,"odd25":25}
    bloques=leer_indice(carpeta,"SENSIBILIDAD_K_COMPLETACIONES.csv",("condition","metric","partition"),
                        product(CONDICIONES,METRICAS,particiones))
    principal={(f["condition"],f["estimand"]):f for f in tablas["TABLA_S1_NUEVE_ESTIMANDOS_MCSE_CCA.csv"][0]
               if f["method"]=="MICE_POLR"}
    contraste={(f["condition"],f["estimand"]):(f["delta_MSE"],f["MCSE_delta_MSE"],
                f["RMSE_difference_MICE_minus_missForest"])
               for f in tablas["CONTRASTES_COMPLEMENTARIOS_72.csv"][0]}
    for f in tablas["TABLA_2_RMSE_DELTA_GE40.csv"][0]:
        contraste[f["condition"],"Delta_ge40"]=(f["MSE_difference"],f["MCSE_MSE_difference"],
                                                f["RMSE_difference_MICE_minus_missForest"])
    pfc={f["condition"]:f for f in tablas["TABLA_1_PFC.csv"][0]}

    for (c,),fila in eventos.items():
        afectados,causas=int(fila["adapted_units"]),int(fila["structural_causes"])
        exigir(0<=afectados<=267 and causas>=afectados,f"{c}: recuentos de eventos inválidos")
        auditor.fila(fila,{"units":267,"no_events_units":267-afectados,"adapted_rate":afectados/267,
                          "chainMean_available_units":267,"chainVar_available_units":267,
                          "event_rows":afectados*1000,"column_incidents":causas*1000},c)
        for traza in ("chainMean","chainVar"):
            auditor.fila(trazas[c,traza],{"units":267,"expected_condition_units":267,"structure_valid":267},(c,traza))
    for (c,t,particion),fila in bloques.items():
        auditor.fila(fila,{"R":267,"k":particiones[particion]},(c,t,particion))
        if particion!="all50":
            continue
        if t=="PFC":
            x=pfc[c]
            esperado={"mean_estimate":x["MICE"],"MCSE_mean":x["MICE_MCSE"],
                      "difference_PFC_vsMF":x["difference_MICE_minus_missForest"],
                      "MCSE_difference_PFC_vsMF":x["MCSE_difference"]}
            esperado.update({k:None for k in ("Bias","MCSE_Bias","MSE","MCSE_MSE","RMSE","MCSE_RMSE_delta",
                                             "difference_MSE_vsMF","MCSE_difference_MSE_vsMF","difference_RMSE_vsMF")})
        else:
            x=principal[c,t]
            esperado={k:x[k] for k in ("Bias","MCSE_Bias","MSE","MCSE_MSE","RMSE")}
            a,b,d=contraste[c,t]
            esperado.update(MCSE_RMSE_delta=x["MCSE_RMSE"],difference_MSE_vsMF=a,
                           MCSE_difference_MSE_vsMF=b,difference_RMSE_vsMF=d,
                           difference_PFC_vsMF=None,MCSE_difference_PFC_vsMF=None)
        auditor.fila(fila,esperado,(c,t))
    for (c,t),fila in completaciones.items():
        auditor.fila(fila,{"R":267},(c,t))
        if t=="Delta_ge40":
            ref=0.00170468285589026
            auditor.fila(fila,{"historical_T":ref,"noise_over_historical_T":
                              numero(fila["conditional_mean_noise_RMS"])/ref},(c,t))
    return {"cotejo_de_campos_del_bloque_all50":len(CONDICIONES)*len(METRICAS),
            "trazas_archivadas":len(trazas),"bloques_archivados":len(bloques),
            "resumenes_de_completaciones_archivados":len(completaciones),
            "unidades_con_eventos":sum(int(u["adapted_units"]) for u in eventos.values()),
            "eventos_registrados":sum(int(u["event_rows"]) for u in eventos.values()),
            **auditor.informe()}

def verificar_auxiliares(raiz: Path, tablas: dict) -> dict:
    """Coteja los resultados que se pueden reconstruir a partir de agregados."""
    carpeta=raiz/"resultados/auxiliares"
    principal={(f["condition"],f["method"]):f for f in tablas["TABLA_S1_NUEVE_ESTIMANDOS_MCSE_CCA.csv"][0]
               if f["method"] in METODOS and f["estimand"]=="Delta_ge40"}
    return {
        "consenso":verificar_consenso(carpeta,tablas),
        "sensibilidad_m150":verificar_m150(carpeta),
        "perfiles_por_categoria":verificar_obs05(carpeta,principal),
        "diagnosticos_MICE":verificar_diagnosticos(carpeta,tablas),
    }
