"""Comprueba la integridad y los resultados a partir de estadísticas por condición."""

import argparse
import csv
import hashlib
import json
import re
import sys
from pathlib import Path, PurePosixPath

MANIFIESTO = "MANIFIESTO_SHA256.txt"


def exigir(condicion, detalle):
    if not condicion:
        raise ValueError(detalle)


def verificar_integridad(raiz):
    esperados = {}
    for linea in (raiz / MANIFIESTO).read_text(encoding="utf-8").splitlines():
        huella, separador, nombre = linea.partition("  ")
        ruta = PurePosixPath(nombre)
        exigir(separador and re.fullmatch(r"[0-9a-f]{64}", huella)
               and ruta.parts and not ruta.is_absolute() and ruta.as_posix() == nombre
               and ".." not in ruta.parts and "\\" not in nombre and ":" not in nombre
               and ruta.parts[0] != ".git",
               f"Entrada inválida del manifiesto: {nombre}")
        exigir(nombre not in esperados and nombre != MANIFIESTO,
               f"Entrada duplicada o circular del manifiesto: {nombre}")
        esperados[nombre] = huella

    archivos = set()
    pendientes = [raiz]
    while pendientes:
        for p in pendientes.pop().iterdir():
            if p.parent == raiz and p.name == ".git":
                continue
            exigir(not p.is_symlink() and not p.is_junction(), f"Enlace fuera del depósito: {p.name}")
            if p.is_dir():
                pendientes.append(p)
            elif p.is_file() and p != raiz / MANIFIESTO:
                archivos.add(p.relative_to(raiz).as_posix())
    exigir(archivos == set(esperados),
           f"Membresía distinta. Faltan {sorted(esperados.keys() - archivos)}, sobran {sorted(archivos - esperados.keys())}")
    for nombre, esperado in esperados.items():
        with (raiz / nombre).open("rb") as archivo:
            calculado = hashlib.file_digest(archivo, "sha256").hexdigest()
        exigir(calculado == esperado, f"SHA-256 distinto: {nombre}")
    return len(esperados)


def guardar_tablas(salida, tablas, informe):
    salida.mkdir()
    for nombre, (filas, _) in tablas.items():
        with (salida / nombre).open("x", encoding="utf-8", newline="") as archivo:
            escritor = csv.DictWriter(archivo, fieldnames=list(filas[0]))
            escritor.writeheader()
            for fila in filas:
                escritor.writerow({
                    k: "NA" if v is None else str(v).upper() if isinstance(v, bool) else v
                    for k, v in fila.items()
                })
    with (salida / "VERIFICACION.json").open("x", encoding="utf-8") as archivo:
        json.dump(informe, archivo, ensure_ascii=False, indent=2)
        archivo.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--salida", type=Path, help="Directorio nuevo fuera del repositorio para las tablas reconstruidas")
    args = parser.parse_args()
    raiz = Path(__file__).resolve().parents[1]
    salida = args.salida.resolve() if args.salida else None
    try:
        if salida:
            exigir(not salida.is_relative_to(raiz), "La salida debe estar fuera del repositorio")
            exigir(not salida.exists() and salida.parent.is_dir(), "La salida debe ser nueva y su carpeta padre debe existir")
        archivos = verificar_integridad(raiz)
        sys.dont_write_bytecode = True
        from verificar_auxiliares import verificar_auxiliares
        from verificar_contexto import verificar_contexto
        from verificar_figuras import verificar_figuras
        from verificar_principales import verificar_principales

        principales, tablas = verificar_principales(raiz)
        auxiliares = verificar_auxiliares(raiz, tablas)
        informe = {"estado": "PASS", "archivos_sha256": archivos,
                   "principales": principales, "auxiliares": auxiliares,
                   "figuras": verificar_figuras(raiz), "contexto": verificar_contexto(raiz, tablas)}
        if salida:
            guardar_tablas(salida, tablas, informe)
        print(json.dumps(informe, ensure_ascii=False, indent=2))
    except (OSError, ValueError, csv.Error, KeyError) as error:
        parser.exit(1, f"Verificación fallida. {error}\n")


if __name__ == "__main__":
    main()
