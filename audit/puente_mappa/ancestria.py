"""Lectura a posteriori de cuánto del patrón final ya dibujaba la semilla débil."""
import json

import numpy as np

from contornos import medir, proyectivo
from leer_u72 import RES, cargar
from seed import Semilla
from u72 import TAUS


def mascara_geometrica(s, N, i, subdivisiones):
    q = s.construir(N, i)
    g = proyectivo(q[::N//16, ::N//16, ::N//16])[0].mean()
    # Un factor positivo común deja intactas las direcciones propias. Usar
    # esta salida solo para comparar geometría a amplitud relativa común.
    normalizado = q / g
    f = medir(normalizado, 16, subdivisiones)
    return set(f["negativas_indices"])


def main():
    s = cargar("lectura")
    if s.get("veredicto") != "PERSISTENCIA RESUELTA EN CONTORNOS":
        raise RuntimeError("Hace falta la lectura terminada de U72")
    mejor = max(s["ventanas_comunes"], key=lambda x: x["n"])
    s1049 = Semilla(1049, TAUS)
    s2081 = Semilla(2081, TAUS)
    otras = max(s["ventanas_segunda_semilla"], key=lambda x: x["n"])
    info = {"ventana_1049": mejor["tau"], "ventana_2081": otras["tau"], "pruebas": {}}
    for sem, N, ventanas, subdivisiones in ((s1049, 64, mejor, 4), (s1049, 96, mejor, 4),
                                            (s2081, 64, otras, 4), (s1049, 64, mejor, 16),
                                            (s1049, 96, mejor, 16), (s2081, 96, otras, 16)):
        rango = set(ventanas["caras"])
        i = int(np.flatnonzero(TAUS == ventanas["tau"][0])[0])
        temprano = mascara_geometrica(sem, N, 0, subdivisiones)
        contemporaneo = mascara_geometrica(sem, N, i, subdivisiones)
        cruzado = mascara_geometrica(s2081 if sem is s1049 else s1049, N, 0, subdivisiones)
        clave = f"{1049 if sem is s1049 else 2081}_N{N}_sub{subdivisiones}"
        info["pruebas"][clave] = {
            "persistentes": len(rango), "ya_trazadas_en_semilla": len(rango & temprano),
            "trazadas_por_lineal_mismo_tiempo": len(rango & contemporaneo),
            "fondo_misma_medida_otra_semilla": len(rango & cruzado),
            "total_negativo_semilla_normalizada": len(temprano),
        }
    x = s1049.construir(64, 0)[::4, ::4, ::4]
    y = s1049.construir(96, 0)[::6, ::6, ::6]
    info["semillas_diferencia_en_malla_comun"] = float(np.max(np.abs(x-y)))
    (RES / "ancestria.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(info, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
