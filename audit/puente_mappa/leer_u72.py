"""Aplicar las puertas preregistradas de U72 y resumir convergencia."""
import json
from pathlib import Path

import numpy as np

from seed import L, EXPO, M_R, fondo, transferencia

RES = Path(__file__).absolute().parents[2] / "results/u72"


def cargar(nombre):
    p = RES / (nombre + ".json")
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}


def negativos(fila, G=16, piso="0.05"):
    return fila["contornos"][str(G)]["por_brecha"][piso]["negativas"]


def persistencias(series):
    ventanas = []
    for i in range(len(series[0])-2):
        filas = [f for s in series for f in s[i:i+3]]
        if not all(f["contornos"]["16"]["orden"] >= .5 and negativos(f, 8) > 0 for f in filas):
            continue
        indices = set.intersection(*(set(f["contornos"]["16"]["negativas_indices"]) for f in filas))
        ventanas.append({"tau": [f["tau"] for f in series[0][i:i+3]], "n": len(indices),
                         "caras": sorted(indices)})
    return ventanas


def main():
    a, b, c, d, lin = (cargar(k) for k in ("A", "B", "C", "D", "L"))
    control = cargar("controles")
    series = [x.get("filas", []) for x in (a, b, c)]
    completos = bool(control) and all(x.get("completo") for x in (a, b, c))
    inicial = completos and all(s[0]["rms"] < .10 and s[0]["contornos"]["16"]["orden"] < .5 for s in series)
    orden = inicial and all(any(f["contornos"]["16"]["orden"] >= .5 for f in s) for s in series)
    ventanas = persistencias(series) if completos else []
    mejor = max(ventanas, key=lambda x: x["n"], default=None)
    if not inicial:
        veredicto = "INCONCLUSA"
    elif orden and mejor and mejor["n"] >= 5:
        veredicto = "PERSISTENCIA RESUELTA EN CONTORNOS"
    else:
        veredicto = "SIN PERSISTENCIA COMUN MEDIDA"
    segunda = persistencias([d["filas"]]) if d.get("completo") else []
    taus = np.asarray([f["tau"] for f in a.get("filas", [])])
    infrarrojo = []
    if len(taus):
        ks = np.geomspace(1e-4, 1, 200)
        g, _ = transferencia(ks, taus)
        pico = ks[np.argmax(ks[:, None]**EXPO * g**2, axis=0)]
        a_f, H = fondo(taus)
        for t, k, X in zip(taus, pico, a_f * H):
            infrarrojo.append({"tau": t, "k_min": 2*np.pi/L, "k_pico": float(k),
                               "k_pico_sobre_aH": float(k/X)})
    out = {"veredicto": veredicto, "controles": bool(control), "completos": completos,
           "semillas_debiles": inicial, "orden_extendido": orden, "ventanas_comunes": ventanas,
           "ventanas_segunda_semilla": segunda, "infrarrojo_estimado": infrarrojo,
           "m_r_Hstar": M_R, "filas": {}}
    for nombre, pack in (("A", a), ("B", b), ("C", c), ("D", d), ("L", lin)):
        f = pack.get("filas", [])
        out["filas"][nombre] = [
            {"tau": x["tau"], "ell": x["ell"], "a": x["a"], "amr_dx": x["a_mr_dx"], "rms": x["rms"],
             "orden": x["contornos"]["16"]["orden"], "brecha": x["contornos"]["16"]["gap_mean"],
             "bruto_16": x["contornos"]["16"]["negativas_brutas"], "certificadas_16": negativos(x),
             "certificadas_8": negativos(x, 8),
             "indeterminadas_16": x["contornos"]["16"]["por_brecha"]["0.05"]["indeterminadas"]} for x in f]
    if completos:
        (RES / "lectura.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"{veredicto}. Mejor ventana común: {None if mejor is None else (mejor['tau'], mejor['n'])}.")


if __name__ == "__main__":
    main()
