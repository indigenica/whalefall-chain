"""Aplicar las puertas y veredictos preregistrados de U73 (ESPEC_U73)."""
import json
from pathlib import Path

import numpy as np

RES = Path(__file__).absolute().parents[2] / "results/u73"
TAU_E = 6.5


def cargar(nombre):
    p = RES / (nombre + ".json")
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def final(d):
    f = [x for x in d["filas"] if abs(x["tau"] - TAU_E) < 1e-9]
    return f[0] if f else None


def intervalo(valores, rng, n=10_000):
    v = np.asarray(valores)
    medias = v[rng.integers(0, len(v), (n, len(v)))].mean(axis=1)
    return float(v.mean()), [float(np.percentile(medias, 16)), float(np.percentile(medias, 84))]


def main():
    lista = cargar("parches")
    ctrl = cargar("controles")
    g1 = cargar("g1")
    out = {"G0": bool(ctrl and ctrl.get("pasa")), "G1": bool(g1 and g1.get("tau_s") is not None)}
    if not (out["G0"] and out["G1"] and lista):
        out["veredicto"] = "INCONCLUSO"
        return out
    out["tau_s"] = lista["tau_s"]
    d = {p["id"]: cargar("parches/" + p["id"]) for p in lista["parches"]}
    faltan = [k for k, v in d.items() if not (v and v.get("completo"))]
    out["G4"] = not faltan
    out["faltan"] = faltan
    if faltan:
        out["veredicto"] = "INCONCLUSO"
        return out
    fin = {k: final(v) for k, v in d.items()}
    ids = lambda fila, r: sorted(k for k, v in d.items() if v["fila"] == fila and v["r"] == r)
    fino, grueso = sorted(float(r) for r in lista["n_fino"])     # 0,5 y 1,0 en la ficha

    # G2 · causalidad: T_m (r=0,5) frente a Z_m con margen +1
    lt = lz = 0.
    inter = union = 0
    for z in ids("Z", fino):
        t = z.replace("Z_", "T_")  # mismo índice de tesela y mismo refinamiento
        lt += fin[t]["L_c"]
        lz += fin[z]["L_c"]
        a = {tuple(x) for x in fin[t]["negativas_globales"]}
        b = {tuple(x) for x in fin[z]["negativas_globales"]}
        inter += len(a & b)
        union += len(a | b)
    rel = abs(lz - lt)/lt if lt > 0 else (0. if lz == 0 else None)     # None: indefinida, la puerta falla
    jac = inter/union if union else 1.
    out["G2"] = {"L_T": lt, "L_Z": lz, "rel": rel, "jaccard": jac, "pasa": rel is not None and rel <= .05 and jac >= .9}

    # G3 · convergencia de la longitud en T
    l05 = sum(fin[k]["L_c"] for k in ids("T", fino))
    l10 = sum(fin[k]["L_c"] for k in ids("T", grueso))
    rel3 = abs(l05 - l10)/l05 if l05 > 0 else (0. if l10 == 0 else None)
    out["G3"] = {"L_05": l05, "L_10": l10, "rel": rel3, "pasa": rel3 is not None and rel3 <= .10}

    # O1 · núcleos en las caras de U72
    caras = [fin[k]["cara"] for k in ids("K", fino)]
    impares = sum(c["impar"] for c in caras)
    out["O1"] = {"impares": impares, "de": len(caras), "caras": caras,
                 "veredicto": ("NÚCLEOS RESUELTOS" if impares >= 7 and out["G3"]["pasa"]
                               else "CONTORNOS SIN NÚCLEO COMÚN")}

    # O2 · xi_H al nacer (T, r=0,5) y O3 · segunda semilla
    rng = np.random.default_rng(73)
    for clave, fila in (("O2", "T"), ("O3", "T2")):
        xs = [fin[k]["xi_H"] for k in ids(fila, fino)]
        media, ci = intervalo(xs, rng)
        out[clave] = {"xi_H": media, "ic68": ci, "xi_t": 16/9*media, "n_teselas": len(xs),
                      "ell": fin[ids(fila, fino)[0]]["ell"]}
    lo, hi = out["O2"]["ic68"]
    out["O2"]["veredicto"] = ("NACIMIENTO DISPERSO" if hi <= .15 else
                              "NACIMIENTO DENSO" if lo >= .30 else "INTERMEDIO")
    out["O4"] = {k: fin[k]["energia"] for k in ids("T", fino)}
    # O5 según la enmienda del 2026-12-09 00:48 (Madrid): solo con G2 y G3 en verde, y 0,02–0,05 como extrapolación
    xi = out["O2"]["xi_H"]
    if not (out["G2"]["pasa"] and out["G3"]["pasa"]):
        out["O5"] = "SIN INTERPRETAR (falla G2 o G3)"
    elif xi >= .05:
        out["O5"] = "CUBIERTO POR U67c (OLVIDA): la abundancia no cambia"
    elif xi >= .02:
        out["O5"] = "CUBIERTO SOLO POR EXTRAPOLACIÓN DE U67c (0,02 ≤ ξ_H < 0,05)"
    else:
        out["O5"] = "FUERA DE LO CUBIERTO POR U67c"

    if not out["G2"]["pasa"]:
        out["veredicto"] = "INCONCLUSO"
    elif not out["G3"]["pasa"]:
        out["veredicto"] = "LONGITUD NO CONVERGIDA"
    else:
        out["veredicto"] = f'{out["O1"]["veredicto"]} · {out["O2"]["veredicto"]}'
    return out


if __name__ == "__main__":
    r = main()
    (RES / "lectura.json").write_text(json.dumps(r, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                                      encoding="utf-8")
    print(r["veredicto"])
