"""U76 · W-grav with minimal coupling (xi = 0) and xi = 1/12, with the corrected integrator of U75b (ESPEC_U76.md).

Rows X0 (xi = 0, delta = -1/6) and X1 (xi = 1/12, delta = -1/12) on the pole plateau, masses 2.0-7.0 m_chi; controls 1-5, 7
on the two rows that bracket each crossing, and 6c (this code reproduces the U75b row delta = 0, 3.1 m_chi).  Modes are
cached in results/u76/modes.jsonl; the result goes to results/u76_xi0.json.

    python3 -B chain/u76_xi0.py --procs 4"""
import argparse, json, time
import numpy as np
from ucommon import ROOT, save
import u75_wgrav_capa as M
import u75b_proyeccion as B
import u71b_entropia as E

W = M.W; MPL = M.MPL
OUT = ROOT / "results" / "u76"; OUT.mkdir(parents=True, exist_ok=True)
B.CACHE = OUT / "modes.jsonl"                     # B.run and B.load_cache write and read here
ROWS = {"X0": -1 / 6, "X1": -1 / 12}             # delta = xi - 1/6
MASSES = [2.0, 2.4, 2.8, 3.1, 3.4, 3.7, 4.0, 4.6, 5.3, 6.0, 7.0]
BAND = M.BAND                                    # (3.04, 3.67) m_chi, pole (ESPEC_U75 §4)
rt = B.rt


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--procs", type=int, default=4); args = ap.parse_args()
    t0 = time.time()
    M.setup_plateaus()
    teff = E.t_eff_chain(M.PLAT["pole"]["s2"]); mc = M.PLAT["pole"]["par"]["m_chi"] * MPL
    for kind in ("main", "long", "half"): B.bgx("pole", kind)
    done = B.load_cache()
    tasks = [t for d in ROWS.values() for m in MASSES for t in rt("pole", d, m)] + rt("pole", 0.0, 3.1)
    done = B.run(tasks, args.procs, done)

    def nr_of(d, m, n=32, ratio=B.RATIO, kind="main", lo=0.02, hi=4.):
        ts = rt("pole", d, m, n, ratio, kind, lo, hi)
        b2 = np.array([done[tuple(t)][0] for t in ts]); err = max(done[tuple(t)][1] for t in ts)
        return M.n_over_rho(B.bgx("pole", kind), m, b2, n, lo, hi, M.PLAT["pole"]["par"]["m_chi"]), err

    def cross_of(d, marked=()):
        rows = []
        for m in MASSES:
            n_r, err = nr_of(d, m)
            rows.append(dict(m_over_mchi=m, m_GeV=m * mc, n_over_rho=n_r, wronskian=err,
                             omega_h2=W.OMEGA_H2_PER_GEV_Y * m * mc * (n_r / MPL * 0.75 * teff)))

        def cross_rows(rs):
            c = M.crossing(np.array([r["m_GeV"] for r in rs]), np.array([r["omega_h2"] for r in rs]), mc)
            if c: c["bracket_masses"] = [rs[c["bracket"][0]]["m_over_mchi"], rs[c["bracket"][1]]["m_over_mchi"]]
            return c
        c = cross_rows(rows); explo = None
        if c and set(c["bracket_masses"]) & set(marked):
            explo = cross_rows([r for r in rows if r["m_over_mchi"] not in marked]); c = None; status = "CRUCE_INVALIDO"
        else:
            oms = [r["omega_h2"] for r in rows]
            status = "CRUCE" if c else ("SIN_CRUCE_SOBRE" if min(oms) > 0.12 else "SIN_CRUCE_BAJO")
        return rows, c, status, explo

    first = {k: cross_of(d) for k, d in ROWS.items()}
    ctrl = {k: first[k][1]["bracket_masses"] for k in ROWS if first[k][1]}
    tasks = []
    for k, ms in ctrl.items():
        d = ROWS[k]
        for m in ms:
            tasks += (rt("pole", d, m, n=48) + rt("pole", d, m, kind="long") + rt("pole", d, m, lo=0.01, hi=6.)
                      + rt("pole", d, m, ratio=1600.) + rt("pole", d, m, kind="half"))
    done = B.run(tasks, args.procs, done)

    controls, marked = {}, {}
    wr = max(e for _, e in done.values()); controls["1_wronskian_max"] = wr
    for k, ms in ctrl.items():
        d = ROWS[k]
        for m in ms:
            base = nr_of(d, m)[0]
            c = {"2_k48": nr_of(d, m, n=48)[0] / base - 1, "3_tstop2": nr_of(d, m, kind="long")[0] / base - 1,
                 "4_ratio1600": nr_of(d, m, ratio=1600.)[0] / base - 1, "5_window_0.01_6": nr_of(d, m, lo=0.01, hi=6.)[0] / base - 1,
                 "7_half_period": nr_of(d, m, kind="half")[0] / base - 1}
            ok = (abs(c["2_k48"]) < 0.05 and abs(c["3_tstop2"]) < 0.03 and abs(c["4_ratio1600"]) < 0.03
                  and abs(c["5_window_0.01_6"]) < 0.03 and abs(c["7_half_period"]) < 0.01)
            c["pass"] = bool(ok and wr < 1e-6); controls[f"{k}|m={m}"] = c
            if not c["pass"]: marked.setdefault(k, set()).add(m)
    u75b = json.loads((ROOT / "results" / "u75b_proyeccion.json").read_text())["A"]["0.0"]["rows"]
    ref = next(r for r in u75b if r["m_over_mchi"] == 3.1)["n_over_rho"]
    controls["6c_vs_U75b_delta0_3.1"] = nr_of(0.0, 3.1)[0] / ref - 1
    controls["6c_pass"] = bool(abs(controls["6c_vs_U75b_delta0_3.1"]) < 1e-6)

    out = dict(espec="docs/preregistros/ESPEC_U76.md", method="U75b: second-order adiabatic vacuum and projection, start at k/aH = 800",
               plateau="pole", T_eff_GeV=teff, m_chi_GeV=mc, band_m_over_mchi=list(BAND), controls=controls, rows={})
    for k, d in ROWS.items():
        rows, c, status, explo = cross_of(d, marked=marked.get(k, ()))
        out["rows"][k] = dict(xi=1 / 6 + d, delta=d, rows=rows, crossing=c, status=status, marked=sorted(marked.get(k, ())),
                              crossing_exploratory=explo)
    x0 = out["rows"]["X0"]; c0 = x0["crossing"]
    ctrl0 = controls["6c_pass"] and all(controls[f"X0|m={m}"]["pass"] for m in ctrl.get("X0", []))
    if not controls["6c_pass"] or x0["status"] == "CRUCE_INVALIDO" or (c0 and not ctrl0): v = "NO_ADMISIBLE"
    elif x0["status"] == "SIN_CRUCE_SOBRE": v = "XI0_SOBREPRODUCE"
    elif x0["status"] == "SIN_CRUCE_BAJO": v = "XI0_INFRAPRODUCE"
    elif BAND[0] <= c0["m_star_over_mchi"] <= BAND[1]: v = "XI0_CIERRA_EN_BANDA"
    else: v = "XI0_CIERRA_FUERA_DE_BANDA"
    if c0:
        m0 = c0["m_star_over_mchi"]
        out["X0_distance_to_band"] = 0.0 if BAND[0] <= m0 <= BAND[1] else (m0 / BAND[1] - 1 if m0 > BAND[1] else m0 / BAND[0] - 1)
    out["m_star_by_xi"] = {"0": (c0 or {}).get("m_star_over_mchi"), "1/12": (out["rows"]["X1"]["crossing"] or {}).get("m_star_over_mchi"),
                           "1/6 (U75b)": json.loads((ROOT / "results" / "u75b_proyeccion.json").read_text())["C"]["m_star_over_mchi"]}
    out["verdict_U76"] = v; out["seconds"] = time.time() - t0
    save("u76_xi0.json", out)
    print(json.dumps(dict(verdict=v, m_star_by_xi=out["m_star_by_xi"], status={k: out["rows"][k]["status"] for k in ROWS},
                          controls={k: c for k, c in controls.items()}), indent=1, default=str), flush=True)


if __name__ == "__main__":
    main()
