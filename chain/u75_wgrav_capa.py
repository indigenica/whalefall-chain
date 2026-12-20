"""U75 (docs/preregistros/ESPEC_U75.md): the W-grav dark layer.  (A) tolerance of m* to xi = 1/6 + delta on the pole plateau,
(B) m* with the 10-level sum plateau, (C) the direct crossing between 2.8 and 4 m_chi.  Re-uses the U71 mode integrator
(chain/u71_wgrav.py: Background, scalar_beta2) unchanged and the U71b abundance conversion (T_eff from the comoving entropy,
chain/u71b_entropia.py: t_eff_chain).

Each mode is appended to results/u75/modes.jsonl as it finishes, so a restarted run skips what is done.

    nohup python3 -B chain/u75_wgrav_capa.py --procs 4 > results/u75/produce.out 2>&1 &   ->  results/u75_wgrav_capa.json"""
import argparse, json, math, time
from multiprocessing import Pool
import numpy as np
from ucommon import ROOT, save
import u22_pole as U
import u71_wgrav as W
import u71b_entropia as E

MPL = W.MPL
DELTAS = [-0.05, -0.02, -0.01, -0.005, -0.002, 0.0, 0.002, 0.005, 0.01, 0.02, 0.05]
MASSES = [2.0, 2.4, 2.8, 3.1, 3.4, 3.7, 4.0, 4.6, 5.3]
U71_AFTER = 2.0e7                                # U71's integration after the end of inflation (~118 oscillations), pole
BAND = (3.04, 3.67)                              # ESPEC §4: m*/m_chi band of corrected U71 (T_eff x 1/3 to x 3), pole
M_STAR_U71B = 3.343
OUT = ROOT / "results" / "u75"; OUT.mkdir(parents=True, exist_ok=True)
CACHE = OUT / "modes.jsonl"
PLAT = {}                                        # plateau -> dict(par, after, x0); setup_plateaus() fills it in the parent and in each worker


def setup_pole():
    s2 = U.s2_pole(U.C_FIT)
    return s2, dict(V0=float(s2["V0"]), C=U.C_FIT, m_chi=float(s2["m_chi"])), 3.0


def setup_sum():
    import thermal
    nr = thermal.normalize_continuous(2e-10)
    return nr, dict(V0=float(nr["V0"]), m_chi=float(nr["m_chi"])), float(nr["chi_star"])


def setup_plateaus():
    """Fill PLAT for both plateaus. Also the Pool initializer: with `spawn` (Windows, macOS) the workers import this module
    with an empty PLAT and inherit nothing from the parent (Codex review, 9 Dec 2026)."""
    s2p, parp, x0p = setup_pole(); s2s, pars, x0s = setup_sum()
    PLAT["pole"] = dict(par=parp, after=U71_AFTER, x0=x0p, s2=s2p)
    PLAT["sum"] = dict(par=pars, after=U71_AFTER * parp["m_chi"] / pars["m_chi"], x0=x0s, s2=s2s)   # same number of oscillations


def use(plateau):
    """Point the U71 module at this plateau's potential (V, dV are looked up at call time in W's globals)."""
    p = PLAT[plateau]; W.PAR.clear(); W.PAR.update(p["par"])
    if plateau == "pole":
        W.V = lambda x: p["par"]["V0"] * (1 - p["par"]["C"] / math.sqrt(x * x + p["par"]["C"] ** 2))
        W.dV = lambda x: p["par"]["V0"] * p["par"]["C"] * x / (x * x + p["par"]["C"] ** 2) ** 1.5
    else:
        from common import Potential
        pot = Potential(p["par"]["V0"], 10)
        W.V = lambda x: float(pot.values(x)[0]); W.dV = lambda x: float(pot.values(x)[1])
    W.hub = lambda x, v: math.sqrt((v * v / 2 + W.V(x)) / 3)


BGS = {}


def bg(plateau, kind):
    key = (plateau, kind)
    if key not in BGS:
        use(plateau); p = PLAT[plateau]
        if kind == "main": BGS[key] = W.Background(p["after"], p["x0"])
        else: m = bg(plateau, "main"); use(plateau); BGS[key] = W.Background(2 * m.t_stop - m.t_end, p["x0"])
    use(plateau)
    return BGS[key]


def kgrid(n, lo=0.02, hi=4.): return np.geomspace(lo, hi, n)


def mode(task):
    plateau, delta, mr, n, i, ratio, kind, lo, hi = task
    b = bg(plateau, kind); mass = mr * W.PAR["m_chi"]; k = kgrid(n, lo, hi)[i] * math.exp(b.la_end) * mass
    b2, err = W.scalar_beta2(b, mass, k, 1 / 6 + delta, ratio)
    return task, b2, err


def n_over_rho(b, mr, beta2, n, lo, hi, m_chi):
    ks = kgrid(n, lo, hi) * math.exp(b.la_end) * mr * m_chi
    num = np.trapezoid(ks ** 3 * np.clip(beta2, 0., None), np.log(ks)) / (2 * math.pi ** 2)
    x, v, la, h = b.state(b.t_stop)
    return float(num / math.exp(3 * la) / (3 * h * h))


def load_cache():
    done = {}
    if CACHE.exists():
        for line in CACHE.read_text().splitlines():
            if line.strip():
                r = json.loads(line); done[tuple(r["task"])] = (r["b2"], r["err"])
    return done


def run(tasks, procs, done):
    todo = [t for t in tasks if tuple(t) not in done]
    print(f"{time.strftime('%H:%M:%S')} {len(tasks)} modes, {len(todo)} to run", flush=True)
    if todo:
        with Pool(procs, initializer=setup_plateaus) as pool, CACHE.open("a") as f:
            for j, (task, b2, err) in enumerate(pool.imap_unordered(mode, todo, chunksize=1)):
                done[tuple(task)] = (b2, err); f.write(json.dumps(dict(task=list(task), b2=b2, err=err)) + "\n"); f.flush()
                if (j + 1) % 100 == 0: print(f"{time.strftime('%H:%M:%S')} {j + 1}/{len(todo)}", flush=True)
    return done


def row_tasks(plateau, delta, mr, n=32, ratio=400., kind="main", lo=0.02, hi=4.):
    return [(plateau, delta, mr, n, i, ratio, kind, lo, hi) for i in range(n)]


def nr_of(done, plateau, delta, mr, n=32, ratio=400., kind="main", lo=0.02, hi=4.):
    ts = row_tasks(plateau, delta, mr, n, ratio, kind, lo, hi)
    b2 = np.array([done[tuple(t)][0] for t in ts]); err = max(done[tuple(t)][1] for t in ts)
    return n_over_rho(bg(plateau, kind), mr, b2, n, lo, hi, PLAT[plateau]["par"]["m_chi"]), err


def crossing(ms_gev, om, m_chi_gev):
    lo = np.log(om) - math.log(0.12)
    for i in range(len(ms_gev) - 1):
        if lo[i] * lo[i + 1] <= 0:
            f = lo[i] / (lo[i] - lo[i + 1]); lm = math.log(ms_gev[i]) + f * (math.log(ms_gev[i + 1]) - math.log(ms_gev[i]))
            return dict(m_star_GeV=math.exp(lm), m_star_over_mchi=math.exp(lm) / m_chi_gev, bracket=[i, i + 1],
                        dlnOmega_dlnm=float((lo[i + 1] - lo[i]) / (math.log(ms_gev[i + 1]) - math.log(ms_gev[i]))))
    return None


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--procs", type=int, default=4); args = ap.parse_args()
    t0 = time.time()
    setup_plateaus()
    teff = {k: E.t_eff_chain(PLAT[k]["s2"]) for k in PLAT}
    for k in PLAT: bg(k, "main"); bg(k, "long")                    # built once in the parent; forks inherit them
    print(f"{time.strftime('%H:%M:%S')} backgrounds ready; T_eff pole {teff['pole']:.6e}, sum {teff['sum']:.6e} GeV", flush=True)
    done = load_cache()
    # phase 1: rows A (pole, every delta) and B (sum, delta = 0)
    tasks = [t for d in DELTAS for m in MASSES for t in row_tasks("pole", d, m)] + [t for m in MASSES for t in row_tasks("sum", 0.0, m)]
    done = run(tasks, args.procs, done)

    def rows_for(plateau, delta):
        mc = PLAT[plateau]["par"]["m_chi"] * MPL; rows = []
        for m in MASSES:
            n_r, err = nr_of(done, plateau, delta, m)
            om = W.OMEGA_H2_PER_GEV_Y * m * mc * (n_r / MPL * 0.75 * teff[plateau])
            rows.append(dict(m_over_mchi=m, m_GeV=m * mc, n_over_rho=n_r, wronskian=err, omega_h2=om))
        return rows, mc

    def cross_of(plateau, delta, marked=()):
        """ESPEC §3: if a row of the crossing fails its controls, that delta (or plateau) has no m*.  The interpolation across the
        excluded rows is kept only as an exploratory number (crossing_exploratory), never counted (Codex review of PR #120)."""
        rows, mc = rows_for(plateau, delta)

        def cross_rows(rs):
            c = crossing(np.array([r["m_GeV"] for r in rs]), np.array([r["omega_h2"] for r in rs]), mc)
            if c: c["bracket_masses"] = [rs[c["bracket"][0]]["m_over_mchi"], rs[c["bracket"][1]]["m_over_mchi"]]
            return c
        c = cross_rows(rows); explo = None
        if c and set(c["bracket_masses"]) & set(marked):
            explo = cross_rows([r for r in rows if r["m_over_mchi"] not in marked]); c = None; status = "CRUCE_INVALIDO"
        else:
            oms = [r["omega_h2"] for r in rows]
            status = "CRUCE" if c else ("SIN_CRUCE_SOBRE" if min(oms) > 0.12 else "SIN_CRUCE_BAJO")
        return rows, c, status, explo

    first = {("pole", d): cross_of("pole", d)[:3] for d in DELTAS}; first[("sum", 0.0)] = cross_of("sum", 0.0)[:3]
    # rows whose controls are required (ESPEC §3): brackets of delta = 0, of the most extreme crossing delta on each side, of the sum
    ctrl_sets = {}
    neg = [d for d in DELTAS if d < 0 and first[("pole", d)][1]]; pos = [d for d in DELTAS if d > 0 and first[("pole", d)][1]]
    ext = ([min(neg)] if neg else []) + ([max(pos)] if pos else [])
    for key in [("pole", 0.0)] + [("pole", d) for d in ext] + [("sum", 0.0)]:
        c = first[key][1]
        if c: ctrl_sets[key] = c["bracket_masses"]
    tasks = []
    for (pl, d), ms in ctrl_sets.items():
        for m in ms:
            tasks += row_tasks(pl, d, m, n=48) + row_tasks(pl, d, m, kind="long") + row_tasks(pl, d, m, lo=0.01, hi=6.)
            if d == 0.0: tasks += row_tasks(pl, d, m, ratio=800.)
    done = run(tasks, args.procs, done)

    controls, marked = {}, {}
    wr = max(e for _, e in done.values())
    controls["1_wronskian_max"] = wr
    for (pl, d), ms in ctrl_sets.items():
        for m in ms:
            base = nr_of(done, pl, d, m)[0]; c = {}
            c["2_k48"] = nr_of(done, pl, d, m, n=48)[0] / base - 1
            c["3_tstop2"] = nr_of(done, pl, d, m, kind="long")[0] / base - 1
            c["5_window_0.01_6"] = nr_of(done, pl, d, m, lo=0.01, hi=6.)[0] / base - 1
            if d == 0.0: c["4_ratio800"] = nr_of(done, pl, d, m, ratio=800.)[0] / base - 1
            ok = abs(c["2_k48"]) < 0.05 and abs(c["3_tstop2"]) < 0.03 and abs(c["5_window_0.01_6"]) < 0.03 and abs(c.get("4_ratio800", 0)) < 0.03
            c["pass"] = bool(ok and wr < 1e-6)
            controls[f"{pl}|delta={d}|m={m}"] = c
            if not c["pass"]: marked.setdefault((pl, d), set()).add(m)
    u71 = json.loads((ROOT / "results" / "u71_wgrav.json").read_text())["species"]["S1"]["rows"]
    rep = {}
    for r in u71:
        if r["m_over_mchi"] in (2.8, 4.0):
            rep[str(r["m_over_mchi"])] = nr_of(done, "pole", 0.0, r["m_over_mchi"])[0] / r["n_over_rho"] - 1
    controls["6_reproduce_U71"] = rep; controls["6_pass"] = bool(all(abs(v) < 1e-6 for v in rep.values()))
    controls["m_chi_sum_vs_potential"] = math.sqrt(__import__("common").Potential(pars["V0"], 10).values(0.0)[2]) / pars["m_chi"] - 1

    out = dict(espec="docs/preregistros/ESPEC_U75.md", T_eff_GeV=teff, deltas=DELTAS, masses=MASSES,
               m_chi_GeV={k: PLAT[k]["par"]["m_chi"] * MPL for k in PLAT}, V0={k: PLAT[k]["par"]["V0"] for k in PLAT},
               oscillations_after_end={k: (bg(k, "main").t_stop - bg(k, "main").t_end) * PLAT[k]["par"]["m_chi"] / (2 * math.pi) for k in PLAT},
               controls=controls, A={}, B=None, C=None)
    final = {}
    for key in first:
        rows, c, status, explo = cross_of(*key, marked=marked.get(key, ()))
        final[key] = (c, status)
        entry = dict(rows=rows, crossing=c, status=status, marked=sorted(marked.get(key, ())), crossing_exploratory=explo)
        if key[0] == "pole": out["A"][str(key[1])] = entry
        else: out["B"] = entry
    # C
    c0, _ = final[("pole", 0.0)]
    ctrl0 = all(controls[f"pole|delta=0.0|m={m}"]["pass"] for m in ctrl_sets.get(("pole", 0.0), [])) and controls["6_pass"]
    cv = "CRUCE_CONFIRMADO" if (c0 and ctrl0 and 3.31 <= c0["m_star_over_mchi"] <= 3.38) else "CRUCE_DESPLAZADO"
    ex0 = out["A"]["0.0"]["crossing_exploratory"]
    out["C"] = dict(m_star_over_mchi=c0["m_star_over_mchi"] if c0 else None, status=final[("pole", 0.0)][1],
                    m_star_over_mchi_exploratory=ex0["m_star_over_mchi"] if ex0 else None, vs_U71b=(c0["m_star_over_mchi"] / M_STAR_U71B - 1) if c0 else None,
                    controls_pass=bool(ctrl0), verdict=cv)
    # A
    def in_band(d):
        c, _ = final[("pole", d)]; return bool(c and BAND[0] <= c["m_star_over_mchi"] <= BAND[1])
    tol = {}
    for side, ds in (("neg", sorted([d for d in DELTAS if d < 0], reverse=True)), ("pos", sorted([d for d in DELTAS if d > 0]))):
        t = 0.0
        for d in ds:
            if in_band(d): t = abs(d)
            else: break
        tol[side] = t
    dtol = min(tol.values())
    av = "XI_HOLGADO" if dtol >= 0.05 else "XI_MODERADO" if dtol >= 0.005 else "XI_FINO"
    out["A_summary"] = dict(delta_tol_by_side=tol, delta_tol=dtol, in_band={str(d): in_band(d) for d in DELTAS},
                            m_star_over_mchi={str(d): (final[("pole", d)][0] or {}).get("m_star_over_mchi") for d in DELTAS},
                            status={str(d): final[("pole", d)][1] for d in DELTAS}, verdict=av)
    # B
    cs, st = final[("sum", 0.0)]
    lo_gev, hi_gev = BAND[0] * parp["m_chi"] * MPL, BAND[1] * parp["m_chi"] * MPL
    bv = "MESETA_SIN_CRUCE" if not cs else "MESETA_ROBUSTA" if lo_gev <= cs["m_star_GeV"] <= hi_gev else "MESETA_SENSIBLE"
    out["B_summary"] = dict(m_star_GeV=cs["m_star_GeV"] if cs else None, m_star_over_mchi_sum=cs["m_star_over_mchi"] if cs else None,
                            band_GeV=[lo_gev, hi_gev], vs_pole_U71b=(cs["m_star_GeV"] / (M_STAR_U71B * parp["m_chi"] * MPL) - 1) if cs else None,
                            status=st, verdict=bv)
    if cv != "CRUCE_CONFIRMADO": g = "W_GRAV_CAPA_NO_ENTRA"
    elif av != "XI_FINO" and bv == "MESETA_ROBUSTA": g = "W_GRAV_CAPA_LISTA"
    else: g = "W_GRAV_CAPA_CONDICIONADA"
    out["verdict_U75"] = g; out["seconds"] = time.time() - t0
    save("u75_wgrav_capa.json", out)
    print(json.dumps(dict(verdict=g, C=out["C"], A=out["A_summary"]["verdict"], delta_tol=dtol, B=out["B_summary"]), indent=1), flush=True)


if __name__ == "__main__":
    main()
