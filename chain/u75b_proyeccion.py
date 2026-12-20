"""U75b (docs/preregistros/ESPEC_U75.md, enmienda 1): U75 again with the numerical floor of the mode integrator lowered.

U75 found |beta_k|^2 ~ 1e-16 floors that decided its crossing rows.  Two causes, found after U75 (declared in the amendment):
  (i)  the final projection in the first-order adiabatic basis depends on the phase of the condensate (H oscillates);
  (ii) the first-order adiabatic vacuum at k/(aH) = 400 leaves ~3e-17.
Here: second-order adiabatic projection at the end, Omega^2 = w^2 - w''/(2w) + 3 w'^2/(4 w^2) (eta derivatives, taken by central
finite differences of w along the background, which includes the (6 xi - 1) a''/a term), Omega' also by finite differences; and the
mode starts at k/(aH) = 800.  Everything else is U75: same rows, same conversion, same rules (cross_of with invalid crossings).

    nohup python3 -B chain/u75b_proyeccion.py --procs 4 > results/u75b/produce.out 2>&1 &   ->  results/u75b_proyeccion.json"""
import argparse, json, math, time
from multiprocessing import Pool
import numpy as np
from scipy.integrate import solve_ivp
from ucommon import ROOT, save
import u75_wgrav_capa as M
import u71b_entropia as E

W = M.W; MPL = M.MPL
RATIO = 800.
OUT = ROOT / "results" / "u75b"; OUT.mkdir(parents=True, exist_ok=True)
CACHE = OUT / "modes.jsonl"


def wfreq(b, t, k, mass, xi):
    x, v, la, h = b.state(t); a = math.exp(la)
    return math.sqrt(k * k + mass * mass * a * a + (6 * xi - 1) * a * a * (2 * h * h - v * v / 2)), a, h


def omega2(b, t, k, mass, xi):
    """second-order adiabatic frequency and its eta derivative"""
    dt = 1e-2 / mass

    def Om(tt):
        w0, a, h = wfreq(b, tt, k, mass, xi); wm = wfreq(b, tt - dt, k, mass, xi)[0]; wpl = wfreq(b, tt + dt, k, mass, xi)[0]
        wd = (wpl - wm) / (2 * dt); wdd = (wpl - 2 * w0 + wm) / dt ** 2
        we = a * wd; wee = a * a * wdd + a * a * h * wd            # d/deta = a d/dt
        return math.sqrt(w0 * w0 - wee / (2 * w0) + 0.75 * we * we / (w0 * w0)), a
    O, a = Om(t)
    Op = (Om(t + dt)[0] - Om(t - dt)[0]) / (2 * dt) * a
    return O, Op


def scalar_beta2_v2(b, mass, k, xi, ratio=RATIO, rtol=1e-10):
    t0 = b.t_ratio(k, ratio); x, v, la, h = b.state(t0)
    w, wp = omega2(b, t0, k, mass, xi)                                # second-order adiabatic vacuum, with the xi term
    u = 1 / math.sqrt(2 * w); p = (-1j * w - wp / (2 * w)) * u

    def rhs(_t, y):
        x, v, la = y[:3]; h = W.hub(x, v); a = math.exp(la)
        w2 = k * k + mass * mass * a * a + (6 * xi - 1) * a * a * (2 * h * h - v * v / 2)
        return [v, -3 * h * v - W.dV(x), h, y[5] / a, y[6] / a, -w2 * y[3] / a, -w2 * y[4] / a]
    o = solve_ivp(rhs, (t0, b.t_stop), [x, v, la, u.real, u.imag, p.real, p.imag], method="DOP853", rtol=rtol, atol=1e-17)
    x, v, la, ur, ui, pr, pi_ = o.y[:, -1]; u, p = ur + 1j * ui, pr + 1j * pi_
    O, Op = omega2(b, b.t_stop, k, mass, xi)
    return float(abs(p + Op / (2 * O) * u + 1j * O * u) ** 2 / (2 * O)), float(abs((u * np.conj(p) - np.conj(u) * p).imag - 1))


BG_HALF = {}


def bgx(plateau, kind):
    """'main', 'long' as in U75; 'half': main + half a condensate period (control 7)"""
    if kind != "half": return M.bg(plateau, kind)
    if plateau not in BG_HALF:
        p = M.PLAT[plateau]; M.use(plateau)
        BG_HALF[plateau] = W.Background(p["after"] + math.pi / p["par"]["m_chi"], p["x0"])
    M.use(plateau); return BG_HALF[plateau]


def mode(task):
    plateau, delta, mr, n, i, ratio, kind, lo, hi = task
    b = bgx(plateau, kind); mass = mr * W.PAR["m_chi"]; k = M.kgrid(n, lo, hi)[i] * math.exp(b.la_end) * mass
    b2, err = scalar_beta2_v2(b, mass, k, 1 / 6 + delta, ratio)
    return task, b2, err


def run(tasks, procs, done):
    todo = [t for t in tasks if tuple(t) not in done]
    print(f"{time.strftime('%H:%M:%S')} {len(tasks)} modes, {len(todo)} to run", flush=True)
    if todo:
        with Pool(procs, initializer=M.setup_plateaus) as pool, CACHE.open("a") as f:   # spawn: workers start with an empty M.PLAT
            for j, (task, b2, err) in enumerate(pool.imap_unordered(mode, todo, chunksize=1)):
                done[tuple(task)] = (b2, err); f.write(json.dumps(dict(task=list(task), b2=b2, err=err)) + "\n"); f.flush()
                if (j + 1) % 100 == 0: print(f"{time.strftime('%H:%M:%S')} {j + 1}/{len(todo)}", flush=True)
    return done


def load_cache():
    done = {}
    if CACHE.exists():
        for line in CACHE.read_text().splitlines():
            if line.strip():
                r = json.loads(line); done[tuple(r["task"])] = (r["b2"], r["err"])
    return done


def rt(pl, d, m, n=32, ratio=RATIO, kind="main", lo=0.02, hi=4.): return M.row_tasks(pl, d, m, n, ratio, kind, lo, hi)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--procs", type=int, default=4); args = ap.parse_args()
    t0 = time.time()
    M.setup_plateaus()
    teff = {k: E.t_eff_chain(M.PLAT[k]["s2"]) for k in M.PLAT}
    for k in M.PLAT:
        for kind in ("main", "long", "half"): bgx(k, kind)
    print(f"{time.strftime('%H:%M:%S')} backgrounds ready", flush=True)
    done = load_cache()
    tasks = [t for d in M.DELTAS for m in M.MASSES for t in rt("pole", d, m)] + [t for m in M.MASSES for t in rt("sum", 0.0, m)]
    done = run(tasks, args.procs, done)

    def nr_of(pl, d, m, n=32, ratio=RATIO, kind="main", lo=0.02, hi=4.):
        ts = rt(pl, d, m, n, ratio, kind, lo, hi)
        b2 = np.array([done[tuple(t)][0] for t in ts]); err = max(done[tuple(t)][1] for t in ts)
        return M.n_over_rho(bgx(pl, kind), m, b2, n, lo, hi, M.PLAT[pl]["par"]["m_chi"]), err

    def cross_of(plateau, delta, marked=()):
        mc = M.PLAT[plateau]["par"]["m_chi"] * MPL; rows = []
        for m in M.MASSES:
            n_r, err = nr_of(plateau, delta, m)
            rows.append(dict(m_over_mchi=m, m_GeV=m * mc, n_over_rho=n_r, wronskian=err,
                             omega_h2=W.OMEGA_H2_PER_GEV_Y * m * mc * (n_r / MPL * 0.75 * teff[plateau])))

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

    first = {("pole", d): cross_of("pole", d)[:3] for d in M.DELTAS}; first[("sum", 0.0)] = cross_of("sum", 0.0)[:3]
    ctrl_sets = {}
    neg = [d for d in M.DELTAS if d < 0 and first[("pole", d)][1]]; pos = [d for d in M.DELTAS if d > 0 and first[("pole", d)][1]]
    ext = ([min(neg)] if neg else []) + ([max(pos)] if pos else [])
    for key in [("pole", 0.0)] + [("pole", d) for d in ext] + [("sum", 0.0)]:
        c = first[key][1]
        if c: ctrl_sets[key] = c["bracket_masses"]
    tasks = []
    for (pl, d), ms in ctrl_sets.items():
        for m in ms:
            tasks += rt(pl, d, m, n=48) + rt(pl, d, m, kind="long") + rt(pl, d, m, lo=0.01, hi=6.)
            if d == 0.0: tasks += rt(pl, d, m, ratio=1600.) + rt(pl, d, m, kind="half")
    done = run(tasks, args.procs, done)

    controls, marked = {}, {}
    wr = max(e for _, e in done.values()); controls["1_wronskian_max"] = wr
    for (pl, d), ms in ctrl_sets.items():
        for m in ms:
            base = nr_of(pl, d, m)[0]; c = {}
            c["2_k48"] = nr_of(pl, d, m, n=48)[0] / base - 1
            c["3_tstop2"] = nr_of(pl, d, m, kind="long")[0] / base - 1
            c["5_window_0.01_6"] = nr_of(pl, d, m, lo=0.01, hi=6.)[0] / base - 1
            if d == 0.0:
                c["4_ratio1600"] = nr_of(pl, d, m, ratio=1600.)[0] / base - 1
                c["7_half_period"] = nr_of(pl, d, m, kind="half")[0] / base - 1
            ok = (abs(c["2_k48"]) < 0.05 and abs(c["3_tstop2"]) < 0.03 and abs(c["5_window_0.01_6"]) < 0.03
                  and abs(c.get("4_ratio1600", 0)) < 0.03 and abs(c.get("7_half_period", 0)) < 0.01)
            c["pass"] = bool(ok and wr < 1e-6); controls[f"{pl}|delta={d}|m={m}"] = c
            if not c["pass"]: marked.setdefault((pl, d), set()).add(m)
    old = json.loads((ROOT / "results" / "u75_wgrav_capa.json").read_text())["A"]["0.0"]["rows"]
    rep = {str(r["m_over_mchi"]): nr_of("pole", 0.0, r["m_over_mchi"])[0] / r["n_over_rho"] - 1 for r in old if r["m_over_mchi"] in (2.0, 2.4, 2.8)}
    controls["6b_vs_U75_above_floor"] = rep; controls["6b_pass"] = bool(all(abs(v) < 0.01 for v in rep.values()))

    out = dict(espec="docs/preregistros/ESPEC_U75.md (enmienda 1)", method="second-order adiabatic projection, start at k/aH = 800",
               T_eff_GeV=teff, m_chi_GeV={k: M.PLAT[k]["par"]["m_chi"] * MPL for k in M.PLAT}, controls=controls, A={}, B=None)
    final = {}
    for key in first:
        rows, c, status, explo = cross_of(*key, marked=marked.get(key, ()))
        final[key] = (c, status)
        entry = dict(rows=rows, crossing=c, status=status, marked=sorted(marked.get(key, ())), crossing_exploratory=explo)
        if key[0] == "pole": out["A"][str(key[1])] = entry
        else: out["B"] = entry
    c0, st0 = final[("pole", 0.0)]
    ctrl0 = all(controls[f"pole|delta=0.0|m={m}"]["pass"] for m in ctrl_sets.get(("pole", 0.0), [])) and controls["6b_pass"]
    cv = "CRUCE_CONFIRMADO" if (c0 and ctrl0 and 3.31 <= c0["m_star_over_mchi"] <= 3.38) else "CRUCE_DESPLAZADO"
    out["C"] = dict(m_star_over_mchi=c0["m_star_over_mchi"] if c0 else None, status=st0,
                    vs_U71b=(c0["m_star_over_mchi"] / M.M_STAR_U71B - 1) if c0 else None, controls_pass=bool(ctrl0), verdict=cv)

    def in_band(d):
        c, _ = final[("pole", d)]; return bool(c and M.BAND[0] <= c["m_star_over_mchi"] <= M.BAND[1])
    tol = {}
    for side, ds in (("neg", sorted([d for d in M.DELTAS if d < 0], reverse=True)), ("pos", sorted([d for d in M.DELTAS if d > 0]))):
        t = 0.0
        for d in ds:
            if in_band(d): t = abs(d)
            else: break
        tol[side] = t
    dtol = min(tol.values())
    av = "XI_HOLGADO" if dtol >= 0.05 else "XI_MODERADO" if dtol >= 0.005 else "XI_FINO"
    out["A_summary"] = dict(delta_tol_by_side=tol, delta_tol=dtol,
                            m_star_over_mchi={str(d): (final[("pole", d)][0] or {}).get("m_star_over_mchi") for d in M.DELTAS},
                            status={str(d): final[("pole", d)][1] for d in M.DELTAS}, verdict=av)
    cs, st = final[("sum", 0.0)]
    lo_gev, hi_gev = M.BAND[0] * parp["m_chi"] * MPL, M.BAND[1] * parp["m_chi"] * MPL
    bv = "MESETA_SIN_CRUCE" if not cs else "MESETA_ROBUSTA" if lo_gev <= cs["m_star_GeV"] <= hi_gev else "MESETA_SENSIBLE"
    out["B_summary"] = dict(m_star_GeV=cs["m_star_GeV"] if cs else None, m_star_over_mchi_sum=cs["m_star_over_mchi"] if cs else None,
                            vs_pole=(cs["m_star_GeV"] / c0["m_star_GeV"] - 1) if (cs and c0) else None, status=st, verdict=bv)
    if cv != "CRUCE_CONFIRMADO": g = "W_GRAV_CAPA_NO_ENTRA"
    elif av != "XI_FINO" and bv == "MESETA_ROBUSTA": g = "W_GRAV_CAPA_LISTA"
    else: g = "W_GRAV_CAPA_CONDICIONADA"
    out["verdict_U75b"] = g; out["seconds"] = time.time() - t0
    save("u75b_proyeccion.json", out)
    print(json.dumps(dict(verdict=g, C=out["C"], A=av, delta_tol=dtol, A_m=out["A_summary"]["m_star_over_mchi"], B=out["B_summary"]), indent=1), flush=True)


if __name__ == "__main__":
    main()
