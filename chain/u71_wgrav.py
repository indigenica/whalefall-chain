"""U71 (docs/preregistros/ESPEC_U71.md): the W-grav control variant.  Purely gravitational production of a stable species on the
chain's order-4 pole plateau, with the chain's V0, m_chi, Gamma_chi and T_rh (u22_pole.s2_pole), and the relic Omega h^2 with
instantaneous reheating.  Re-implements, inside this repository, the integrator of GRAVITAS-01 (indigenica/whalefall-geometric,
tests_claude/gravitas), with the Born control already corrected (dressed, start at k/aH = 400).  Reduced Planck units.

    scalar:   u'' + [k^2 + m^2 a^2 + (6 xi - 1) a''/a] u = 0,   a''/a = a^2 (2H^2 + Hdot)
    fermion:  i uA' = a m uA + k uB,   i uB' = k uA - a m uB
    n a^3 = dof/(2 pi^2) Int dk k^2 |beta_k|^2

    python3 -B chain/u71_wgrav.py [--procs 8]   ->  results/u71_wgrav.json   (~8 min with 8 processes)"""
import argparse, json, math, time
from multiprocessing import Pool
import numpy as np
from scipy.integrate import solve_ivp
from ucommon import save
import u22_pole as U

MPL = 2.435e18
OMEGA_H2_PER_GEV_Y = 2.744e8              # s0 / (rho_c/h^2) = 2891.2 cm^-3 / 1.05368e-5 GeV cm^-3
MASSES = [0.3, 0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0]
SPECIES = {"S1": 1 / 6, "S0": 0.0, "D": None}
DOF = {"S1": 1, "S0": 1, "D": 4}           # Dirac: 2 helicities x particle and antiparticle
CONTROL_MASSES = [0.7, 1.4, 2.8]
BORN_MASSES = [1.4, 2.0, 2.8]
M_STAR_GRAVITAS = 2.8436667812064464      # GRAVITAS-01, S1, central T_rh (results/gravitas_01.json in whalefall-geometric)

PAR = {}                                   # filled once in the parent; forked workers inherit it
BG = {}


def V(x): v0, c = PAR["V0"], PAR["C"]; return v0 * (1 - c / math.sqrt(x * x + c * c))
def dV(x): v0, c = PAR["V0"], PAR["C"]; return v0 * c * x / (x * x + c * c) ** 1.5
def hub(x, v): return math.sqrt((v * v / 2 + V(x)) / 3)


class Background:
    def __init__(self, after, x0=3.0):
        h0 = math.sqrt(V(x0) / 3); y0 = [x0, -dV(x0) / (3 * h0), 0.]
        rhs = lambda _t, y: [y[1], -3 * hub(y[0], y[1]) * y[1] - dV(y[0]), hub(y[0], y[1])]
        end = lambda _t, y: y[1] ** 2 - V(y[0]); end.direction = 1; end.terminal = True
        first = solve_ivp(rhs, (0., 1e9), y0, method="DOP853", rtol=1e-12, atol=1e-16, events=end, max_step=2e4)
        self.t_end = float(first.t_events[0][0]); self.t_stop = self.t_end + after
        self.sol = solve_ivp(rhs, (0., self.t_stop), y0, method="DOP853", rtol=1e-12, atol=1e-16, dense_output=True, max_step=2e4)
        x, v, la = self.sol.sol(self.t_end); self.la_end = float(la); self.h_end = hub(x, v)

    def state(self, t):
        x, v, la = self.sol.sol(t); return x, v, la, hub(x, v)

    def t_ratio(self, k, ratio):
        ts = self.sol.t[self.sol.t <= self.t_end]
        vals = np.array([k / (math.exp(self.state(t)[2]) * self.state(t)[3]) for t in ts])
        i = int(np.argmax(vals < ratio))
        if i == 0: raise RuntimeError("mode never at this k/(aH) during inflation")
        lo, hi = ts[i - 1], ts[i]
        for _ in range(80):
            mid = (lo + hi) / 2; _, _, la, h = self.state(mid)
            lo, hi = (mid, hi) if k / (math.exp(la) * h) > ratio else (lo, mid)
        return hi


def bg(kind):
    if kind not in BG:
        main_after = 2.0e7
        if kind == "main": BG[kind] = Background(main_after)
        else: m = bg("main"); BG[kind] = Background(2 * m.t_stop - m.t_end)
    return BG[kind]


def scalar_beta2(b, mass, k, xi, ratio=400., rtol=1e-10):
    t0 = b.t_ratio(k, ratio); x, v, la, h = b.state(t0); a = math.exp(la)
    w = math.sqrt(k * k + mass * mass * a * a); u = 1 / math.sqrt(2 * w); wp = a * mass * mass * a * a * h / w
    p = (-1j * w - wp / (2 * w)) * u

    def rhs(_t, y):
        x, v, la = y[:3]; h = hub(x, v); a = math.exp(la)
        w2 = k * k + mass * mass * a * a + (6 * xi - 1) * a * a * (2 * h * h - v * v / 2)
        return [v, -3 * h * v - dV(x), h, y[5] / a, y[6] / a, -w2 * y[3] / a, -w2 * y[4] / a]
    o = solve_ivp(rhs, (t0, b.t_stop), [x, v, la, u.real, u.imag, p.real, p.imag], method="DOP853", rtol=rtol, atol=1e-15)
    x, v, la, ur, ui, pr, pi_ = o.y[:, -1]; a = math.exp(la); h = hub(x, v)
    w = math.sqrt(k * k + mass * mass * a * a + (6 * xi - 1) * a * a * (2 * h * h - v * v / 2))
    u, p = ur + 1j * ui, pr + 1j * pi_; wp = a * mass * mass * a * a * h / w
    return float(abs(p + wp / (2 * w) * u + 1j * w * u) ** 2 / (2 * w)), float(abs((u * np.conj(p) - np.conj(u) * p).imag - 1))


def fermion_beta2(b, mass, k, ratio=400., rtol=1e-10):
    t0 = b.t_ratio(k, ratio); x, v, la, h = b.state(t0); a = math.exp(la)
    th = math.atan2(k, a * mass); w = math.hypot(k, a * mass); dr = 1j * (-k * mass * a * a * h / w ** 2) / (4 * w)
    A = math.cos(th / 2) + dr * math.sin(th / 2); B = math.sin(th / 2) - dr * math.cos(th / 2)
    nrm = math.sqrt(abs(A) ** 2 + abs(B) ** 2); A, B = A / nrm, B / nrm

    def rhs(_t, y):
        x, v, la = y[:3]; h = hub(x, v); a = math.exp(la); A, B = y[3] + 1j * y[4], y[5] + 1j * y[6]
        dA = -1j * (a * mass * A + k * B) / a; dB = -1j * (k * A - a * mass * B) / a
        return [v, -3 * h * v - dV(x), h, dA.real, dA.imag, dB.real, dB.imag]
    o = solve_ivp(rhs, (t0, b.t_stop), [x, v, la, A.real, A.imag, B.real, B.imag], method="DOP853", rtol=rtol, atol=1e-15)
    x, v, la, ar, ai, br, bi = o.y[:, -1]; a = math.exp(la); h = hub(x, v)
    w = math.hypot(k, a * mass); th = math.atan2(k, a * mass); A, B = ar + 1j * ai, br + 1j * bi
    plus = math.cos(th / 2) * A + math.sin(th / 2) * B; minus = math.sin(th / 2) * A - math.cos(th / 2) * B
    thp = -k * mass * a * a * h / w ** 2
    return float(abs(minus - 1j * thp * plus / (4 * w)) ** 2), float(abs(abs(A) ** 2 + abs(B) ** 2 - 1))


def born_dressed(b, mass, grid, start=400., spp=24):
    """First-order Bogoliubov in the first-order adiabatic basis (boundary dressing removed at both ends)."""
    ks = np.asarray(grid) * math.exp(b.la_end) * mass
    starts = np.array([b.t_ratio(k, start) for k in ks]); t_first = starts.min()
    fastest = 1.1 * max(max(start * b.state(t)[3] for t in starts), math.hypot(ks.max() / math.exp(b.la_end), mass))
    ts = np.linspace(t_first, b.t_stop, int((b.t_stop - t_first) * fastest / (2 * math.pi) * spp) + 2)
    x, v, la = b.sol.sol(ts); a = np.exp(la); c = PAR["C"]
    h = np.sqrt((v ** 2 / 2 + PAR["V0"] * (1 - c / np.sqrt(x * x + c * c))) / 3)
    out = np.zeros(len(ks))
    for i, k in enumerate(ks):
        j = int(np.searchsorted(ts, starts[i])); tt, aa, hh = ts[j:], a[j:], h[j:]
        w = np.sqrt(k * k + mass * mass * aa * aa); rate = w / aa
        ph = np.concatenate([[0.], np.cumsum((rate[1:] + rate[:-1]) / 2 * np.diff(tt))])
        s = mass * mass * aa * aa * hh / (2 * w * w); e = 1j * s * np.exp(-2j * ph) / (2 * rate)
        out[i] = abs(np.trapezoid(s * np.exp(-2j * ph), tt) - (e[-1] - e[0])) ** 2
    return out


def grid(n): return np.geomspace(0.02, 4., n)


def mode(task):
    sp, mr, n, i, ratio, kind = task
    b = bg(kind); mass = mr * PAR["m_chi"]; k = grid(n)[i] * math.exp(b.la_end) * mass
    return task, *(fermion_beta2(b, mass, k, ratio) if sp == "D" else scalar_beta2(b, mass, k, SPECIES[sp], ratio))


def born_task(mr): return mr, born_dressed(bg("main"), mr * PAR["m_chi"], grid(32)).tolist()


def n_over_rho(b, mr, beta2, n, dof):
    ks = grid(n) * math.exp(b.la_end) * mr * PAR["m_chi"]
    num = dof * np.trapezoid(ks ** 3 * np.clip(beta2, 0., None), np.log(ks)) / (2 * math.pi ** 2)
    x, v, la, h = b.state(b.t_stop)
    return float(num / math.exp(3 * la) / (3 * h * h))


# 2026-12-08: this conversion is wrong with trh = the chain's T_rh_GeV (the temperature where the thermal integration stops,
# rho_chi/rho_r = 1e-10).  The corrected abundances (T_eff from the comoving entropy) are in chain/u71b_entropia.py.
def omega_h2(nr, mr, trh): return OMEGA_H2_PER_GEV_Y * mr * PAR["m_chi"] * MPL * (nr / MPL * 0.75 * trh)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--procs", type=int, default=8); args = ap.parse_args()
    t0 = time.time()
    s2 = U.s2_pole(U.C_FIT)
    PAR.update(V0=float(s2["V0"]), C=U.C_FIT, m_chi=float(s2["m_chi"]), Gamma=float(s2["Gamma_GeV"]), T_rh=float(s2["T_rh_GeV"]),
               chi_star=float(s2["chi_star"]))
    c = PAR["C"]; h_star = math.sqrt(PAR["V0"] * (1 - c / math.sqrt(PAR["chi_star"] ** 2 + c * c)) / 3) * MPL
    bg("main"); bg("long")
    tasks = [(s, m, 32, i, 400., "main") for s in SPECIES for m in MASSES for i in range(32)]
    tasks += [(s, m, 48, i, 400., "main") for s in SPECIES for m in CONTROL_MASSES for i in range(48)]
    tasks += [(s, m, 32, i, 400., "long") for s in SPECIES for m in CONTROL_MASSES for i in range(32)]
    tasks += [(s, 1.4, 32, i, 800., "main") for s in SPECIES for i in range(32)]
    with Pool(args.procs) as pool:
        res = pool.map(mode, tasks, chunksize=1)
        borns = dict(pool.map(born_task, BORN_MASSES, chunksize=1))
    spec = {}
    for task, b2, err in res:
        sp, mr, n, i, ratio, kind = task; spec.setdefault((sp, mr, n, ratio, kind), [None] * n)[i] = (b2, err)

    def nr(key):
        sp, mr, n, ratio, kind = key; b2 = np.array([x[0] for x in spec[key]])
        return n_over_rho(bg(kind), mr, b2, n, DOF[sp]), b2

    m_chi_gev = PAR["m_chi"] * MPL
    out = dict(espec="docs/preregistros/ESPEC_U71.md", V0=PAR["V0"], C=c, m_chi_GeV=m_chi_gev, Gamma_chi_GeV=PAR["Gamma"],
               T_rh_GeV=PAR["T_rh"], H_star_GeV=h_star, oscillations_after_end=(bg("main").t_stop - bg("main").t_end) * PAR["m_chi"] / (2 * math.pi),
               species={}, controls={})
    out["controls"]["1_wronskian_or_norm_max"] = max(x[1] for v in spec.values() for x in v)
    out["controls"]["6_m_chi_vs_s2"] = 0.0                     # the background uses s2's m_chi = sqrt(V0)/C by construction
    out["controls"]["6_m_chi_check"] = math.sqrt(PAR["V0"]) / c / PAR["m_chi"] - 1
    for s in SPECIES:
        rows = []
        for m in MASSES:
            n_r, b2 = nr((s, m, 32, 400., "main"))
            rows.append(dict(m_over_mchi=m, m_GeV=m * m_chi_gev, n_over_rho=n_r, beta2_max=float(b2.max()),
                             omega_h2={lab: omega_h2(n_r, m, PAR["T_rh"] * f) for lab, f in (("central", 1.), ("Trh/3", 1 / 3), ("3Trh", 3.))}))
        marked = set()
        ctrl = {}
        for m in CONTROL_MASSES:
            base = nr((s, m, 32, 400., "main"))[0]
            ctrl[f"2_k48_m{m}"] = nr((s, m, 48, 400., "main"))[0] / base - 1
            ctrl[f"3_tstop2_m{m}"] = nr((s, m, 32, 400., "long"))[0] / base - 1
            if abs(ctrl[f"2_k48_m{m}"]) >= 0.05 or abs(ctrl[f"3_tstop2_m{m}"]) >= 0.03: marked.add(m)
        ctrl["4_ratio800_m1.4"] = nr((s, 1.4, 32, 800., "main"))[0] / nr((s, 1.4, 32, 400., "main"))[0] - 1
        if abs(ctrl["4_ratio800_m1.4"]) >= 0.03: marked.add(1.4)
        if s == "S1":
            for m in BORN_MASSES:
                full = nr(("S1", m, 32, 400., "main"))[0]
                born = n_over_rho(bg("main"), m, np.array(borns[m]), 32, 1)
                ctrl[f"5_born_m{m}"] = born / full - 1
                if abs(ctrl[f"5_born_m{m}"]) >= 0.02: marked.add(m)
        if out["controls"]["1_wronskian_or_norm_max"] >= 1e-6: marked.update(MASSES)

        def crossing(lab):
            good = [r for r in rows if r["m_over_mchi"] not in marked]
            ms = np.array([r["m_GeV"] for r in good]); om = np.array([r["omega_h2"][lab] for r in good])
            lo = np.log(om) - math.log(0.12)
            for i in range(len(ms) - 1):
                if lo[i] * lo[i + 1] <= 0:
                    f = lo[i] / (lo[i] - lo[i + 1]); lm = math.log(ms[i]) + f * (math.log(ms[i + 1]) - math.log(ms[i]))
                    return dict(m_star_GeV=math.exp(lm), m_star_over_mchi=math.exp(lm) / m_chi_gev,
                                dlnOmega_dlnm=(lo[i + 1] - lo[i]) / (math.log(ms[i + 1]) - math.log(ms[i])))
            return None
        cross = {lab: crossing(lab) for lab in ("central", "Trh/3", "3Trh")}
        oms = [r["omega_h2"]["central"] for r in rows if r["m_over_mchi"] not in marked]
        cc = cross["central"]
        verdict = ("CIERRA" if cc and cc["m_star_GeV"] >= 1.5 * h_star else "NO_ADMISIBLE" if cc else
                   "SOBREPRODUCE" if min(oms) > 0.12 else "INFRAPRODUCE" if max(oms) < 0.12 else "NO_ADMISIBLE")
        out["species"][s] = dict(rows=rows, marked_rows=sorted(marked), crossing=cross, verdict=verdict)
        out["controls"][s] = ctrl
    s1 = out["species"]["S1"]
    if s1["verdict"] != "CIERRA": g = "W_GRAV_NO_REPRODUCE"
    else:
        d = s1["crossing"]["central"]["m_star_over_mchi"] / M_STAR_GRAVITAS - 1
        out["m_star_vs_GRAVITAS01"] = d
        g = "W_GRAV_REPRODUCE" if abs(d) < 0.02 else "W_GRAV_CIERRA_DIFIERE"
    out["verdict_U71"] = g
    rho_end = 3 * bg("main").h_end ** 2 * MPL ** 4; rho_rh = math.pi ** 2 / 30 * 106.75 * PAR["T_rh"] ** 4
    out["coldness_v0"] = (rho_rh / rho_end) ** (1 / 3) * (2.725 * 8.617e-14 / PAR["T_rh"]) * (3.91 / 106.75) ** (1 / 3)
    out["thermal_gravitational_Y_estimate"] = 1.9e-4 * (PAR["T_rh"] / MPL) ** 3
    out["seconds"] = time.time() - t0
    save("u71_wgrav.json", out)
    print(json.dumps(dict(verdict_U71=g, S1=s1["crossing"]["central"], species={k: v["verdict"] for k, v in out["species"].items()},
                          seconds=out["seconds"]), indent=1))


if __name__ == "__main__":
    main()
