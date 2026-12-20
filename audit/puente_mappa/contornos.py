"""Diagnóstico por lazos sobre dos redes de observación anidadas y periódicas."""
import numpy as np

PISOS = (.02, .05, .10)


def proyectivo(q):
    valores, vec = np.linalg.eigh(q)
    return valores[..., -1] - valores[..., -2], vec[..., -1]


def aristas(q, G, axis, subdivisiones=4):
    """Signo y cota de brecha por arista del retículo de observación."""
    N = q.shape[0]
    h = N // G
    c = np.arange(0, N, h)
    puntos = np.moveaxis(q, axis, 0)[:, c[:, None], c[None, :]].astype(float)
    puntos -= np.trace(puntos, axis1=-2, axis2=-1)[..., None, None] * np.eye(4) / 4
    sig = np.roll(puntos, -1, axis=0)
    d = (sig - puntos) / subdivisiones
    sub = (puntos[:, None] + np.arange(subdivisiones)[None, :, None, None, None, None]
           * d[:, None]).reshape(N * subdivisiones, G, G, 4, 4)
    gap, n = proyectivo(sub)
    dots = np.einsum("...i,...i->...", n, np.roll(n, -1, axis=0))
    cota = np.minimum(gap, np.roll(gap, -1, axis=0)).reshape(N, subdivisiones, G, G).min(axis=1)
    # La norma de Frobenius acota por arriba la norma de operador de la diferencia.
    cota -= 2 * np.sqrt(np.sum(d**2, axis=(-1, -2)))
    cota = cota.reshape(G, h, G, G).min(axis=1)
    signo = np.prod(np.sign(dots).reshape(G, h * subdivisiones, G, G), axis=1)
    return np.moveaxis(signo, 0, axis), np.moveaxis(cota, 0, axis)


def medir(q, G, subdivisiones=4):
    N = q.shape[0]
    if N % G:
        raise ValueError("La malla de observación debe dividir la malla de evolución")
    h = N // G
    gaps, directores = proyectivo(q[::h, ::h, ::h])
    ar = [aristas(q, G, ax, subdivisiones) for ax in range(3)]
    edge_bruto = [np.sign(np.einsum("...i,...i->...", directores, np.roll(directores, -1, axis=ax)))
                  for ax in range(3)]
    margenes, finos, brutos = [], [], []
    for i, j in ((0, 1), (1, 2), (2, 0)):
        si, bi = ar[i]
        sj, bj = ar[j]
        margenes.append(np.minimum.reduce((bi, bj, np.roll(bi, -1, axis=j), np.roll(bj, -1, axis=i))))
        finos.append(si * sj * np.roll(si, -1, axis=j) * np.roll(sj, -1, axis=i))
        pi, pj = edge_bruto[i], edge_bruto[j]
        brutos.append(pi * pj * np.roll(pi, -1, axis=j) * np.roll(pj, -1, axis=i))
    cota, signos = np.stack(margenes), np.stack(finos)
    out = {"gap_mean": float(gaps.mean()), "orden": float((gaps >= .5).mean()),
           "caras": int(signos.size), "negativas_brutas": int((np.stack(brutos) == -1).sum()),
           "por_brecha": {}}
    for eps in PISOS:
        fiable = (cota > eps) & (signos != 0)
        neg = fiable & (signos == -1)
        out["por_brecha"][str(eps)] = {
            "negativas": int(neg.sum()), "indeterminadas": int((~fiable).sum()),
        }
        if eps == .05:
            out["negativas_indices"] = np.flatnonzero(neg).tolist()
    return out


def sintetico(N, par, cerca_arista=False):
    x = 2*np.pi*(np.arange(N)/N + (.79/N if cerca_arista else .035))
    y = 2*np.pi*(np.arange(N)/N + (.63/N if cerca_arista else .020))
    u, v = np.broadcast_arrays(np.sin(x)[:, None], .6 + np.cos(x)[:, None] + np.cos(y)[None, :])
    w = np.sqrt(u*u + v*v + .15**2)
    q = np.zeros((N, N, N, 4, 4), dtype=np.float32)
    if not par:
        q[..., 0, 0] = 1 + .02*u[..., None]
        q[..., 0, 1] = q[..., 1, 0] = .02*v[..., None]
        return q
    q[..., 0, 0] = (.5 + .5*u/w)[..., None]
    q[..., 1, 1] = (.5 - .5*u/w)[..., None]
    q[..., 0, 1] = q[..., 1, 0] = (.5*v/w)[..., None]
    return q
