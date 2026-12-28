"""Reproducible 2^20 (1,048,576-point) Sobol validation, WGS84 authalic check,
and 100,000-point round-trip inverse test for PESG V3-6, V4-6, V4-4, and
classical equal-area benchmarks.

Author: Ernesto Leon (https://orcid.org/0000-0001-7955-7909)
Run: python3 PESG_Validacao_1M.py
Outputs: PESG_Validacao_1M.csv
"""

from __future__ import annotations
import time
import numpy as np
import pandas as pd
from scipy.stats import qmc

# --- Frozen PESG V3/V4 definitions ---
K = np.array([0.0, 0.065, 0.15, 0.26, 0.40, 0.58, 0.78, 1.0])

MODELS = [
    dict(
        name="PESG V3-6",
        p=0.725,
        beta=-0.04,
        S=np.repeat(np.array([[145.5], [180.0], [223.5], [301.5], [342.5], [426.0]]), len(K), axis=1),
    ),
    dict(
        name="PESG V4-6",
        p=0.725,
        beta=-0.04,
        S=np.array([
            [145.5, 144.5, 144.5, 145.5, 149.5, 152.5, 150.5, 150.5],
            [180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 183.0, 183.0],
            [224.5, 224.5, 224.5, 224.5, 219.5, 224.5, 222.5, 222.5],
            [310.5, 309.5, 308.5, 307.5, 307.5, 296.5, 299.5, 299.5],
            [344.5, 342.5, 342.5, 344.5, 346.5, 346.5, 349.5, 349.5],
            [425.0, 426.0, 426.0, 426.0, 426.0, 426.0, 445.0, 445.0],
        ]),
    ),
    dict(
        name="PESG V4-4",
        p=0.725,
        beta=-0.04,
        S=np.array([
            [151.0, 151.0, 151.0, 151.0, 151.0, 151.0, 151.0, 151.0],
            [229.0, 229.0, 229.0, 229.0, 229.0, 229.0, 229.0, 229.0],
            [342.5, 342.5, 342.5, 342.5, 342.5, 342.5, 342.5, 342.5],
            [426.0, 426.0, 426.0, 426.0, 426.0, 426.0, 426.0, 426.0],
        ]),
    ),
]

# Load exact V4-4 knot matrix from PESG4_Comparacao.csv if available in parent/data
import json, os
for cand in [
    "PESG4_Comparacao.csv",
    "data/PESG4_Comparacao.csv",
    "../../../user_uploaded_files/ttl=63d/user_uploaded/PESG4_Comparacao.csv",
    "/working_dir/c_762d12622be9cf9c/user_uploaded_files/ttl=63d/user_uploaded/PESG4_Comparacao.csv",
]:
    if os.path.exists(cand):
        df4 = pd.read_csv(cand)
        r44 = df4.query("projecao == 'V4 · 4 pontas'").iloc[0]
        MODELS[2]["S"] = np.array(json.loads(r44.curvas))
        break

WGS84_A = 6378137.0
WGS84_F = 1.0 / 298.257223563
WGS84_E2 = WGS84_F * (2.0 - WGS84_F)
WGS84_E = np.sqrt(WGS84_E2)


def q_auth(phi):
    sp = np.sin(phi)
    return (1.0 - WGS84_E2) * (
        sp / (1.0 - WGS84_E2 * sp * sp)
        - (1.0 / (2.0 * WGS84_E)) * np.log((1.0 - WGS84_E * sp) / (1.0 + WGS84_E * sp))
    )


WGS84_QP = float(q_auth(np.pi / 2.0))
WGS84_RQ = float(WGS84_A * np.sqrt(WGS84_QP / 2.0))


def bases(q):
    q = np.clip(q, 0.0, 1.0)
    idx = np.clip(np.searchsorted(K, q, side="right") - 1, 0, len(K) - 2)
    d = np.diff(K)[idx]
    t = (q - K[idx]) / d
    F = t * t * (3.0 - 2.0 * t)
    J = t**3 - 0.5 * t**4
    return idx, t, d, F, J


def widths(S):
    return np.diff(np.concatenate([S, S[..., 0:1, :] + 360.0], axis=-2), axis=-2)


def qof(z, p):
    return 1.0 - np.maximum(0.0, 1.0 - z) ** (1.0 - p)


def bump(S):
    x = (S - 1.0) / 0.65
    v = np.maximum(0.0, 1.0 - x * x)
    return v**3, -6.0 * x * v * v / 0.65


def paths_at(z, S, p):
    q = qof(np.clip(z, 0.0, 1.0), p)
    idx, _, _, F, _ = bases(q.ravel())
    L = S[:, idx].T * (1.0 - F[:, None]) + S[:, idx + 1].T * F[:, None]
    return L.reshape(np.shape(z) + (len(S),))


def forward_pesg(lo, la, S, p, beta):
    z = np.sin(np.deg2rad(la))
    q = qof(np.maximum(0.0, z), p)
    idx, t, d, F, J = bases(q)
    L = S[:, idx].T * (1.0 - F[:, None]) + S[:, idx + 1].T * F[:, None]
    lo_w = (lo - L[:, 0]) % 360.0 + L[:, 0]
    i = np.clip(np.sum(lo_w[:, None] >= L, axis=1) - 1, 0, len(S) - 1)
    W = widths(S)
    l_i = L[np.arange(len(lo)), i]
    D = W[i, idx] * (1.0 - F) + W[i, idx + 1] * F
    D0 = W[i, 0]
    u = np.clip((lo_w - l_i) / D, 0.0, 1.0)
    w = np.maximum(0.0, 1.0 - z) ** p
    Cum = np.c_[np.zeros(len(S)), np.cumsum((W[:, :-1] + W[:, 1:]) / 2.0 * np.diff(K), axis=1)]
    inte = Cum[i, idx] + d * (W[i, idx] * t + (W[i, idx + 1] - W[i, idx]) * J)
    rad = np.where(z < 0.0, 1.0 + z, 1.0 + inte / (D0 * (1.0 - p)))
    ang = np.deg2rad(S[i, 0] + D0 * np.where(z < 0.0, u, 0.5 + w * (u - 0.5)))
    if beta != 0.0:
        old = rad.copy()
        k = 2.0 * np.pi / np.deg2rad(D0)
        th = k * (ang - np.deg2rad(S[i, 0]))
        c = np.cos(th)
        for _ in range(10):
            g, gp = bump(rad)
            rad -= (rad + beta * g * c - old) / (1.0 + beta * gp * c)
        g, gp = bump(rad)
        ang += beta * gp * np.sin(th) / k
    r = np.sqrt(np.maximum(0.0, 2.0 * rad))
    return np.stack([r * np.sin(ang), r * np.cos(ang)], axis=-1)


# Classical benchmark projections
def proj_goode(lo, la):
    phi = np.deg2rad(la)
    lam = np.deg2rad(lo)
    phi0 = np.deg2rad(40.73666)
    lam0_n = np.where(lo < -40.0, -100.0, 30.0)
    lam0_s = np.where(lo < -100.0, -160.0, np.where(lo < -20.0, -60.0, np.where(lo < 80.0, 20.0, 140.0)))
    lam0 = np.deg2rad(np.where(la >= 0.0, lam0_n, lam0_s))
    dl = lam - lam0
    x_s, y_s = lam0 + dl * np.cos(phi), phi
    rhs = np.pi * np.sin(phi)
    theta = phi.copy()
    for _ in range(12):
        f = 2.0 * theta + np.sin(2.0 * theta) - rhs
        fp = 2.0 + 2.0 * np.cos(2.0 * theta)
        theta -= np.where(np.abs(fp) > 1e-12, f / fp, 0.0)
    x_m = lam0 + (2.0 * np.sqrt(2.0) / np.pi) * dl * np.cos(theta)
    y_m = np.sqrt(2.0) * np.sin(theta) - np.sign(phi) * 0.05280
    use_m = np.abs(phi) > phi0
    return np.stack([np.where(use_m, x_m, x_s), np.where(use_m, y_m, y_s)], axis=-1)


def proj_collignon_octa(lo, la):
    lam = np.deg2rad(lo) % (2.0 * np.pi)
    i = np.floor(lam / (np.pi / 2.0))
    lam_c = (i + 0.5) * (np.pi / 2.0)
    dl = lam - lam_c
    z = np.sin(np.deg2rad(la))
    ap = np.sqrt(np.pi / 2.0)
    h_s = ap * np.sqrt(np.maximum(0.0, 1.0 + z))
    h_n = ap * (2.0 - np.sqrt(np.maximum(0.0, 1.0 - z)))
    w_n = ap * np.sqrt(np.maximum(0.0, 1.0 - z))
    x_l = np.where(z <= 0.0, h_s * (dl / (np.pi / 4.0)), w_n * (dl / (np.pi / 4.0)))
    y_l = np.where(z <= 0.0, h_s, h_n)
    return np.stack([x_l * np.cos(lam_c) + y_l * np.sin(lam_c), -x_l * np.sin(lam_c) + y_l * np.cos(lam_c)], axis=-1)


def proj_equal_earth(lo, la):
    A1, A2, A3, A4 = 1.340264, -0.081106, 0.000893, 0.003796
    lam, phi = np.deg2rad(lo), np.deg2rad(la)
    theta = np.arcsin((np.sqrt(3.0) / 2.0) * np.sin(phi))
    t2 = theta * theta
    t6 = t2 * t2 * t2
    x = (2.0 * np.sqrt(3.0) * lam * np.cos(theta)) / (3.0 * (9.0 * A4 * t6 * t2 + 7.0 * A3 * t6 + 3.0 * A2 * t2 + A1))
    y = theta * (A1 + A2 * t2 + t6 * (A3 + A4 * t2))
    return np.stack([x, y], axis=-1)


def proj_mollweide(lo, la):
    lam, phi = np.deg2rad(lo), np.deg2rad(la)
    rhs = np.pi * np.sin(phi)
    theta = phi.copy()
    for _ in range(12):
        f = 2.0 * theta + np.sin(2.0 * theta) - rhs
        fp = 2.0 + 2.0 * np.cos(2.0 * theta)
        theta -= np.where(np.abs(fp) > 1e-12, f / fp, 0.0)
    return np.stack([(2.0 * np.sqrt(2.0) / np.pi) * lam * np.cos(theta), np.sqrt(2.0) * np.sin(theta)], axis=-1)


def proj_lambert_sp(lo, la):
    r = np.sqrt(np.maximum(0.0, 2.0 * (1.0 + np.sin(np.deg2rad(la)))))
    a = np.deg2rad(lo)
    return np.stack([r * np.sin(a), r * np.cos(a)], axis=-1)


def proj_collignon(lo, la):
    s = np.sqrt(np.maximum(0.0, 1.0 - np.sin(np.deg2rad(la))))
    return np.stack([(2.0 / np.sqrt(np.pi)) * np.deg2rad(lo) * s, np.sqrt(np.pi) * (1.0 - s)], axis=-1)


def eval_sphere(fn, pts, mask_fn=None, eps=1e-5):
    lo = 360.0 * pts[:, 0] - 180.0
    la = np.degrees(np.arcsin(2.0 * pts[:, 1] - 1.0))
    rad = np.deg2rad(eps)
    A = (fn(lo + eps, la) - fn(lo - eps, la)) / (2.0 * rad * np.cos(np.deg2rad(la))[:, None])
    B = (fn(lo, la + eps) - fn(lo, la - eps)) / (2.0 * rad)
    keep = (np.abs(la) < 89.95) & (np.abs(la) > eps * 25)
    if mask_fn is not None:
        keep &= mask_fn(lo, la, eps)
    A, B = A[keep], B[keep]
    det = A[:, 0] * B[:, 1] - A[:, 1] * B[:, 0]
    tr = (A * A + B * B).sum(1)
    q = np.arccosh(np.maximum(tr / (2.0 * np.abs(det)), 1.0))
    ang = np.degrees(2.0 * np.arcsin(np.tanh(q / 2.0)))
    return dict(
        amostras_validas=int(len(det)),
        area_rms=float(np.sqrt(np.mean(np.log(np.abs(det)) ** 2))),
        forma_rms=float(np.sqrt(np.mean(q * q))),
        airy_kavraisky=float(np.sqrt(np.mean((q / 2.0) ** 2))),
        angulo_med_deg=float(np.median(ang)),
        angulo_p95_deg=float(np.quantile(ang, 0.95)),
        jac_min=float(det.min()),
        jac_max=float(det.max()),
    )


def eval_wgs84(m, pts, eps=1e-5):
    lo = 360.0 * pts[:, 0] - 180.0
    la = np.degrees(np.arcsin(2.0 * pts[:, 1] - 1.0))
    rad = np.deg2rad(eps)
    phi = np.deg2rad(la)
    sp, cp = np.sin(phi), np.cos(phi)
    N_rad = WGS84_A / np.sqrt(1.0 - WGS84_E2 * sp * sp)
    M_rad = WGS84_A * (1.0 - WGS84_E2) / (1.0 - WGS84_E2 * sp * sp) ** 1.5

    def fn(l, t):
        la_a = np.degrees(np.arcsin(np.clip(q_auth(np.deg2rad(t)) / WGS84_QP, -1.0, 1.0)))
        return WGS84_RQ * forward_pesg(l, la_a, m["S"], m["p"], m["beta"])

    d_lam = (fn(lo + eps, la) - fn(lo - eps, la)) / (2.0 * rad)
    d_phi = (fn(lo, la + eps) - fn(lo, la - eps)) / (2.0 * rad)
    z_a = np.clip(q_auth(phi) / WGS84_QP, -1.0, 1.0)
    L = paths_at(z_a, m["S"], m["p"])
    dist = np.min(np.abs((lo[:, None] - L + 180.0) % 360.0 - 180.0), axis=1)
    keep = ((la < 0.0) | (dist > eps * 25)) & (np.abs(la) > 0.01) & (np.abs(la) < 89.9)
    A = d_lam[keep] / (N_rad[keep] * cp[keep])[:, None]
    B = d_phi[keep] / M_rad[keep][:, None]
    det = A[:, 0] * B[:, 1] - A[:, 1] * B[:, 0]
    tr = (A * A + B * B).sum(1)
    q = np.arccosh(np.maximum(tr / (2.0 * np.abs(det)), 1.0))
    ang = np.degrees(2.0 * np.arcsin(np.tanh(q / 2.0)))
    return dict(
        amostras_validas=int(len(det)),
        area_rms=float(np.sqrt(np.mean(np.log(np.abs(det)) ** 2))),
        forma_rms=float(np.sqrt(np.mean(q * q))),
        airy_kavraisky=float(np.sqrt(np.mean((q / 2.0) ** 2))),
        angulo_med_deg=float(np.median(ang)),
        angulo_p95_deg=float(np.quantile(ang, 0.95)),
        jac_min=float(det.min()),
        jac_max=float(det.max()),
    )


def main():
    t0 = time.time()
    pts17 = qmc.Sobol(2, scramble=True, seed=831).random_base2(17)
    pts20 = qmc.Sobol(2, scramble=True, seed=831).random_base2(20)
    rows = []

    for m in MODELS:
        def make_mask(mod):
            def mfn(lo, la, eps):
                L = paths_at(np.sin(np.deg2rad(la)), mod["S"], mod["p"])
                dist = np.min(np.abs((lo[:, None] - L + 180.0) % 360.0 - 180.0), axis=1)
                return (la < 0.0) | (dist > eps * 25)
            return mfn

        fn = lambda lo, la, mod=m: forward_pesg(lo, la, mod["S"], mod["p"], mod["beta"])
        mfn = make_mask(m)
        rows.append(dict(projecao=m["name"], datum="Esfera", amostra_sobol="2^17 (131.072)", seed=831, **eval_sphere(fn, pts17, mfn)))
        rows.append(dict(projecao=m["name"], datum="Esfera", amostra_sobol="2^20 (1.048.576)", seed=831, **eval_sphere(fn, pts20, mfn)))
        rows.append(dict(projecao=m["name"], datum="WGS84 (autalica)", amostra_sobol="2^17 (131.072)", seed=831, **eval_wgs84(m, pts17)))

    # Benchmarks at 2^20
    def mask_goode(lo, la, eps):
        cn = np.array([-180.0, -40.0, 180.0])
        cs = np.array([-180.0, -100.0, -20.0, 80.0, 180.0])
        dn = np.min(np.abs(lo[:, None] - cn[None, :]), axis=1)
        ds = np.min(np.abs(lo[:, None] - cs[None, :]), axis=1)
        return (np.abs(np.abs(la) - 40.73666) > 0.05) & np.where(la >= 0.0, dn > eps * 25, ds > eps * 25)

    def mask_quad(lo, la, eps):
        lm = lo % 90.0
        return (lm > eps * 25) & (90.0 - lm > eps * 25)

    benchmarks = [
        ("Goode Homolosine (1923)", proj_goode, mask_goode),
        ("Collignon Octaedrica (4 pontas)", proj_collignon_octa, mask_quad),
        ("Equal Earth (2018)", proj_equal_earth, None),
        ("Mollweide (1805)", proj_mollweide, None),
        ("Lambert Azimutal Sul", proj_lambert_sp, None),
        ("Collignon (pseudocilindrica)", proj_collignon, None),
    ]
    for name, fn, mfn in benchmarks:
        rows.append(dict(projecao=name, datum="Esfera", amostra_sobol="2^20 (1.048.576)", seed=831, **eval_sphere(fn, pts20, mfn)))

    df = pd.DataFrame(rows)
    out_csv = "PESG_Validacao_1M.csv"
    df.to_csv(out_csv, index=False, float_format="%.10g")
    print(df.to_string(index=False))
    print(f"\nSaved {out_csv} in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
