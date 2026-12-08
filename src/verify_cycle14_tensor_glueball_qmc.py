#!/usr/bin/env python3
"""
Cycle #14 (ARR-2026-2VBGTMYR9T8PPBB5) 4D SU(3) Wrap-Free L=8 Multi-Channel Glueball
(0++ A1+, 2++ E+, 2++ T2+), Schur Zero-Mixing, & 1-Loop Tadpole QMC Campaign on 4D D_4.

Features:
  - Exact vectorized conflict-free Cabibbo-Marinari (1 HB + 1 OR) SU(3) updates on wrap-free L=8 D_4 torus
    (2,048 sites, 24,576 links, 0/18 self-wrapping planes).
  - Closed-form SVD SU(3) polar projection for 4D APE (Creutz string tension chi_{22}) and 3D spatial-only
    FCC (A_3) K_3-staple APE smearing (alpha_3D=0.5, n_3D in {2, 4, 6, 8}; exact zero cross-slice leakage).
  - Exact O_h-irreducible planar loop operators proved in Cycle #14 Lean 4.36.0 (thm07 & thm08):
      * 0++ (A1+): 8-op GEVP (4 smearing levels x {4-plane K_3 sum, 3-plane square sum})
      * 2++ (T2+): 8-op GEVP (4 smearing levels x {3-link {111} triangles, 4-link 60-deg rhombuses}),
                   3 polarizations x 4 time axes = 12x statistics, exact zero VEV
      * 2++ (E+):  8-op GEVP (4 smearing levels x {4-link {100} squares, 4-link 60-deg rhombuses}),
                   2 polarizations x 4 time axes = 8x statistics, exact zero VEV
      * Direct non-perturbative Schur cross-channel correlator <O_{T2+}(t) O_{E+}(0)>
  - Non-perturbative D_4 tadpole factor u_0 = <P_{K_3}>^{1/3} from confining to perturbative beta in {1.20..5.00}
    testing our exact 1-loop tadpole law <1 - P_{K_3}> = 11 / (24 * beta) (11/8 = 4.364x smaller than Z^4).
  - Exact leave-one-out blocked jackknife (n_blocks=10) for ALL observables & GEVP effective masses.
"""
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent

POS_ROOTS = [
    (1, 1, 0, 0), (1, -1, 0, 0), (0, 0, 1, 1), (0, 0, 1, -1),
    (1, 0, 1, 0), (1, 0, -1, 0), (0, 1, 0, 1), (0, 1, 0, -1),
    (1, 0, 0, 1), (1, 0, 0, -1), (0, 1, 1, 0), (0, 1, -1, 0),
]
ALL_ROOTS = POS_ROOTS + [tuple(-x for x in r) for r in POS_ROOTS]
ROOT_MAP = {r: (i, 1) for i, r in enumerate(POS_ROOTS)}
for _i, _r in enumerate(POS_ROOTS):
    ROOT_MAP[tuple(-x for x in _r)] = (_i, -1)

# Exact O_h orthonormal projector matrices from Lean thm08:
H_TRI = np.array([
    [1.0,  1.0,  1.0,  1.0],
    [1.0,  1.0, -1.0, -1.0],
    [1.0, -1.0,  1.0, -1.0],
    [1.0, -1.0, -1.0,  1.0],
], dtype=np.float64) / 2.0

B_SQ = np.array([
    [1.0 / math.sqrt(3.0),  1.0 / math.sqrt(3.0),  1.0 / math.sqrt(3.0)],
    [1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0),  0.0],
    [1.0 / math.sqrt(6.0),  1.0 / math.sqrt(6.0), -2.0 / math.sqrt(6.0)],
], dtype=np.float64)

TRI_PLANES_3D = [(1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1)]
SQ_PLANES_3D = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]


def add4(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])


def sub4(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3])


def dot4(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]


def cross3(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def canon_dir3(v):
    g = math.gcd(math.gcd(abs(v[0]), abs(v[1])), abs(v[2]))
    v = (v[0] // g, v[1] // g, v[2] // g)
    for x in v:
        if x != 0:
            return v if x > 0 else (-v[0], -v[1], -v[2])
    return v


def build_d4_torus(L):
    sites = []
    site_idx = {}
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    if (x0 + x1 + x2 + x3) % 2 == 0:
                        site_idx[(x0, x1, x2, x3)] = len(sites)
                        sites.append((x0, x1, x2, x3))
    N = len(sites)
    n_links = 12 * N

    def wrap(x):
        return (x[0] % L, x[1] % L, x[2] % L, x[3] % L)

    def link_id(x, r):
        idx, sgn = ROOT_MAP[r]
        if sgn == 1:
            return site_idx[wrap(x)] * 12 + idx
        return n_links + site_idx[wrap(add4(x, r))] * 12 + idx

    def canon_poly(verts):
        mn = min(verts)
        return tuple(sorted(sub4(v, mn) for v in verts))

    root_set = set(ALL_ROOTS)
    k3_rel = []
    seen_k3 = set()
    for a in ALL_ROOTS:
        for b in ALL_ROOTS:
            if sub4(b, a) in root_set:
                key = canon_poly([(0, 0, 0, 0), a, b])
                if key not in seen_k3:
                    seen_k3.add(key)
                    k3_rel.append(key)
    assert len(k3_rel) == 32

    k4_rel = []
    seen_k4 = set()
    for i, a in enumerate(ALL_ROOTS):
        for j in range(i + 1, len(ALL_ROOTS)):
            b = ALL_ROOTS[j]
            if sub4(b, a) not in root_set:
                continue
            for k in range(j + 1, len(ALL_ROOTS)):
                c = ALL_ROOTS[k]
                if sub4(c, a) in root_set and sub4(c, b) in root_set:
                    key = canon_poly([(0, 0, 0, 0), a, b, c])
                    if key not in seen_k4:
                        seen_k4.add(key)
                        k4_rel.append(key)
    assert len(k4_rel) == 24

    ptet_rel = []
    for v0, v1, v2, v3 in k4_rel:
        ptet_rel.append((v0, v1, v2, v3))
        ptet_rel.append((v0, v1, v3, v2))
        ptet_rel.append((v0, v2, v1, v3))
    assert len(ptet_rel) == 72

    k3_staples = [[] for _ in range(12)]
    pt_staples = [[] for _ in range(12)]
    for d in range(12):
        ed = POS_ROOTS[d]
        for r1 in ALL_ROOTS:
            r2 = sub4(ed, r1)
            if r2 in root_set:
                k3_staples[d].append(((ed, sub4(r1, ed)), (r1, sub4((0, 0, 0, 0), r1))))
        assert len(k3_staples[d]) == 8

        seen_ps = set()
        for q in ptet_rel:
            for s in range(4):
                u = q[s]
                v = q[(s + 1) % 4]
                diff = sub4(v, u)
                if diff == ed:
                    w2 = sub4(q[(s + 2) % 4], u)
                    w3 = sub4(q[(s + 3) % 4], u)
                    key = (w2, w3)
                    if key not in seen_ps:
                        seen_ps.add(key)
                        pt_staples[d].append(((ed, sub4(w2, ed)), (w2, sub4(w3, w2)), (w3, sub4((0, 0, 0, 0), w3))))
                elif diff == tuple(-x for x in ed):
                    w2 = sub4(q[(s + 3) % 4], v)
                    w3 = sub4(q[(s + 2) % 4], v)
                    key = (w2, w3)
                    if key not in seen_ps:
                        seen_ps.add(key)
                        pt_staples[d].append(((ed, sub4(w2, ed)), (w2, sub4(w3, w2)), (w3, sub4((0, 0, 0, 0), w3))))
        assert len(pt_staples[d]) == 24

    color_batches = []
    for d in range(12):
        by_par = {}
        for s_i, x in enumerate(sites):
            par = (x[0] & 1, x[1] & 1, x[2] & 1, x[3] & 1)
            by_par.setdefault(par, []).append(s_i)
        for par, slist in sorted(by_par.items()):
            s_arr = np.array(slist, dtype=np.int32)
            lids = s_arr * 12 + d
            k3_idx = np.empty((len(slist), 8, 2), dtype=np.int32)
            pt_idx = np.empty((len(slist), 24, 3), dtype=np.int32)
            for m, s_i in enumerate(slist):
                x = sites[s_i]
                for k, ((o1, r1), (o2, r2)) in enumerate(k3_staples[d]):
                    k3_idx[m, k, 0] = link_id(add4(x, o1), r1)
                    k3_idx[m, k, 1] = link_id(add4(x, o2), r2)
                for k, ((o1, r1), (o2, r2), (o3, r3)) in enumerate(pt_staples[d]):
                    pt_idx[m, k, 0] = link_id(add4(x, o1), r1)
                    pt_idx[m, k, 1] = link_id(add4(x, o2), r2)
                    pt_idx[m, k, 2] = link_id(add4(x, o3), r3)
            color_batches.append((lids, k3_idx, pt_idx))

    all_k3_staples = np.empty((n_links, 8, 2), dtype=np.int32)
    for s_i, x in enumerate(sites):
        for d in range(12):
            lid = s_i * 12 + d
            for k, ((o1, r1), (o2, r2)) in enumerate(k3_staples[d]):
                all_k3_staples[lid, k, 0] = link_id(add4(x, o1), r1)
                all_k3_staples[lid, k, 1] = link_id(add4(x, o2), r2)

    k3_plaq_idx = np.empty((N * 32, 3), dtype=np.int32)
    pt_plaq_idx = np.empty((N * 72, 4), dtype=np.int32)
    c3 = c4 = 0
    for x in sites:
        for v0, v1, v2 in k3_rel:
            k3_plaq_idx[c3, 0] = link_id(add4(x, v0), sub4(v1, v0))
            k3_plaq_idx[c3, 1] = link_id(add4(x, v1), sub4(v2, v1))
            k3_plaq_idx[c3, 2] = link_id(add4(x, v2), sub4(v0, v2))
            c3 += 1
        for v0, v1, v2, v3 in ptet_rel:
            pt_plaq_idx[c4, 0] = link_id(add4(x, v0), sub4(v1, v0))
            pt_plaq_idx[c4, 1] = link_id(add4(x, v1), sub4(v2, v1))
            pt_plaq_idx[c4, 2] = link_id(add4(x, v2), sub4(v3, v2))
            pt_plaq_idx[c4, 3] = link_id(add4(x, v3), sub4(v0, v3))
            c4 += 1

    # Planar Wilson loops for string tension chi_{22} (orth and 60-deg)
    planes = {"orth": [], "60": []}
    for i in range(12):
        for j in range(i + 1, 12):
            ri, rj = POS_ROOTS[i], POS_ROOTS[j]
            dp = dot4(ri, rj)
            if dp == 0:
                planes["orth"].append((ri, rj))
            elif dp == 1:
                planes["60"].append((ri, rj))
            elif dp == -1:
                planes["60"].append((ri, tuple(-x for x in rj)))
    assert len(planes["orth"]) == 18 and len(planes["60"]) == 48

    def build_rect_indices(plane_list, R, T):
        perim = 2 * (R + T)
        arr = np.empty((N * len(plane_list), perim), dtype=np.int32)
        row = 0
        for x in sites:
            for r1, r2 in plane_list:
                nr1 = tuple(-v for v in r1)
                nr2 = tuple(-v for v in r2)
                cur = x
                k = 0
                for _ in range(R):
                    arr[row, k] = link_id(cur, r1); cur = add4(cur, r1); k += 1
                for _ in range(T):
                    arr[row, k] = link_id(cur, r2); cur = add4(cur, r2); k += 1
                for _ in range(R):
                    arr[row, k] = link_id(cur, nr1); cur = add4(cur, nr1); k += 1
                for _ in range(T):
                    arr[row, k] = link_id(cur, nr2); cur = add4(cur, nr2); k += 1
                row += 1
        return arr

    wilson_idx = {}
    for fam in ("orth", "60"):
        for (R, T) in [(1, 1), (1, 2), (2, 2)]:
            wilson_idx[f"{fam}_{R}x{T}"] = build_rect_indices(planes[fam], R, T)

    # =========================================================================
    # 3D SPATIAL-ONLY FCC (A_3) GEOMETRY WITH EXACT O_h PLANE-CLASS GROUPING
    # =========================================================================
    spatial_axes = []
    sites_per_slice = N // L
    for mu in range(4):
        sp_coords = [c for c in range(4) if c != mu]
        sp_dirs = [d for d in range(12) if POS_ROOTS[d][mu] == 0]
        sp_all_roots = [r for r in ALL_ROOTS if r[mu] == 0]
        sp_root_set = set(sp_all_roots)
        assert len(sp_dirs) == 6 and len(sp_all_roots) == 12

        def proj3(v4):
            return (v4[sp_coords[0]], v4[sp_coords[1]], v4[sp_coords[2]])

        sp_k3_st = {}
        for d in sp_dirs:
            ed = POS_ROOTS[d]
            sts = [
                ((ed, sub4(r1, ed)), (r1, sub4((0, 0, 0, 0), r1)))
                for r1 in sp_all_roots
                if sub4(ed, r1) in sp_root_set
            ]
            assert len(sts) == 4
            sp_k3_st[d] = sts

        sp_lids = np.empty(6 * N, dtype=np.int32)
        sp_staples = np.empty((6 * N, 4, 2), dtype=np.int32)
        idx_c = 0
        for s_i, x in enumerate(sites):
            for d in sp_dirs:
                sp_lids[idx_c] = s_i * 12 + d
                for k, ((o1, r1), (o2, r2)) in enumerate(sp_k3_st[d]):
                    sp_staples[idx_c, k, 0] = link_id(add4(x, o1), r1)
                    sp_staples[idx_c, k, 1] = link_id(add4(x, o2), r2)
                idx_c += 1

        # 8 spatial K3 triangles classified into 4 {111} plane classes (2 per plane)
        sp_k3_by_p = [[] for _ in range(4)]
        for tri in k3_rel:
            if tri[0][mu] == 0 and tri[1][mu] == 0 and tri[2][mu] == 0:
                e1 = proj3(sub4(tri[1], tri[0]))
                e2 = proj3(sub4(tri[2], tri[0]))
                n3 = canon_dir3(cross3(e1, e2))
                sp_k3_by_p[TRI_PLANES_3D.index(n3)].append(tri)
        assert all(len(v) == 2 for v in sp_k3_by_p)

        # 3 spatial orthogonal squares classified into 3 {100} plane classes (1 per plane)
        sp_sq_by_p = [[] for _ in range(3)]
        # 12 spatial 60-deg rhombuses classified BOTH by 4 {111} planes (3/plane) AND by 3 shared axes (4/axis)
        sp_rh_by_p = [[] for _ in range(4)]
        sp_rh_by_ax = [[] for _ in range(3)]
        for ii in range(6):
            for jj in range(ii + 1, 6):
                ra = POS_ROOTS[sp_dirs[ii]]
                rb = POS_ROOTS[sp_dirs[jj]]
                dp = dot4(ra, rb)
                if dp == 0:
                    n3 = canon_dir3(cross3(proj3(ra), proj3(rb)))
                    sp_sq_by_p[SQ_PLANES_3D.index(n3)].append((ra, rb))
                elif dp == 1 or dp == -1:
                    rb_use = rb if dp == 1 else tuple(-x for x in rb)
                    n3 = canon_dir3(cross3(proj3(ra), proj3(rb_use)))
                    sp_rh_by_p[TRI_PLANES_3D.index(n3)].append((ra, rb_use))
                    p3a, p3b = proj3(ra), proj3(rb_use)
                    shared = [ax for ax in range(3) if abs(p3a[ax]) == 1 and abs(p3b[ax]) == 1]
                    assert len(shared) == 1
                    sp_rh_by_ax[shared[0]].append((ra, rb_use))
        assert all(len(v) == 1 for v in sp_sq_by_p)
        assert all(len(v) == 3 for v in sp_rh_by_p)
        assert all(len(v) == 4 for v in sp_rh_by_ax)

        # Build time-slice index tables
        k3_by_tp = np.empty((L, 4, sites_per_slice * 2, 3), dtype=np.int32)
        sq_by_tp = np.empty((L, 3, sites_per_slice, 4), dtype=np.int32)
        rh_by_tp = np.empty((L, 4, sites_per_slice * 3, 4), dtype=np.int32)
        rh_by_ta = np.empty((L, 3, sites_per_slice * 4, 4), dtype=np.int32)
        ck3 = [[0] * 4 for _ in range(L)]
        csq = [[0] * 3 for _ in range(L)]
        crp = [[0] * 4 for _ in range(L)]
        cra = [[0] * 3 for _ in range(L)]

        for x in sites:
            t = x[mu]
            for p_i in range(4):
                for v0, v1, v2 in sp_k3_by_p[p_i]:
                    c = ck3[t][p_i]
                    k3_by_tp[t, p_i, c, 0] = link_id(add4(x, v0), sub4(v1, v0))
                    k3_by_tp[t, p_i, c, 1] = link_id(add4(x, v1), sub4(v2, v1))
                    k3_by_tp[t, p_i, c, 2] = link_id(add4(x, v2), sub4(v0, v2))
                    ck3[t][p_i] += 1
                for ra, rb in sp_rh_by_p[p_i]:
                    nra = tuple(-v for v in ra)
                    nrb = tuple(-v for v in rb)
                    c = crp[t][p_i]
                    rh_by_tp[t, p_i, c, 0] = link_id(x, ra)
                    rh_by_tp[t, p_i, c, 1] = link_id(add4(x, ra), rb)
                    rh_by_tp[t, p_i, c, 2] = link_id(add4(add4(x, ra), rb), nra)
                    rh_by_tp[t, p_i, c, 3] = link_id(add4(x, rb), nrb)
                    crp[t][p_i] += 1
            for q_i in range(3):
                for ra, rb in sp_sq_by_p[q_i]:
                    nra = tuple(-v for v in ra)
                    nrb = tuple(-v for v in rb)
                    c = csq[t][q_i]
                    sq_by_tp[t, q_i, c, 0] = link_id(x, ra)
                    sq_by_tp[t, q_i, c, 1] = link_id(add4(x, ra), rb)
                    sq_by_tp[t, q_i, c, 2] = link_id(add4(add4(x, ra), rb), nra)
                    sq_by_tp[t, q_i, c, 3] = link_id(add4(x, rb), nrb)
                    csq[t][q_i] += 1
                for ra, rb in sp_rh_by_ax[q_i]:
                    nra = tuple(-v for v in ra)
                    nrb = tuple(-v for v in rb)
                    c = cra[t][q_i]
                    rh_by_ta[t, q_i, c, 0] = link_id(x, ra)
                    rh_by_ta[t, q_i, c, 1] = link_id(add4(x, ra), rb)
                    rh_by_ta[t, q_i, c, 2] = link_id(add4(add4(x, ra), rb), nra)
                    rh_by_ta[t, q_i, c, 3] = link_id(add4(x, rb), nrb)
                    cra[t][q_i] += 1

        spatial_axes.append({
            "mu": mu,
            "sp_lids": sp_lids,
            "sp_staples": sp_staples,
            "k3_by_tp": k3_by_tp,
            "sq_by_tp": sq_by_tp,
            "rh_by_tp": rh_by_tp,
            "rh_by_ta": rh_by_ta,
        })

    return {
        "L": L, "N": N, "n_links": n_links, "sites": sites, "site_idx": site_idx,
        "color_batches": color_batches, "all_k3_staples": all_k3_staples,
        "k3_plaq_idx": k3_plaq_idx, "pt_plaq_idx": pt_plaq_idx,
        "wilson_idx": wilson_idx, "spatial_axes": spatial_axes,
    }


def haar_su3(rng, n):
    z = rng.normal(size=(n, 3, 3)) + 1j * rng.normal(size=(n, 3, 3))
    q, r = np.linalg.qr(z)
    d = np.diagonal(r, axis1=1, axis2=2)
    ph = d / np.abs(d)
    q = q * ph[:, None, :]
    det = np.linalg.det(q)
    return q / (det[:, None, None] ** (1.0 / 3.0))


def reunitarize_su3(U):
    c0 = U[:, :, 0]
    c0 = c0 / np.linalg.norm(c0, axis=1, keepdims=True)
    c1 = U[:, :, 1]
    c1 = c1 - np.sum(np.conj(c0) * c1, axis=1, keepdims=True) * c0
    c1 = c1 / np.linalg.norm(c1, axis=1, keepdims=True)
    c2 = np.conj(np.cross(c0, c1))
    return np.stack([c0, c1, c2], axis=2)


def kp_su2_batch(rng, a_arr):
    m = len(a_arr)
    x0 = np.empty(m, dtype=np.float64)
    small = a_arr < 1e-6
    todo = np.where(~small)[0]
    if np.any(small):
        x0[small] = rng.uniform(-1.0, 1.0, size=int(np.sum(small)))
    while len(todo) > 0:
        a = a_arr[todo]
        r1 = rng.uniform(1e-12, 1.0, size=len(todo))
        r2 = rng.uniform(1e-12, 1.0, size=len(todo))
        r3 = rng.uniform(0.0, 1.0, size=len(todo))
        r4 = rng.uniform(0.0, 1.0, size=len(todo))
        lam2 = -(np.log(r1) + np.cos(2.0 * math.pi * r3) ** 2 * np.log(r2)) / (2.0 * a)
        acc = (lam2 <= 1.0) & (r4 * r4 <= 1.0 - lam2)
        if np.any(acc):
            x0[todo[acc]] = 1.0 - 2.0 * lam2[acc]
            todo = todo[~acc]
    sin_th = np.sqrt(np.maximum(0.0, 1.0 - x0 * x0))
    cos_ph = rng.uniform(-1.0, 1.0, size=m)
    sin_ph = np.sqrt(np.maximum(0.0, 1.0 - cos_ph * cos_ph))
    psi = rng.uniform(0.0, 2.0 * math.pi, size=m)
    return x0, sin_th * sin_ph * np.cos(psi), sin_th * sin_ph * np.sin(psi), sin_th * cos_ph


def extract_su2_block(W, i, j):
    wii = W[:, i, i]; wij = W[:, i, j]; wji = W[:, j, i]; wjj = W[:, j, j]
    a0 = 0.5 * (np.real(wii) + np.real(wjj))
    a1 = 0.5 * (np.imag(wij) + np.imag(wji))
    a2 = 0.5 * (np.real(wij) - np.real(wji))
    a3 = 0.5 * (np.imag(wii) - np.imag(wjj))
    return a0, a1, a2, a3, np.sqrt(a0 * a0 + a1 * a1 + a2 * a2 + a3 * a3)


def su2_from_q(q0, q1, q2, q3):
    R = np.empty((len(q0), 2, 2), dtype=np.complex128)
    R[:, 0, 0] = q0 + 1j * q3
    R[:, 0, 1] = q2 + 1j * q1
    R[:, 1, 0] = -q2 + 1j * q1
    R[:, 1, 1] = q0 - 1j * q3
    return R


def left_mul_subgroup(U, R2, i, j):
    u_i = U[:, i, :].copy()
    u_j = U[:, j, :].copy()
    U[:, i, :] = R2[:, 0, 0:1] * u_i + R2[:, 0, 1:2] * u_j
    U[:, j, :] = R2[:, 1, 0:1] * u_i + R2[:, 1, 1:2] * u_j


def compute_batch_staple(U_both, k3_idx, pt_idx, c_k3, c_pt):
    m = k3_idx.shape[0]
    S = np.zeros((m, 3, 3), dtype=np.complex128)
    if c_k3 != 0.0:
        S += c_k3 * np.sum(U_both[k3_idx[:, :, 0]] @ U_both[k3_idx[:, :, 1]], axis=1)
    if c_pt != 0.0:
        S += c_pt * np.sum((U_both[pt_idx[:, :, 0]] @ U_both[pt_idx[:, :, 1]]) @ U_both[pt_idx[:, :, 2]], axis=1)
    return S


def cm_hb_sweep(rng, U, U_both, lat, beta, w_k3):
    n_links = lat["n_links"]
    c_k3 = 3.0 * w_k3
    c_pt = 1.0 - w_k3
    pref = (2.0 / 3.0) * beta
    for lids, k3_idx, pt_idx in lat["color_batches"]:
        S = compute_batch_staple(U_both, k3_idx, pt_idx, c_k3, c_pt)
        u_sub = U[lids].copy()
        for (i, j) in ((0, 1), (0, 2), (1, 2)):
            W = u_sub @ S
            a0, a1, a2, a3, k = extract_su2_block(W, i, j)
            x0, x1, x2, x3 = kp_su2_batch(rng, pref * k)
            inv_k = np.where(k > 1e-12, 1.0 / np.where(k > 1e-12, k, 1.0), 0.0)
            v0 = np.where(k > 1e-12, a0 * inv_k, 1.0)
            v1 = np.where(k > 1e-12, -a1 * inv_k, 0.0)
            v2 = np.where(k > 1e-12, -a2 * inv_k, 0.0)
            v3 = np.where(k > 1e-12, -a3 * inv_k, 0.0)
            r0 = x0 * v0 - x1 * v1 - x2 * v2 - x3 * v3
            r1 = x0 * v1 + x1 * v0 + x2 * v3 - x3 * v2
            r2 = x0 * v2 - x1 * v3 + x2 * v0 + x3 * v1
            r3 = x0 * v3 + x1 * v2 - x2 * v1 + x3 * v0
            left_mul_subgroup(u_sub, su2_from_q(r0, r1, r2, r3), i, j)
        u_sub = reunitarize_su3(u_sub)
        U[lids] = u_sub
        U_both[lids] = u_sub
        U_both[n_links + lids] = np.conj(np.swapaxes(u_sub, 1, 2))


def cm_or_sweep(U, U_both, lat, w_k3):
    n_links = lat["n_links"]
    c_k3 = 3.0 * w_k3
    c_pt = 1.0 - w_k3
    for lids, k3_idx, pt_idx in lat["color_batches"]:
        S = compute_batch_staple(U_both, k3_idx, pt_idx, c_k3, c_pt)
        u_sub = U[lids].copy()
        for (i, j) in ((0, 1), (0, 2), (1, 2)):
            W = u_sub @ S
            a0, a1, a2, a3, k = extract_su2_block(W, i, j)
            good = k > 1e-12
            inv_k = np.where(good, 1.0 / np.where(good, k, 1.0), 0.0)
            v0 = np.where(good, a0 * inv_k, 1.0)
            v1 = np.where(good, -a1 * inv_k, 0.0)
            v2 = np.where(good, -a2 * inv_k, 0.0)
            v3 = np.where(good, -a3 * inv_k, 0.0)
            r0 = v0 * v0 - v1 * v1 - v2 * v2 - v3 * v3
            r1 = 2.0 * v0 * v1
            r2 = 2.0 * v0 * v2
            r3 = 2.0 * v0 * v3
            left_mul_subgroup(u_sub, su2_from_q(r0, r1, r2, r3), i, j)
        u_sub = reunitarize_su3(u_sub)
        U[lids] = u_sub
        U_both[lids] = u_sub
        U_both[n_links + lids] = np.conj(np.swapaxes(u_sub, 1, 2))


def polar_project_su3(W):
    """Exact closed-form gauge-covariant SU(3) polar projection: V = U_svd V_svd^dag exp(-i arg(det)/3)."""
    u_svd, _, vh_svd = np.linalg.svd(W)
    V = u_svd @ vh_svd
    det = np.linalg.det(V)
    return V * np.exp(-1j * np.angle(det) / 3.0)[:, None, None]


def ape_smear_step_4d(U, lat, alpha=0.5):
    n_links = lat["n_links"]
    U_both = np.empty((2 * n_links, 3, 3), dtype=np.complex128)
    U_both[:n_links] = U
    U_both[n_links:] = np.conj(np.swapaxes(U, 1, 2))
    st = lat["all_k3_staples"]
    S_sum = np.sum(U_both[st[:, :, 0]] @ U_both[st[:, :, 1]], axis=1)
    W = (1.0 - alpha) * U + (alpha / 8.0) * np.conj(np.swapaxes(S_sum, 1, 2))
    return polar_project_su3(W)


def ape_smear_step_3d(U_full, sp_axis, n_links, alpha=0.5):
    """Purely 3D spatial-only FCC K3-staple APE smearing on time slices x_mu = t (zero time mixing)."""
    U_both = np.empty((2 * n_links, 3, 3), dtype=np.complex128)
    U_both[:n_links] = U_full
    U_both[n_links:] = np.conj(np.swapaxes(U_full, 1, 2))
    lids = sp_axis["sp_lids"]
    st = sp_axis["sp_staples"]
    S_sum = np.sum(U_both[st[:, :, 0]] @ U_both[st[:, :, 1]], axis=1)
    W = (1.0 - alpha) * U_full[lids] + (alpha / 4.0) * np.conj(np.swapaxes(S_sum, 1, 2))
    U_new = U_full.copy()
    U_new[lids] = polar_project_su3(W)
    return U_new


def measure_plaquettes(U_both, lat):
    idx3 = lat["k3_plaq_idx"]
    P3 = (U_both[idx3[:, 0]] @ U_both[idx3[:, 1]]) @ U_both[idx3[:, 2]]
    pk3 = float(np.mean(np.real(np.trace(P3, axis1=1, axis2=2))) / 3.0)
    idx4 = lat["pt_plaq_idx"]
    P4 = ((U_both[idx4[:, 0]] @ U_both[idx4[:, 1]]) @ U_both[idx4[:, 2]]) @ U_both[idx4[:, 3]]
    ppt = float(np.mean(np.real(np.trace(P4, axis1=1, axis2=2))) / 3.0)
    return pk3, ppt


def measure_wilson_all(U, lat):
    n_links = lat["n_links"]
    U_both = np.empty((2 * n_links, 3, 3), dtype=np.complex128)
    U_both[:n_links] = U
    U_both[n_links:] = np.conj(np.swapaxes(U, 1, 2))
    out = {}
    for key, idx in lat["wilson_idx"].items():
        P = U_both[idx[:, 0]].copy()
        for k in range(1, idx.shape[1]):
            P = P @ U_both[idx[:, k]]
        out[key] = float(np.mean(np.real(np.trace(P, axis1=1, axis2=2))) / 3.0)
    return out


def measure_glueball_channels_all_axes(U, lat, sp_levels=(2, 4, 6, 8), alpha_3d=0.5):
    """
    Measure zero-momentum O_h-irreducible spatial glueball operators across ALL 4 time axes mu in {0..3}:
      - A1p: shape (4, 2*n_lv, L)       [0++ scalar: tri_A1+, sq_A1+]
      - T2p: shape (4, 3, 2*n_lv, L)    [2++ T2+ (3 polarizations): tri_T2+, rh60_T2+]
      - Ep:  shape (4, 2, 2*n_lv, L)    [2++ E+  (2 polarizations): sq_E+,   rh60_E+]
    """
    L = lat["L"]
    n_links = lat["n_links"]
    max_lv = max(sp_levels)
    lv_set = set(sp_levels)
    n_lv = len(sp_levels)
    A1p = np.empty((4, 2 * n_lv, L), dtype=np.float64)
    T2p = np.empty((4, 3, 2 * n_lv, L), dtype=np.float64)
    Ep = np.empty((4, 2, 2 * n_lv, L), dtype=np.float64)

    for mu in range(4):
        sp_axis = lat["spatial_axes"][mu]
        k3_tp = sp_axis["k3_by_tp"]
        sq_tp = sp_axis["sq_by_tp"]
        rh_tp = sp_axis["rh_by_tp"]
        rh_ta = sp_axis["rh_by_ta"]
        U_cur = U.copy()
        lv_idx = 0
        for step in range(1, max_lv + 1):
            U_cur = ape_smear_step_3d(U_cur, sp_axis, n_links, alpha=alpha_3d)
            if step in lv_set:
                U_both = np.empty((2 * n_links, 3, 3), dtype=np.complex128)
                U_both[:n_links] = U_cur
                U_both[n_links:] = np.conj(np.swapaxes(U_cur, 1, 2))
                for t in range(L):
                    # 4 {111} triangle planes -> H_TRI -> A1+ (row 0) & T2+ (rows 1..3)
                    tr_vec = np.empty(4, dtype=np.float64)
                    rh_pvec = np.empty(4, dtype=np.float64)
                    for p_i in range(4):
                        i3 = k3_tp[t, p_i]
                        P3 = (U_both[i3[:, 0]] @ U_both[i3[:, 1]]) @ U_both[i3[:, 2]]
                        tr_vec[p_i] = float(np.mean(np.real(np.trace(P3, axis1=1, axis2=2))) / 3.0)
                        i4 = rh_tp[t, p_i]
                        P4 = ((U_both[i4[:, 0]] @ U_both[i4[:, 1]]) @ U_both[i4[:, 2]]) @ U_both[i4[:, 3]]
                        rh_pvec[p_i] = float(np.mean(np.real(np.trace(P4, axis1=1, axis2=2))) / 3.0)
                    tr_proj = H_TRI @ tr_vec
                    rh_t2_proj = H_TRI @ rh_pvec

                    # 3 {100} square planes & 3 shared-axis rh60 sums -> B_SQ -> A1+ (row 0) & E+ (rows 1..2)
                    sq_vec = np.empty(3, dtype=np.float64)
                    rh_avec = np.empty(3, dtype=np.float64)
                    for q_i in range(3):
                        i4s = sq_tp[t, q_i]
                        P4s = ((U_both[i4s[:, 0]] @ U_both[i4s[:, 1]]) @ U_both[i4s[:, 2]]) @ U_both[i4s[:, 3]]
                        sq_vec[q_i] = float(np.mean(np.real(np.trace(P4s, axis1=1, axis2=2))) / 3.0)
                        i4a = rh_ta[t, q_i]
                        P4a = ((U_both[i4a[:, 0]] @ U_both[i4a[:, 1]]) @ U_both[i4a[:, 2]]) @ U_both[i4a[:, 3]]
                        rh_avec[q_i] = float(np.mean(np.real(np.trace(P4a, axis1=1, axis2=2))) / 3.0)
                    sq_proj = B_SQ @ sq_vec
                    rh_e_proj = B_SQ @ rh_avec

                    A1p[mu, 2 * lv_idx, t] = tr_proj[0]
                    A1p[mu, 2 * lv_idx + 1, t] = sq_proj[0]
                    T2p[mu, :, 2 * lv_idx, t] = tr_proj[1:4]
                    T2p[mu, :, 2 * lv_idx + 1, t] = rh_t2_proj[1:4]
                    Ep[mu, :, 2 * lv_idx, t] = sq_proj[1:3]
                    Ep[mu, :, 2 * lv_idx + 1, t] = rh_e_proj[1:3]
                lv_idx += 1
    return A1p, T2p, Ep


def verify_preflight():
    """Verify exact 4D/3D APE gauge invariance across A1+, E+, T2+, zero time-slice leakage, & HB sign."""
    lat4 = build_d4_torus(4)
    rng = np.random.default_rng(141414)
    U = haar_su3(rng, lat4["n_links"])
    g = haar_su3(rng, lat4["N"])
    Ug = np.empty_like(U)
    for s_i, x in enumerate(lat4["sites"]):
        for d in range(12):
            ed = POS_ROOTS[d]
            y = ((x[0] + ed[0]) % 4, (x[1] + ed[1]) % 4, (x[2] + ed[2]) % 4, (x[3] + ed[3]) % 4)
            y_i = lat4["site_idx"][y]
            lid = s_i * 12 + d
            Ug[lid] = g[s_i] @ U[lid] @ np.conj(g[y_i].T)

    # 1. 4D APE gauge invariance
    U1, Ug1 = ape_smear_step_4d(U, lat4), ape_smear_step_4d(Ug, lat4)
    w1, w2 = measure_wilson_all(U1, lat4), measure_wilson_all(Ug1, lat4)
    err_4d = max(abs(w1[k] - w2[k]) for k in w1)
    assert err_4d < 1e-12, f"4D APE gauge err {err_4d}"

    # 2. 3D spatial-only APE gauge invariance across ALL A1+, T2+, E+ channels!
    a1, t1, e1 = measure_glueball_channels_all_axes(U, lat4, sp_levels=(2, 4))
    a2, t2, e2 = measure_glueball_channels_all_axes(Ug, lat4, sp_levels=(2, 4))
    err_3d = max(float(np.max(np.abs(a1 - a2))), float(np.max(np.abs(t1 - t2))), float(np.max(np.abs(e1 - e2))))
    assert err_3d < 1e-12, f"3D APE gauge err {err_3d}"

    # 3. Zero cross-slice leakage (bit-for-bit 0.0!)
    U_pert = U.copy()
    for s_i, x in enumerate(lat4["sites"]):
        if x[0] == 0:
            for d in range(12):
                U_pert[s_i * 12 + d] = haar_su3(rng, 1)[0]
    ap, tp, ep = measure_glueball_channels_all_axes(U_pert, lat4, sp_levels=(2, 4))
    leak = max(
        float(np.max(np.abs(a1[0, :, 1:] - ap[0, :, 1:]))),
        float(np.max(np.abs(t1[0, :, :, 1:] - tp[0, :, :, 1:]))),
        float(np.max(np.abs(e1[0, :, :, 1:] - ep[0, :, :, 1:]))),
    )
    assert leak == 0.0, f"Cross-slice leak {leak}"

    # 4. Positive-beta heatbath sign check
    U_hb = haar_su3(rng, lat4["n_links"])
    U_both = np.empty((2 * lat4["n_links"], 3, 3), dtype=np.complex128)
    U_both[:lat4["n_links"]] = U_hb
    U_both[lat4["n_links"]:] = np.conj(np.swapaxes(U_hb, 1, 2))
    for _ in range(12):
        cm_hb_sweep(rng, U_hb, U_both, lat4, 2.0, 1.0)
        cm_or_sweep(U_hb, U_both, lat4, 1.0)
    pk3, _ = measure_plaquettes(U_both, lat4)
    assert pk3 > 0.65, f"HB sign check failed: pk3={pk3}"
    return {"err_4d": err_4d, "err_3d": err_3d, "cross_slice_leak": leak, "hb_pk3_b2": pk3}


def solve_cosh_mass(ratio, L, t):
    if not (0.0 < ratio < 1e6):
        return float("nan")
    dt = t + 0.5 - L / 2.0
    if abs(dt) < 1e-12:
        return float("nan")
    # ratio = cosh(m * (t - L/2)) / cosh(m * (t + 1 - L/2))
    # For t < L/2 - 0.5, ratio > 1 for m > 0!
    if ratio <= 1.0:
        return float("nan")
    lo, hi = 1e-6, 10.0
    f = lambda m: math.cosh(m * (t - L / 2.0)) / math.cosh(m * (t + 1 - L / 2.0)) - ratio
    if f(lo) * f(hi) > 0:
        return float("nan")
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def jackknife_blocked(samples, fn, n_blocks=10):
    n = len(samples)
    bs = n // n_blocks
    full = fn(samples)
    vals = []
    for b in range(n_blocks):
        mask = np.ones(n, dtype=bool)
        mask[b * bs:(b + 1) * bs] = False
        vals.append(fn(samples[mask]))
    vals = np.array(vals, dtype=np.float64)
    good = np.isfinite(vals)
    if np.sum(good) < 2:
        return float(full), float("nan")
    v = vals[good]
    nb = len(v)
    mean_b = float(np.mean(v))
    err = math.sqrt((nb - 1.0) / nb * float(np.sum((v - mean_b) ** 2)))
    return float(full), err


def build_correlator_from_samples(arr, subtract_vev=False):
    """
    Compute time-folded correlator C_{ab}(dt) for dt=0..L//2.
    arr shape: (n_cfg, 4, n_pol, n_ops, L) if tensor, or (n_cfg, 4, n_ops, L) if scalar.
    """
    if arr.ndim == 4:
        # Insert pol axis of length 1
        arr = arr[:, :, None, :, :]
    n_cfg, n_ax, n_pol, n_ops, L = arr.shape
    if subtract_vev:
        vev = np.mean(arr, axis=(0, 1, 2, 4), keepdims=True)
        arr = arr - vev
    C = np.zeros((L // 2 + 1, n_ops, n_ops), dtype=np.float64)
    for dt in range(L // 2 + 1):
        shifted = np.roll(arr, -dt, axis=-1)
        # Contract over cfg, ax, pol, t
        mat = np.einsum("capot,capqt->oq", arr, shifted) / (n_cfg * n_ax * n_pol * L)
        C[dt] = 0.5 * (mat + mat.T)
    return C


def gevp_principal(C, t0=0, dt_eval=1, reg=1e-10):
    """Solve C(dt_eval) v = lam C(t0) v and return principal correlator lambda_0(dt) for dt=0..L//2."""
    C0 = 0.5 * (C[t0] + C[t0].T)
    w0, U0 = np.linalg.eigh(C0)
    keep = w0 > reg * max(1e-15, float(np.max(w0)))
    if not np.any(keep):
        return np.full(C.shape[0], np.nan)
    inv_sqrt = U0[:, keep] * (1.0 / np.sqrt(w0[keep]))[None, :]
    M1 = inv_sqrt.T @ C[dt_eval] @ inv_sqrt
    M1 = 0.5 * (M1 + M1.T)
    w1, U1 = np.linalg.eigh(M1)
    v_dom = inv_sqrt @ U1[:, -1]
    lam_t = np.array([float(v_dom @ C[dt] @ v_dom) for dt in range(C.shape[0])], dtype=np.float64)
    if lam_t[t0] > 0:
        lam_t = lam_t / lam_t[t0]
    return lam_t


def run_single_chain(cfg):
    tag = cfg["tag"]
    cache_path = ROOT / "artifacts" / "chains" / f"{tag}.json"
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    if cache_path.exists():
        print(f"[{tag}] Loading cached result from {cache_path}", flush=True)
        return json.loads(cache_path.read_text(encoding="utf-8"))

    t_start = time.time()
    L = cfg["L"]
    beta = cfg["beta"]
    w_k3 = cfg["w_k3"]
    n_therm = cfg["n_therm"]
    n_meas = cfg["n_meas"]
    stride = cfg["meas_stride"]
    measure_gb = cfg["measure_glueballs"]
    seed = cfg["seed"]

    lat = build_d4_torus(L)
    rng = np.random.default_rng(seed)
    U = haar_su3(rng, lat["n_links"])
    U_both = np.empty((2 * lat["n_links"], 3, 3), dtype=np.complex128)
    U_both[:lat["n_links"]] = U
    U_both[lat["n_links"]:] = np.conj(np.swapaxes(U, 1, 2))

    for _ in range(n_therm):
        cm_hb_sweep(rng, U, U_both, lat, beta, w_k3)
        cm_or_sweep(U, U_both, lat, w_k3)

    pk3_list, ppt_list = [], []
    w_samples = {lv: [] for lv in (0, 2)}
    A1_list, T2_list, E_list = [], [], []

    for step in range(n_meas):
        cm_hb_sweep(rng, U, U_both, lat, beta, w_k3)
        cm_or_sweep(U, U_both, lat, w_k3)
        if (step + 1) % stride == 0:
            pk3, ppt = measure_plaquettes(U_both, lat)
            pk3_list.append(pk3)
            ppt_list.append(ppt)
            w_samples[0].append(measure_wilson_all(U, lat))
            U_s2 = ape_smear_step_4d(ape_smear_step_4d(U, lat, 0.5), lat, 0.5)
            w_samples[2].append(measure_wilson_all(U_s2, lat))
            if measure_gb:
                a1, t2, ep = measure_glueball_channels_all_axes(U, lat, sp_levels=(2, 4, 6, 8), alpha_3d=0.5)
                A1_list.append(a1)
                T2_list.append(t2)
                E_list.append(ep)

    pk3_arr = np.array(pk3_list, dtype=np.float64)
    ppt_arr = np.array(ppt_list, dtype=np.float64)
    n_blocks = 10
    pk3_m, pk3_e = jackknife_blocked(pk3_arr, lambda x: float(np.mean(x)), n_blocks)
    ppt_m, ppt_e = jackknife_blocked(ppt_arr, lambda x: float(np.mean(x)), n_blocks)
    u0_m, u0_e = jackknife_blocked(pk3_arr, lambda x: float(np.mean(x) ** (1.0 / 3.0)), n_blocks)
    # 1-loop prediction for pure K3: <1 - P_K3> = 11/(24*beta), u_0 = (1 - 11/(24*beta))^{1/3}
    p1l = 1.0 - 11.0 / (24.0 * beta) if abs(w_k3 - 1.0) < 1e-9 else None
    u0_1l = (p1l ** (1.0 / 3.0)) if (p1l is not None and p1l > 0) else None

    creutz = {}
    for lv in (0, 2):
        keys = list(w_samples[lv][0].keys())
        mat = np.array([[s[k] for k in keys] for s in w_samples[lv]], dtype=np.float64)
        kmap = {k: i for i, k in enumerate(keys)}
        creutz[f"ape{lv}"] = {}
        for fam in ("orth", "60"):
            def chi22_fn(arr, fam=fam):
                w22 = float(np.mean(arr[:, kmap[f"{fam}_2x2"]]))
                w11 = float(np.mean(arr[:, kmap[f"{fam}_1x1"]]))
                w12 = float(np.mean(arr[:, kmap[f"{fam}_1x2"]]))
                if w22 <= 0 or w11 <= 0 or w12 <= 0:
                    return float("nan")
                return -math.log((w22 * w11) / (w12 * w12))
            cm, ce = jackknife_blocked(mat, chi22_fn, n_blocks)
            creutz[f"ape{lv}"][f"chi22_{fam}"] = {"mean": cm, "err": ce}
        # String tension a_t^2 sigma = chi_{22}^{orth} / 2
        def sig_fn(arr):
            w22 = float(np.mean(arr[:, kmap["orth_2x2"]]))
            w11 = float(np.mean(arr[:, kmap["orth_1x1"]]))
            w12 = float(np.mean(arr[:, kmap["orth_1x2"]]))
            if w22 <= 0 or w11 <= 0 or w12 <= 0:
                return float("nan")
            return -0.5 * math.log((w22 * w11) / (w12 * w12))
        sm, se = jackknife_blocked(mat, sig_fn, n_blocks)
        creutz[f"ape{lv}"]["at2_sigma"] = {"mean": sm, "err": se}

    gb_out = None
    if measure_gb:
        A1_arr = np.array(A1_list, dtype=np.float64)
        T2_arr = np.array(T2_list, dtype=np.float64)
        E_arr = np.array(E_list, dtype=np.float64)
        gb_out = {}
        for ch_name, arr, sub_vev in [("0pp_A1p", A1_arr, True), ("2pp_T2p", T2_arr, False), ("2pp_Ep", E_arr, False)]:
            # Compute principal correlator lambda_0(dt) for dt=0..4 and effective masses m(0->1), m(1->2)
            lam_t = []
            for dt in range(L // 2 + 1):
                lm, le = jackknife_blocked(
                    arr,
                    lambda x, dt=dt, sv=sub_vev: float(gevp_principal(build_correlator_from_samples(x, sv), 0, 1)[dt]),
                    n_blocks,
                )
                lam_t.append({"dt": dt, "mean": lm, "err": le})
            meff = {}
            for t_i in (0, 1, 2):
                mm, me = jackknife_blocked(
                    arr,
                    lambda x, t_i=t_i, sv=sub_vev: solve_cosh_mass(
                        float(gevp_principal(build_correlator_from_samples(x, sv), 0, 1)[t_i]
                              / max(1e-15, gevp_principal(build_correlator_from_samples(x, sv), 0, 1)[t_i + 1])),
                        L, t_i
                    ),
                    n_blocks,
                )
                meff[f"t{t_i}_t{t_i+1}"] = {"mean": mm, "err": me}
            gb_out[ch_name] = {"lambda_t": lam_t, "meff_cosh": meff}

        # Direct Schur zero cross-channel mixing diagnostic <O_{T2+, p}(t) O_{E+, q}(0)> normalized!
        # Use smearing level 2 (slot 0: tri_T2 vs sq_E)
        t2_s0 = T2_arr[:, :, :, 0, :]  # (n_cfg, 4, 3, L)
        e_s0 = E_arr[:, :, :, 0, :]    # (n_cfg, 4, 2, L)
        def schur_norm_fn(idxs):
            t2s = t2_s0[idxs]
            es = e_s0[idxs]
            c_t2_0 = float(np.mean(t2s * t2s))
            c_e_0 = float(np.mean(es * es))
            # Cross-correlator at dt=0 averaged over all 6 (p, q) pairs
            cross_0 = np.einsum("capt,caqt->pq", t2s, es) / (len(idxs) * 4 * L)
            rms = float(np.sqrt(np.mean(cross_0 ** 2)))
            mean_signed = float(np.mean(cross_0))
            denom = math.sqrt(max(1e-30, c_t2_0 * c_e_0))
            return mean_signed / denom, rms / denom

        idx_all = np.arange(len(A1_list))
        sm_cross, se_cross = jackknife_blocked(idx_all, lambda ii: schur_norm_fn(ii)[0], n_blocks)
        _, rms_cross = schur_norm_fn(idx_all)
        gb_out["schur_T2p_Ep_cross_dt0"] = {
            "signed_norm_mean": sm_cross,
            "signed_norm_err": se_cross,
            "rms_norm_6pairs": rms_cross,
        }

        # Exact jackknife ratios: m(2++ T2+) / m(2++ E+), m(2++ T2+) / m(0++), m(2++ E+) / m(0++), m / sqrt(sigma)
        # Pack indices so all observables share the exact same jackknife blocks!
        w_ape2 = np.array(
            [[s["orth_2x2"], s["orth_1x1"], s["orth_1x2"]] for s in w_samples[2]],
            dtype=np.float64,
        )
        def extract_all_masses(ii):
            m_a1 = solve_cosh_mass(
                float(gevp_principal(build_correlator_from_samples(A1_arr[ii], True), 0, 1)[0]
                      / max(1e-15, gevp_principal(build_correlator_from_samples(A1_arr[ii], True), 0, 1)[1])),
                L, 0,
            )
            m_t2 = solve_cosh_mass(
                float(gevp_principal(build_correlator_from_samples(T2_arr[ii], False), 0, 1)[0]
                      / max(1e-15, gevp_principal(build_correlator_from_samples(T2_arr[ii], False), 0, 1)[1])),
                L, 0,
            )
            m_ep = solve_cosh_mass(
                float(gevp_principal(build_correlator_from_samples(E_arr[ii], False), 0, 1)[0]
                      / max(1e-15, gevp_principal(build_correlator_from_samples(E_arr[ii], False), 0, 1)[1])),
                L, 0,
            )
            w22 = float(np.mean(w_ape2[ii, 0]))
            w11 = float(np.mean(w_ape2[ii, 1]))
            w12 = float(np.mean(w_ape2[ii, 2]))
            sig = -0.5 * math.log((w22 * w11) / (w12 * w12)) if (w22 > 0 and w11 > 0 and w12 > 0) else float("nan")
            return m_a1, m_t2, m_ep, math.sqrt(sig) if sig > 0 else float("nan")

        ratios = {}
        for rname, fn in [
            ("mT2_over_mE", lambda ii: extract_all_masses(ii)[1] / extract_all_masses(ii)[2]),
            ("mT2_over_m0pp", lambda ii: extract_all_masses(ii)[1] / extract_all_masses(ii)[0]),
            ("mE_over_m0pp", lambda ii: extract_all_masses(ii)[2] / extract_all_masses(ii)[0]),
            ("m0pp_over_sqrt_sigma", lambda ii: extract_all_masses(ii)[0] / extract_all_masses(ii)[3]),
            ("mT2_over_sqrt_sigma", lambda ii: extract_all_masses(ii)[1] / extract_all_masses(ii)[3]),
            ("mE_over_sqrt_sigma", lambda ii: extract_all_masses(ii)[2] / extract_all_masses(ii)[3]),
        ]:
            rm, re = jackknife_blocked(idx_all, fn, n_blocks)
            ratios[rname] = {"mean": rm, "err": re}
        gb_out["ratios_t0_t1"] = ratios

    res = {
        "tag": tag,
        "L": L,
        "beta": beta,
        "w_k3": w_k3,
        "n_configs": len(pk3_list),
        "pk3": {"mean": pk3_m, "err": pk3_e, "one_loop_pred": p1l},
        "ppt": {"mean": ppt_m, "err": ppt_e},
        "u0_tadpole": {"mean": u0_m, "err": u0_e, "one_loop_pred": u0_1l},
        "creutz": creutz,
        "glueballs": gb_out,
        "elapsed_s": round(time.time() - t_start, 2),
    }
    cache_path.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(f"[{tag}] DONE in {res['elapsed_s']}s | P_K3={pk3_m:.5f}+-{pk3_e:.5f} | u0={u0_m:.5f}", flush=True)
    return res


def main():
    t0 = time.time()
    pre = verify_preflight()
    print(f"PREFLIGHT PASS: 4D_err={pre['err_4d']:.2e}, 3D_err={pre['err_3d']:.2e}, leak={pre['cross_slice_leak']:.1e}, hb_pk3={pre['hb_pk3_b2']:.4f}", flush=True)

    chains = [
        # 5 confining glueball chains (0++ A1+, 2++ T2+, 2++ E+, Schur cross-check)
        {"tag": "pureK3_b1p20", "L": 8, "beta": 1.20, "w_k3": 1.0,       "n_therm": 160, "n_meas": 200, "meas_stride": 4, "measure_glueballs": True,  "seed": 14001},
        {"tag": "pureK3_b1p24", "L": 8, "beta": 1.24, "w_k3": 1.0,       "n_therm": 160, "n_meas": 200, "meas_stride": 4, "measure_glueballs": True,  "seed": 14002},
        {"tag": "magic_b1p20",  "L": 8, "beta": 1.20, "w_k3": 2.0 / 3.0, "n_therm": 160, "n_meas": 200, "meas_stride": 4, "measure_glueballs": True,  "seed": 14003},
        {"tag": "magic_b1p25",  "L": 8, "beta": 1.25, "w_k3": 2.0 / 3.0, "n_therm": 160, "n_meas": 200, "meas_stride": 4, "measure_glueballs": True,  "seed": 14004},
        {"tag": "magic_b1p30",  "L": 8, "beta": 1.30, "w_k3": 2.0 / 3.0, "n_therm": 160, "n_meas": 200, "meas_stride": 4, "measure_glueballs": True,  "seed": 14005},
        # 3 weak-to-intermediate tadpole scaling chains (pure K3: exact 1-loop test)
        {"tag": "pureK3_b1p80", "L": 8, "beta": 1.80, "w_k3": 1.0,       "n_therm": 100, "n_meas": 120, "meas_stride": 3, "measure_glueballs": False, "seed": 14006},
        {"tag": "pureK3_b3p00", "L": 8, "beta": 3.00, "w_k3": 1.0,       "n_therm": 100, "n_meas": 120, "meas_stride": 3, "measure_glueballs": False, "seed": 14007},
        {"tag": "pureK3_b5p00", "L": 8, "beta": 5.00, "w_k3": 1.0,       "n_therm": 100, "n_meas": 120, "meas_stride": 3, "measure_glueballs": False, "seed": 14008},
    ]

    n_workers = min(8, len(chains))
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        results = list(ex.map(run_single_chain, chains))

    out = {
        "record_id": "ARR-2026-2VBGTMYR9T8PPBB5",
        "preflight": pre,
        "chains": {r["tag"]: r for r in results},
        "total_elapsed_s": round(time.time() - t0, 2),
    }
    out_path = ROOT / "artifacts" / "cycle14_qmc_results.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"ALL 8 CYCLE #14 QMC CHAINS COMPLETE in {out['total_elapsed_s']}s!", flush=True)


if __name__ == "__main__":
    main()
