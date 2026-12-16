"""Simulated scattering of a model (no fitting, no experimental data).

Nanocrystal (the model in the window): Debye scattering equation
    I(Q) = sum_i sum_j f_i f_j sin(Q r_ij) / (Q r_ij) * exp(-Q^2 U)   (i != j)
         + sum_i f_i^2
computed from histograms of the pair distances for each pair of elements
(bin 0.01 A), so the Q part costs the same for any number of atoms.

  S(Q) = 1 + (I(Q)/N - <f^2>) / <f>^2          (Faber-Ziman)
  F(Q) = Q [S(Q) - 1]
  G(r) = (2/pi) integral_{Qmin}^{Qmax} F(Q) sin(Qr) dQ, times exp(-(Qdamp r)^2 / 2)

Leaving out Q < Qmin removes the small-angle scattering of the particle, as in a
measurement, so G(r) has the usual -4 pi rho r baseline at short r.

Bulk crystal: Bragg peaks |F_hkl|^2 / Q^2 from the CIF, broadened by the
instrument and (optionally) the Scherrer size, on the same Q scale as the
Debye result, so the two can be compared.
"""
from __future__ import annotations

import math

import numpy as np

from .scatdata import NEUTRON, XRAY

DR = 0.005                   # histogram bin (A); each bin keeps the mean distance of its pairs
SOURCES = [("Cu Kα (lab), 1.5406 Å", 1.5406), ("Mo Kα (lab), 0.7107 Å", 0.7107),
           ("Ag Kα (lab), 0.5594 Å", 0.5594), ("Synchrotron 58.6 keV, 0.2116 Å", 0.2116),
           ("Synchrotron 87 keV, 0.1425 Å", 0.1425), ("Synchrotron 100 keV, 0.1240 Å", 0.1240),
           ("Custom", None)]
KEV_A = 12.398420           # E (keV) * lambda (A)


class Cancelled(Exception):
    pass


def form_factor(el, Q, kind="xray"):
    Q = np.asarray(Q, float)
    if kind == "neutron":
        b = NEUTRON.get(el)
        if b is None:
            raise ValueError("No neutron scattering length for %s." % el)
        return np.full_like(Q, float(b))
    c = XRAY.get(el)
    if c is None:
        raise ValueError("No X-ray form factor for %s." % el)
    s2 = (Q / (4 * math.pi)) ** 2
    a, cc, b = c[:5], c[5], c[6:]
    return cc + sum(a[k] * np.exp(-b[k] * s2) for k in range(5))


class PairData:
    """Pair-distance histograms of a model, per pair of elements."""

    def __init__(self, els, xyz, progress=None, cancelled=None):
        els = list(els)
        xyz = np.asarray(xyz, np.float64)
        self.species = list(dict.fromkeys(els))
        ns = len(self.species)
        code = np.array([self.species.index(e) for e in els], np.int64)
        self.counts = np.bincount(code, minlength=ns)
        self.n = len(els)
        self.pairs = [(a, b) for a in range(ns) for b in range(a, ns)]
        P = np.zeros((ns, ns), np.int64)
        for k, (a, b) in enumerate(self.pairs):
            P[a, b] = P[b, a] = k
        ctr = xyz.mean(0) if len(xyz) else np.zeros(3)
        rmax = 2 * float(np.linalg.norm(xyz - ctr, axis=1).max()) + 2 * DR if len(xyz) > 1 else 1.0
        nb = int(rmax / DR) + 2
        hist = np.zeros(len(self.pairs) * nb, np.int64)
        dsum = np.zeros(len(self.pairs) * nb, np.float64)
        x32 = xyz.astype(np.float32)
        sq = (x32 ** 2).sum(1)
        n = self.n
        i0 = 0
        target = 3_000_000
        while i0 < n:
            if cancelled and cancelled():
                raise Cancelled()
            rows = max(1, min(n - i0, target // max(1, n - i0)))
            i1 = i0 + rows
            A = x32[i0:i1]
            Bm = x32[i0:]
            d2 = sq[i0:i1, None] + sq[None, i0:] - 2.0 * (A @ Bm.T)
            np.maximum(d2, 0, out=d2)
            jj = np.arange(i0, n)[None, :]
            ii = np.arange(i0, i1)[:, None]
            m = jj > ii
            d = np.sqrt(d2[m])
            pc = P[code[i0:i1][:, None], code[None, i0:]][m]
            idx = pc * nb + np.minimum((d / DR).astype(np.int64), nb - 1)
            hist += np.bincount(idx, minlength=hist.size)
            dsum += np.bincount(idx, weights=d.astype(np.float64), minlength=hist.size)
            i0 = i1
            if progress:
                progress(1 - ((n - i0) / n) ** 2)
        hist = hist.reshape(len(self.pairs), nb)
        dsum = dsum.reshape(len(self.pairs), nb)
        self.r, self.h = [], []                  # per pair: mean distance and count of each filled bin
        for k in range(len(self.pairs)):
            used = np.nonzero(hist[k])[0]
            self.h.append(hist[k, used].astype(np.float64))
            self.r.append(dsum[k, used] / hist[k, used])
        self.longest = max((float(r.max()) for r in self.r if r.size), default=0.0)

    def pair_label(self, k):
        a, b = self.pairs[k]
        return "%s–%s" % (self.species[a], self.species[b])


def debye(pd, Q, kind="xray", uiso=0.005, partial=False):
    """Returns dict with I (per atom), S, F, <f>, <f^2>, and the partial F_ab if asked."""
    Q = np.asarray(Q, float)
    ns = len(pd.species)
    c = pd.counts / pd.n
    f = np.array([form_factor(e, Q, kind) for e in pd.species])            # (ns, nQ)
    favg = (c[:, None] * f).sum(0)
    f2avg = (c[:, None] * f ** 2).sum(0)
    cross = np.zeros((len(pd.pairs), len(Q)))
    chunk = max(200, 4_000_000 // max(1, len(Q)))
    for k in range(len(pd.pairs)):
        rk, hk = pd.r[k], pd.h[k]
        for s in range(0, rk.size, chunk):
            x = np.outer(Q, rk[s:s + chunk])
            with np.errstate(invalid="ignore", divide="ignore"):
                sinc = np.where(x > 1e-12, np.sin(x) / np.where(x > 1e-12, x, 1.0), 1.0)
            cross[k] += sinc @ hk[s:s + chunk]
    dw = np.exp(-Q ** 2 * uiso)                    # exp(-Q^2 (U_i + U_j) / 2) with U_i = U_j = uiso
    terms = np.array([2 * f[a] * f[b] * cross[k] for k, (a, b) in enumerate(pd.pairs)]) * dw / pd.n
    I = f2avg + terms.sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        S = 1 + (I - f2avg) / favg ** 2
        out = {"Q": Q, "I": I, "S": S, "F": Q * (S - 1), "favg": favg, "f2avg": f2avg}
        if partial:
            out["F_partial"] = Q * terms / favg ** 2
            out["S_partial"] = terms / favg ** 2
            out["labels"] = [pd.pair_label(k) for k in range(len(pd.pairs))]
    del ns
    return out


def fourier(Q, F, r, qmin, qmax, qdamp=0.0, lorch=False):
    """G(r) = 2/pi int F(Q) sin(Qr) dQ over [qmin, qmax]."""
    m = (Q >= qmin) & (Q <= qmax)
    q, fq = Q[m], np.atleast_2d(F)[:, m]
    if q.size < 2:
        return np.zeros((fq.shape[0], len(r)))
    if lorch:
        x = math.pi * q / qmax
        fq = fq * np.where(x > 0, np.sin(x) / np.where(x > 0, x, 1), 1.0)
    w = np.gradient(q)
    G = (2 / math.pi) * (fq * w) @ np.sin(np.outer(q, r))
    if qdamp > 0:
        G = G * np.exp(-0.5 * (qdamp * r) ** 2)
    return G


def q_from_tth(tth_deg, lam):
    return 4 * math.pi * np.sin(np.radians(np.asarray(tth_deg)) / 2) / lam


def tth_from_q(Q, lam):
    s = np.asarray(Q) * lam / (4 * math.pi)
    return np.degrees(2 * np.arcsin(np.clip(s, -1, 1)))


def polarization(tth_deg):
    """Unpolarised (laboratory) beam."""
    return (1 + np.cos(np.radians(tth_deg)) ** 2) / 2


# ------------------------------------------------------------------ bulk crystal (Bragg)
def bragg_peaks(struct, qmax, kind="xray", uiso=0.005):
    """[(Q, intensity |F|^2 summed over equivalent reflections, (h, k, l) of one of them)]."""
    L = struct.lattice
    B = 2 * math.pi * np.linalg.inv(L).T            # rows: reciprocal vectors a*, b*, c*
    hmax = [int(math.ceil(qmax / np.linalg.norm(B[i]) * 1.0)) + 1 for i in range(3)]
    hs = np.array(np.meshgrid(*[np.arange(-m, m + 1) for m in hmax], indexing="ij")).reshape(3, -1).T
    hs = hs[np.any(hs != 0, axis=1)]
    G = hs @ B
    Q = np.linalg.norm(G, axis=1)
    keep = Q <= qmax
    hs, Q = hs[keep], Q[keep]
    if not len(Q):
        return []
    frac = struct.frac
    phase = np.exp(2j * math.pi * (hs @ frac.T))                            # (nref, natoms)
    species = list(dict.fromkeys(struct.els))
    fmat = np.array([form_factor(e, Q, kind) for e in species])            # (ns, nref)
    idx = np.array([species.index(e) for e in struct.els])
    Fh = (phase * fmat[idx].T).sum(1) * np.exp(-0.5 * uiso * Q ** 2)
    I = np.abs(Fh) ** 2
    order = np.argsort(Q)
    Q, I, hs = Q[order], I[order], hs[order]
    peaks = []
    k = 0
    while k < len(Q):
        j = k
        while j + 1 < len(Q) and Q[j + 1] - Q[k] < 1e-6 * max(1, Q[k]):
            j += 1
        tot = float(I[k:j + 1].sum())
        if tot > 1e-6 * max(1.0, float(I.max())):
            grp = hs[k:j + 1]
            best = max(grp.tolist(), key=lambda h: (min(h) >= 0, h[0] >= h[1], h[1] >= h[2], h[0], h[1], h[2]))
            peaks.append((float(Q[k]), tot, tuple(int(v) for v in best), j - k + 1))
        k = j + 1
    return peaks


def bragg_pattern(peaks, Q, lam, fwhm_tth=0.1, size_nm=0.0, natoms_cell=1, volume=1.0):
    """Powder intensity on the Q grid (per atom, same scale as Debye I(Q) - <f^2>)."""
    Q = np.asarray(Q, float)
    out = np.zeros_like(Q)
    for q0, inten, _hkl, _m in peaks:
        th = math.asin(min(1.0, q0 * lam / (4 * math.pi)))
        w_inst = (4 * math.pi / lam) * math.cos(th) * math.radians(fwhm_tth) / 2   # FWHM in Q
        w_size = 2 * math.pi * 0.94 / (size_nm * 10) if size_nm > 0 else 0.0
        w = math.hypot(w_inst, w_size) or 0.01
        sig = w / 2.3548
        area = inten / q0 ** 2
        sel = np.abs(Q - q0) < 6 * sig
        out[sel] += area * np.exp(-0.5 * ((Q[sel] - q0) / sig) ** 2) / (sig * math.sqrt(2 * math.pi))
    return out * (2 * math.pi ** 2) / (natoms_cell * volume)


# ------------------------------------------------------------------ 2D detector image
def detector_image(Qgrid, Iq, lam, distance_mm, size_mm, npix=600, polarized=True, beamstop_mm=4.0):
    """Flat detector normal to the beam, beam in the middle. Returns (image, extent info)."""
    half = size_mm / 2
    x = (np.arange(npix) + 0.5) / npix * size_mm - half
    X, Y = np.meshgrid(x, x)
    R = np.hypot(X, Y)
    tth = np.degrees(np.arctan2(R, distance_mm))
    Qp = q_from_tth(tth, lam)
    img = np.interp(Qp, Qgrid, Iq, left=np.nan, right=np.nan)
    img = img * np.cos(np.radians(tth)) ** 3                   # solid angle of a flat pixel
    if polarized:
        img = img * polarization(tth)
    img[R < beamstop_mm] = np.nan
    qmax_edge = float(q_from_tth(math.degrees(math.atan2(half, distance_mm)), lam))
    qmax_corner = float(q_from_tth(math.degrees(math.atan2(half * math.sqrt(2), distance_mm)), lam))
    return img, qmax_edge, qmax_corner


# ------------------------------------------------------------------ projection (HAADF-like)
def projection_image(els, xyz, R, resolution=1.0, pixel=0.15, power=1.7, pad=4.0):
    """Atoms projected along the viewing direction, each a Gaussian of weight Z^power
    (incoherent, HAADF-STEM-like contrast). R: 3x3 view matrix (rows = screen x, y, depth)."""
    from .elements import ELEMENTS
    p = np.asarray(xyz) @ np.asarray(R).T
    x, y = p[:, 0], p[:, 1]
    lo = np.array([x.min(), y.min()]) - pad
    hi = np.array([x.max(), y.max()]) + pad
    nx = int((hi[0] - lo[0]) / pixel) + 1
    ny = int((hi[1] - lo[1]) / pixel) + 1
    scale = 1.0
    if nx * ny > 1600 * 1600:
        scale = math.sqrt(nx * ny / (1600 * 1600))
        pixel *= scale
        nx = int((hi[0] - lo[0]) / pixel) + 1
        ny = int((hi[1] - lo[1]) / pixel) + 1
    w = np.array([ELEMENTS.get(e, (30,))[0] ** power for e in els], float)
    img = np.zeros((ny, nx))
    ix = np.clip(((x - lo[0]) / pixel).astype(int), 0, nx - 1)
    iy = np.clip(((hi[1] - y) / pixel).astype(int), 0, ny - 1)
    np.add.at(img, (iy, ix), w)
    sig = resolution / 2.3548 / pixel
    if sig > 0.3:
        k = int(4 * sig) + 1
        t = np.arange(-k, k + 1)
        g = np.exp(-0.5 * (t / sig) ** 2)
        g /= g.sum()
        img = np.apply_along_axis(lambda v: np.convolve(v, g, mode="same"), 1, img)
        img = np.apply_along_axis(lambda v: np.convolve(v, g, mode="same"), 0, img)
    return img, pixel
