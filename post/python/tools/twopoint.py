"""Two-point velocity correlations R_ij(dx, dy, dz) from the snapshots of a run.

    R_ij(dx, dy, dz) = < u_i(x, y, z) u_j(x + dx, y + dy, z + dz) >

with u the velocity fluctuation (the snapshot minus its box mean, the (0,0,0)
mode, as in the run-time statistics and in ``postpro``), averaged over x, y, z
(the flow is homogeneous in all three, in the shear-periodic sense) and over
snapshots.  Axes as in the solver: x streamwise, y the shear direction, z
spanwise; (u, v, w) = (i, j) = (0, 1, 2).  R_ij(dx, dy, dz) = R_ji(-dx, -dy, -dz).
R_ij(0) is the Reynolds stress <u_i u_j>, so R_ii(0) summed is q2 = <u_i u_i>
(twice the energy).

Two steps.  The first is heavy and runs where the snapshots are (a small
cluster job); the second is cheap and runs anywhere with numpy.

1. compute: the lagged cross-spectra of every column (kx, kz),

       c_m(k)_ij = < conj(u_i(k, y)) u_j(k, y + m dy) >_y ,

   with the rows above the box edge taken from the shear-periodic image
   (u_j(k, y + Ly) = u_j(k, y) exp(-i (kx sx + kz sz)), the solver's ghost-row
   phase, sx = S t Ly mod Lx, sz = gamma_y Ly mod Lz), so that every row is
   used for every lag.  The snapshot is read from disk column by column
   (memory map): nothing larger than a few columns is ever in memory.  Only
   the sums that the cuts and maps need are kept (over kz, over kx, over both,
   and the full (kx, kz) plane at a few chosen lags) and written to one
   ``.npz``, per snapshot.

2. ``--export``: the real-space correlations from the ``.npz``, by an exact
   inverse transform (R is band-limited: zero padding is exact trigonometric
   interpolation, not an approximation).  One-dimensional cuts along x, y, z
   (CSV, with the standard error over the snapshots), the (dx, dy), (dy, dz)
   and (dx, dz) maps (``maps.npz``), optionally figures.  With ``--frame shear``
   the components and the cuts are rotated into the frame of the mean shear
   (u_par along (S, S2), u_perp; theta = atan2(S2, S)).

Usage (from the repository root; ``post`` is a package there)::

    # on the cluster: all snapshots from t = 100 on, 8 threads
    python3 -m post.python twopoint <run dir> --t-min 100 --workers 8 -o twopoint.npz

    # anywhere (numpy; matplotlib only for --plot), no deck needed:
    python3 -m post.python twopoint --export twopoint.npz --outdir out --plot
    python3 -m post.python twopoint --export twopoint.npz --outdir out --frame both

Notes.  (1) The correlation is a function of the separation on the periodic
lattice: along x it repeats with Lx, along z with Lz, and a separation dy of
more than Ly/2 is the one of the image (dy - Ly) with a shifted (dx, dz); the
lags run to Ly/2 by default and the negative ones follow from the symmetry.
(2) The standard errors assume independent snapshots (the cuts of snapshots
about 100 time units apart are).  (3) The y points must be uniform (the
solver's ``ystretch = 0``).  (4) Pressure is not used.  (5) ``--remove-plane-mean``
also removes the plane-averaged profiles u00(y), w00(y) (the whole (0,0)
column) instead of the box mean alone; the default is the run-time statistics'
definition, so that R_ij(0) is their <u_i u_j>.
"""

from __future__ import annotations

import argparse
import json
import sys
import time as _time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..io import read_header

COMP = "uvw"
PAIR_NAMES = [f"{a}{b}" for a in COMP for b in COMP]       # uu uv uw vu vv vw wu wv ww


# =============================================================================
# the snapshot, read column by column
# =============================================================================

@dataclass
class Geometry:
    """Everything the transforms need to know about one snapshot."""

    nx: int
    ny: int
    nz: int
    alpha0: float
    beta0: float
    ly: float
    shift_x: float      # streamwise displacement of the upper image, reduced to [0, lx)
    shift_z: float      # spanwise displacement of the upper image, reduced to [0, lz)

    @property
    def nz2(self) -> int:
        return 2 * self.nz + 1

    @property
    def lx(self) -> float:
        return 2.0 * np.pi / self.alpha0

    @property
    def lz(self) -> float:
        return 2.0 * np.pi / self.beta0


def geometry_of(header, ly: float) -> Geometry:
    """The geometry of a snapshot from its header and the deck's ``ly``.

    The displacements of the upper image are the solver's ``shear_shifts``:
    ``modulo(S t ly, lx)`` and ``modulo(int S2 dt ly, lz)``, with ``S t`` and
    ``int S2 dt`` the header's ``gamma_x`` and ``gamma_y``.
    """
    lx = 2.0 * np.pi / header.alpha0
    lz = 2.0 * np.pi / header.beta0
    return Geometry(
        nx=header.nx, ny=header.ny_hst, nz=header.nz_hst,
        alpha0=header.alpha0, beta0=header.beta0, ly=float(ly),
        shift_x=float(np.mod(header.gamma_x * ly, lx)),
        shift_z=float(np.mod(header.gamma_y * ly, lz)),
    )


class Snapshot:
    """A velocity snapshot on disk, read column by column through a memory map."""

    def __init__(self, path):
        self.path = Path(path)
        self.header, off = read_header(self.path)
        h = self.header
        self.nx, self.ny, self.nz = h.nx, h.ny_hst, h.nz_hst
        self.nz2 = 2 * self.nz + 1
        self.nrows = h.nz + 3                       # the CPL rows: ny + 4 with the ghost rows
        shape = (self.nx + 1, self.nz2, self.nrows, 3)
        need = off + 16 * int(np.prod(shape))
        have = self.path.stat().st_size
        if have != need:
            raise ValueError(f"{self.path}: {have} bytes, but the header (nx={self.nx}, ny={self.ny}, "
                             f"nz={self.nz}) needs {need}")
        self.raw = np.memmap(self.path, dtype=np.complex128, mode="r", offset=off, shape=shape)

    def columns(self, ix0: int, ix1: int) -> np.ndarray:
        """The columns ix0..ix1-1 (all iz) as ``(ncol, ny, 3)``, components (u, v, w).

        ``ncol = (ix1 - ix0) * (2 nz + 1)``, the column index running over iz fastest;
        the file's CPL order (u, w, v) is resolved, the ghost rows dropped.
        """
        blk = self.raw[ix0:ix1, :, 2:2 + self.ny, :]
        out = np.empty((ix1 - ix0, self.nz2, self.ny, 3), dtype=np.complex128)
        out[..., 0] = blk[..., 0]
        out[..., 1] = blk[..., 2]        # CPL w is the vertical velocity v
        out[..., 2] = blk[..., 1]        # CPL v is the spanwise velocity w
        return out.reshape((ix1 - ix0) * self.nz2, self.ny, 3)


# =============================================================================
# the heavy part: lagged cross-spectra, reduced
# =============================================================================

def lagged_cross_spectra(A: np.ndarray, phase: np.ndarray, lags) -> np.ndarray:
    """``c[l, k, i, j] = (1/ny) sum_y conj(A[k, y, i]) A_ext[k, y + lags[l], j]``.

    ``A`` is ``(ncol, ny, 3)``; ``A_ext`` continues the rows past the box edge
    with the shear-periodic image, ``A_ext[k, ny + r] = A[k, r] phase[k]``.  All
    ``ny`` rows contribute to every lag (0 <= lag < ny).
    """
    ncol, ny, _ = A.shape
    lags = np.asarray(lags, dtype=int)
    M = int(lags.max())
    if lags.min() < 0 or M >= ny:
        raise ValueError(f"lags must satisfy 0 <= lag < ny = {ny}")
    G = np.empty((ncol, ny + M, 3), dtype=np.complex128)
    G[:, :ny] = A
    G[:, ny:] = A[:, :M] * phase[:, None, None]
    Ah = np.ascontiguousarray(A.conj().transpose(0, 2, 1))          # (k, 3, y)
    out = np.empty((len(lags), ncol, 3, 3), dtype=np.complex128)
    for l, m in enumerate(lags):
        np.matmul(Ah, G[:, m:m + ny, :], out=out[l])
    out /= ny
    return out


def _mode_weights(ix: np.ndarray) -> np.ndarray:
    """1 on the ix = 0 plane, 2 elsewhere (the conjugate modes are stored once)."""
    return np.where(ix == 0, 1.0, 2.0)


def _process_chunk(snap: Snapshot, geom: Geometry, ix0: int, ix1: int, lags, keep_pos, plane_mean: bool):
    nz, nz2, ny = geom.nz, geom.nz2, geom.ny
    A = snap.columns(ix0, ix1)
    if ix0 == 0:
        c0 = nz                                                    # the column (ix = 0, iz = 0)
        if plane_mean:
            A[c0] = 0.0
        else:
            A[c0] -= A[c0].mean(axis=0)                            # the box mean: its y average
    ix = np.arange(ix0, ix1)
    iz = np.arange(nz2) - nz
    phase = np.exp(-1j * (geom.alpha0 * geom.shift_x * ix[:, None]
                          + geom.beta0 * geom.shift_z * iz[None, :])).reshape(-1)
    w = _mode_weights(ix)
    wcol = np.repeat(w, nz2)
    # does the shear-periodic image continue the last row smoothly?  (a check of ly and of the phase)
    d_wrap = A[:, ny - 1, :] - phase[:, None] * A[:, 0, :]
    wrap = float(np.sum(wcol[:, None] * np.abs(d_wrap) ** 2))
    d_int = A[:, 1:, :] - A[:, :-1, :]
    interior = float(np.sum(wcol[:, None, None] * np.abs(d_int) ** 2)) / (ny - 1)

    c = lagged_cross_spectra(A, phase, lags).reshape(len(lags), ix1 - ix0, nz2, 3, 3)
    Sx = c.sum(axis=2)                                             # over kz
    Sz = np.tensordot(w, c, axes=(0, 1))                           # over kx (weighted): (nlag, nz2, 3, 3)
    Phi = c[keep_pos] if len(keep_pos) else None
    return ix0, ix1, Sx, Sz, Phi, wrap, interior


def correlate_snapshot(snap: Snapshot, geom: Geometry, lags, keep, plane_mean=False,
                       workers=1, chunk_cols=2048):
    """The reduced lagged cross-spectra of one snapshot.

    Returns a dict: ``Sx`` (nlag, nx+1, 3, 3) the sum over kz, ``Sz`` (nlag, 2nz+1, 3, 3) the
    sum over kx with the mode weights, ``Phi`` (nkeep, nx+1, 2nz+1, 3, 3) the full plane at the
    lags ``keep`` (None if there are none), and ``wrap`` the continuity ratio of the periodic image.
    """
    lags = np.asarray(lags, dtype=int)
    keep_pos = np.array([int(np.where(lags == k)[0][0]) for k in keep], dtype=int)
    nxc = max(1, chunk_cols // geom.nz2)
    ranges = [(i, min(i + nxc, geom.nx + 1)) for i in range(0, geom.nx + 1, nxc)]
    Sx = np.zeros((len(lags), geom.nx + 1, 3, 3), dtype=np.complex128)
    Sz = np.zeros((len(lags), geom.nz2, 3, 3), dtype=np.complex128)
    Phi = (np.zeros((len(keep_pos), geom.nx + 1, geom.nz2, 3, 3), dtype=np.complex128)
           if len(keep_pos) else None)
    wrap = interior = 0.0

    def job(r):
        return _process_chunk(snap, geom, r[0], r[1], lags, keep_pos, plane_mean)

    if workers > 1 and len(ranges) > 1:
        with ThreadPoolExecutor(max_workers=workers) as ex:
            results = ex.map(job, ranges)
            results = list(results)
    else:
        results = [job(r) for r in ranges]
    for ix0, ix1, sx, sz, phi, wr, it in results:
        Sx[:, ix0:ix1] = sx
        Sz += sz
        if phi is not None:
            Phi[:, ix0:ix1] = phi
        wrap += wr
        interior += it
    return {"Sx": Sx, "Sz": Sz, "Phi": Phi, "wrap": wrap / interior if interior > 0 else float("nan")}


# =============================================================================
# the real-space correlations from the reduced spectra
# =============================================================================

def _next_fast(n: int) -> int:
    """Smallest number >= n of the form 2^a 3^b 5^c (a fast FFT length)."""
    n = int(n)
    while True:
        m = n
        for p in (2, 3, 5):
            while m % p == 0:
                m //= p
        if m == 1:
            return n
        n += 1


def default_points(nmodes_one_sided: int, oversample: float) -> int:
    """Points of the output grid along an axis with ``n`` modes on each side: 2n+1 times ``oversample``."""
    return _next_fast(int(np.ceil(oversample * (2 * nmodes_one_sided + 1))))


def _synth_half(S: np.ndarray, nout: int, axis: int) -> np.ndarray:
    """``sum_ix w_ix S[ix] exp(2 pi i ix j / nout)`` over the half spectrum ix = 0..nx (not yet real)."""
    S = np.moveaxis(S, axis, -1)
    nx1 = S.shape[-1]
    if nout < 2 * nx1 - 1:
        raise ValueError(f"{nout} points do not resolve {nx1 - 1} streamwise modes (need >= {2 * nx1 - 1})")
    A = np.zeros(S.shape[:-1] + (nout,), dtype=np.complex128)
    A[..., :nx1] = S * _mode_weights(np.arange(nx1))
    out = np.fft.ifft(A, axis=-1) * nout
    return np.moveaxis(out, -1, axis)


def _synth_full(S: np.ndarray, nout: int, axis: int) -> np.ndarray:
    """``sum_iz S[iz] exp(2 pi i iz j / nout)`` over iz = -nz..nz (not yet real)."""
    S = np.moveaxis(S, axis, -1)
    nz2 = S.shape[-1]
    nz = (nz2 - 1) // 2
    if nout < nz2:
        raise ValueError(f"{nout} points do not resolve {nz} spanwise modes (need >= {nz2})")
    A = np.zeros(S.shape[:-1] + (nout,), dtype=np.complex128)
    A[..., :nz + 1] = S[..., nz:]
    if nz > 0:
        A[..., nout - nz:] = S[..., :nz]
    out = np.fft.ifft(A, axis=-1) * nout
    return np.moveaxis(out, -1, axis)


def synth_x(S: np.ndarray, nout: int, axis: int) -> np.ndarray:
    """Real-space values on ``dx_j = j lx / nout`` from sums over kz (the half spectrum along ``axis``)."""
    return _synth_half(S, nout, axis).real


def synth_z(S: np.ndarray, nout: int, axis: int) -> np.ndarray:
    """Real-space values on ``dz_j = j lz / nout`` from sums over kx (weights included)."""
    return _synth_full(S, nout, axis).real


def synth_xz(Phi: np.ndarray, nxo: int, nzo: int, axes=(0, 1)) -> np.ndarray:
    """The (dx, dz) plane from the full (kx, kz) spectrum ``Phi`` (``axes``: its ix and iz axes)."""
    return _synth_half(_synth_full(Phi, nzo, axes[1]), nxo, axes[0]).real


def eval_points(Phi: np.ndarray, alpha0: float, beta0: float, dx, dz) -> np.ndarray:
    """R at arbitrary points (dx_p, dz_p) from the full spectrum ``Phi`` (nx+1, 2nz+1, ..., ...): ``(p, ...)``."""
    dx = np.atleast_1d(np.asarray(dx, dtype=float))
    dz = np.atleast_1d(np.asarray(dz, dtype=float))
    nx1, nz2 = Phi.shape[:2]
    nz = (nz2 - 1) // 2
    Ex = np.exp(1j * alpha0 * np.arange(nx1)[None, :] * dx[:, None]) * _mode_weights(np.arange(nx1))[None, :]
    Ez = np.exp(1j * beta0 * np.arange(-nz, nz + 1)[None, :] * dz[:, None])
    rest = Phi.shape[2:]
    T = (Ex @ Phi.reshape(nx1, -1)).reshape((len(dx), nz2) + rest)
    return np.einsum("pz,pz...->p...", Ez, T).real


def centered(a: np.ndarray, axis: int) -> np.ndarray:
    """Reorder an axis of a periodic grid j = 0..N-1 to the separations (-L/2 ...) (zero at index N//2)."""
    return np.fft.fftshift(a, axes=axis)


def grid_r(n: int, length: float) -> np.ndarray:
    """The separations of :func:`centered` data: ``(j - n//2) length / n``."""
    return (np.arange(n) - n // 2) * length / n


def rotation_matrix(theta: float) -> np.ndarray:
    """(u, v, w) -> (u_par, v, u_perp), par along (cos theta, sin theta) in the (x, z) plane."""
    c, s = np.cos(theta), np.sin(theta)
    return np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])


def rotate_tensor(R: np.ndarray, T: np.ndarray) -> np.ndarray:
    """``R'_ab = T_ai R_ij T_bj`` on the last two axes."""
    return np.einsum("ai,...ij,bj->...ab", T, R, T)


def mirror_lag(R: np.ndarray, flip_axes=()) -> np.ndarray:
    """The correlation at the negative lag: ``R_ij(-r) = R_ji(r)`` with ``r`` mirrored along ``flip_axes``.

    ``R`` is on a periodic grid starting at separation 0 along the axes in ``flip_axes``; those
    are reversed (j -> -j mod N); the last two axes (i, j) are swapped.
    """
    out = np.swapaxes(R, -1, -2)
    for ax in flip_axes:
        n = out.shape[ax]
        out = np.take(out, (-np.arange(n)) % n, axis=ax)
    return out


# =============================================================================
# the .npz record
# =============================================================================

def load_record(path) -> dict:
    """The arrays of a ``twopoint`` ``.npz`` and its ``meta`` dict."""
    z = np.load(path, allow_pickle=False)
    rec = {k: z[k] for k in z.files if k != "meta"}
    rec["meta"] = json.loads(str(z["meta"]))
    return rec


def _stack_lags(rec):
    """``dy`` of the stored lags and the per-snapshot box-mean R(0, dy, 0): ``(nsnap, nlag, 3, 3)``."""
    m = rec["meta"]
    dy = rec["lags"] * m["ly"] / m["ny"]
    S0 = rec["Sz"].sum(axis=2).real                    # sum over kz of the kx-summed: dx = dz = 0
    return dy, S0


def _mean_se(a: np.ndarray):
    """Mean and standard error of the mean over axis 0 (NaN if there is one sample)."""
    n = a.shape[0]
    mean = a.mean(axis=0)
    se = a.std(axis=0, ddof=1) / np.sqrt(n) if n > 1 else np.full_like(mean, np.nan)
    return mean, se


def evaluate(rec: dict, oversample: float = 2.0, frame: str = "lab", theta: float | None = None,
             rmax: float | None = None) -> dict:
    """The one-dimensional cuts and the maps of a record.

    Returns ``{"cuts": {name: {"r", "R", "se"}}, "maps": {name: {...}}, "R0", "meta"}``; ``R`` is
    ``(npoints, 3, 3)`` (components i, j), ``se`` the standard error over the snapshots (NaN where
    it is not available).  Cuts: ``x, y, z`` in the lab frame; ``par, perp, y`` in the shear frame.
    """
    m = rec["meta"]
    nx, nz = m["nx"], m["nz"]
    lx, lz, ly = m["lx"], m["lz"], m["ly"]
    nxo = default_points(nx, oversample)
    nzo = default_points(nz, oversample)
    dy, S0 = _stack_lags(rec)
    lag0 = int(np.where(rec["lags"] == 0)[0][0])
    R0 = S0[:, lag0].mean(axis=0)                      # the Reynolds stresses <u_i u_j>
    out = {"cuts": {}, "maps": {}, "R0": R0, "meta": m}
    want_lab = frame in ("lab", "both")
    want_shear = frame in ("shear", "both")
    if theta is None:
        theta = float(np.arctan2(m["S2"], m["S"]))
    T = rotation_matrix(theta)

    dy_full = np.concatenate([-dy[:0:-1], dy])         # -dy_max .. dy_max

    def y_line(S):
        pos, se_pos = _mean_se(S)                      # over snapshots: (nlag, 3, 3)
        neg = np.swapaxes(pos[:0:-1], -1, -2)
        neg_se = np.swapaxes(se_pos[:0:-1], -1, -2)
        return np.concatenate([neg, pos]), np.concatenate([neg_se, se_pos])

    if want_lab:
        Rx = centered(synth_x(rec["Sx"][:, lag0], nxo, axis=1), axis=1)       # (nsnap, nxo, 3, 3)
        Rz = centered(synth_z(rec["Sz"][:, lag0], nzo, axis=1), axis=1)
        for name, arr, L, n in (("x", Rx, lx, nxo), ("z", Rz, lz, nzo)):
            mean, se = _mean_se(arr)
            out["cuts"][name] = {"r": grid_r(n, L), "R": mean, "se": se}
        R, se = y_line(S0)
        out["cuts"]["y"] = {"r": dy_full, "R": R, "se": se}
        # (dx, dy) map at dz = 0 and (dy, dz) map at dx = 0, both with dy from -dy_max to dy_max
        Mx = synth_x(rec["Sx"], nxo, axis=2).mean(axis=0)                     # (nlag, nxo, 3, 3), dx >= 0 grid
        Mx_neg = mirror_lag(Mx[1:], flip_axes=(1,))[::-1]                     # dy < 0, ascending
        Mx_full = np.concatenate([Mx_neg, Mx], axis=0)
        out["maps"]["xy"] = {"dx": grid_r(nxo, lx), "dy": dy_full, "R": centered(Mx_full, axis=1)}
        Mz = synth_z(rec["Sz"], nzo, axis=2).mean(axis=0)
        Mz_neg = mirror_lag(Mz[1:], flip_axes=(1,))[::-1]
        Mz_full = np.concatenate([Mz_neg, Mz], axis=0)
        out["maps"]["yz"] = {"dz": grid_r(nzo, lz), "dy": dy_full, "R": centered(Mz_full, axis=1)}
    if "Phi_mean" in rec:
        for kidx, lag in enumerate(rec["keep"]):
            plane = synth_xz(rec["Phi_mean"][kidx], nxo, nzo)                 # (nxo, nzo, 3, 3)
            out["maps"][f"xz_lag{int(lag)}"] = {
                "dx": grid_r(nxo, lx), "dz": grid_r(nzo, lz), "dy": float(rec["lags"][rec["lags"] == lag][0]) * ly / m["ny"],
                "R": centered(centered(plane, axis=0), axis=1)}
    if want_shear:
        if "Phi_mean" not in rec or 0 not in rec["keep"]:
            raise SystemExit("the shear-frame cuts need the plane at lag 0 (compute with --keep-lags 0)")
        kidx0 = int(np.where(rec["keep"] == 0)[0][0])
        Phi_rot = rotate_tensor(rec["Phi_mean"][kidx0], T)
        rm = rmax if rmax is not None else 0.5 * min(lx, lz)
        npts = 2 * int(np.ceil(rm / min(lx / nxo, lz / nzo))) + 1
        r = np.linspace(-rm, rm, npts)
        c, s = np.cos(theta), np.sin(theta)
        out["cuts"]["par"] = {"r": r, "R": eval_points(Phi_rot, m["alpha0"], m["beta0"], r * c, r * s),
                              "se": np.full((npts, 3, 3), np.nan)}
        out["cuts"]["perp"] = {"r": r, "R": eval_points(Phi_rot, m["alpha0"], m["beta0"], -r * s, r * c),
                               "se": np.full((npts, 3, 3), np.nan)}
        R, se = y_line(rotate_tensor(S0, T))
        out["cuts"]["y_shear"] = {"r": dy_full, "R": R, "se": se}
        out["R0_shear"] = rotate_tensor(R0, T)
        out["theta"] = theta
    return out


def write_csv(path: Path, name: str, cut: dict, R0: np.ndarray, lz: float) -> None:
    """One cut as CSV: ``r``, ``r_over_Lz``, R_ij (9), rho_ij = R_ij / sqrt(R_ii(0) R_jj(0)) (9), se_R_ij (9)."""
    r, R, se = cut["r"], cut["R"], cut["se"]
    d = np.sqrt(np.abs(np.diag(R0)))
    norm = d[:, None] * d[None, :]
    rho = R / norm
    cols = [r, r / lz] + [R[:, i, j] for i in range(3) for j in range(3)] \
        + [rho[:, i, j] for i in range(3) for j in range(3)] + [se[:, i, j] for i in range(3) for j in range(3)]
    head = ("r r_over_Lz " + " ".join(f"R_{p}" for p in PAIR_NAMES) + " " + " ".join(f"rho_{p}" for p in PAIR_NAMES)
            + " " + " ".join(f"se_R_{p}" for p in PAIR_NAMES))
    note = (f"two-point correlation cut along {name}: R_ij(r) = <u_i(x) u_j(x + r e_{name})>, rho_ij = R_ij/sqrt(R_ii(0)R_jj(0));"
            f" Lz = {lz:.10g}; se: standard error over the snapshots")
    np.savetxt(path, np.column_stack(cols), header=note + "\n" + head, comments="# ", fmt="%.10e")


def export(npz: Path, outdir: Path, oversample: float, frame: str, theta_deg: float | None,
           rmax: float | None, plot: bool) -> int:
    rec = load_record(npz)
    m = rec["meta"]
    theta = None if theta_deg is None else np.radians(theta_deg)
    res = evaluate(rec, oversample=oversample, frame=frame, theta=theta, rmax=rmax)
    outdir.mkdir(parents=True, exist_ok=True)
    R0 = res["R0"]
    names = {"x": "cut_x", "y": "cut_y", "z": "cut_z", "par": "cut_par", "perp": "cut_perp", "y_shear": "cut_y_shear"}
    for key, cut in res["cuts"].items():
        R0_use = res["R0_shear"] if key in ("par", "perp", "y_shear") else R0
        write_csv(outdir / f"{names[key]}.csv", key, cut, R0_use, m["lz"])
        print(f"wrote {outdir / (names[key] + '.csv')}  ({len(cut['r'])} points)")
    arrays = {}
    for key, mp in res["maps"].items():
        for k, v in mp.items():
            arrays[f"{key}_{k}"] = np.asarray(v)
    arrays["R0"] = R0
    arrays["meta"] = json.dumps(m)
    np.savez(outdir / "maps.npz", **arrays)
    print(f"wrote {outdir / 'maps.npz'}  (maps: {', '.join(res['maps'])})")
    print("Reynolds stresses <u_i u_j> (u v w):")
    for i in range(3):
        print("   " + "  ".join(f"{R0[i, j]: .6e}" for j in range(3)))
    print(f"q2 = <u_i u_i> = {np.trace(R0):.6e}   ({len(m['times'])} snapshots, t = {min(m['times']):.1f} .. {max(m['times']):.1f})")
    if plot:
        _plot(res, outdir, m)
    return 0


def _plot(res: dict, outdir: Path, m: dict) -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib is not available: no figures (the CSV files and maps.npz are complete)")
        return
    lz = m["lz"]
    R0 = res["R0"]
    d = np.sqrt(np.abs(np.diag(R0)))
    cuts = res["cuts"]
    keys = [k for k in ("x", "y", "z", "par", "perp", "y_shear") if k in cuts]
    fig, axes = plt.subplots(1, len(keys), figsize=(4.2 * len(keys), 3.6), sharey=True, squeeze=False)
    for ax, key in zip(axes[0], keys):
        cut = cuts[key]
        dd = np.sqrt(np.abs(np.diag(res["R0_shear"]))) if key in ("par", "perp", "y_shear") else d
        for i, lab in enumerate(("uu", "vv", "ww")):
            rho = cut["R"][:, i, i] / dd[i] ** 2
            err = cut["se"][:, i, i] / dd[i] ** 2
            ln, = ax.plot(cut["r"] / lz, rho, label=f"R_{lab}")
            if np.all(np.isfinite(err)):
                ax.fill_between(cut["r"] / lz, rho - err, rho + err, color=ln.get_color(), alpha=0.25, lw=0)
        ax.axhline(0, color="0.7", lw=0.6)
        ax.set_xlabel(f"r_{key} / Lz")
        ax.grid(alpha=0.3)
    axes[0][0].set_ylabel("R_ii(r) / R_ii(0)")
    axes[0][0].legend()
    fig.tight_layout()
    fig.savefig(outdir / "cuts.png", dpi=150)
    plt.close(fig)
    print(f"wrote {outdir / 'cuts.png'}")
    if "xy" in res["maps"]:
        mp = res["maps"]["xy"]
        fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
        for ax, (i, lab) in zip(axes, enumerate(("uu", "vv", "ww"))):
            im = ax.pcolormesh(mp["dx"] / lz, mp["dy"] / lz, mp["R"][:, :, i, i] / d[i] ** 2, cmap="RdBu_r",
                               vmin=-1, vmax=1, shading="auto")
            ax.set_title(f"R_{lab}(dx, dy, dz=0) / R_{lab}(0)")
            ax.set_xlabel("dx / Lz")
            ax.set_ylabel("dy / Lz")
            fig.colorbar(im, ax=ax)
        fig.tight_layout()
        fig.savefig(outdir / "map_xy.png", dpi=150)
        plt.close(fig)
        print(f"wrote {outdir / 'map_xy.png'}")


# =============================================================================
# the driver
# =============================================================================

def _snapshot_files(cfg, files, t_min, t_max, every):
    """The snapshots to use, with their headers, sorted by time."""
    if files:
        paths = [Path(f) for f in files]
    else:
        paths = list((cfg.run_dir / "fields").glob("field*.fld"))
        if not paths:
            raise SystemExit(f"no snapshots in {cfg.run_dir / 'fields'} (pass files, or a run directory)")
    items = []
    for p in paths:
        try:
            h, _ = read_header(p)
        except (ValueError, OSError) as e:
            raise SystemExit(f"{p}: not a readable velocity snapshot ({e})")
        items.append((h.time, p, h))
    items.sort(key=lambda it: it[0])
    items = [it for it in items if it[0] >= t_min and (t_max is None or it[0] <= t_max)]
    return items[::max(1, every)]


def _check_against_run(cfg, rec_times, R0_each):
    """Compare R(0) of every snapshot with the run-time variances (<uu>, <vv>, <ww>, <uw>) at its time."""
    try:
        from ..io import find_run_file, read_variances
        var = read_variances(find_run_file(cfg.run_dir, "variances_runtime.dat"))
        t = np.asarray(var["time"], dtype=float)
    except Exception:
        return
    print("snapshot R(0) against the run-time variances (interpolated to the snapshot time):")
    for tt, R0 in zip(rec_times, R0_each):
        if tt < t[0] or tt > t[-1]:
            continue
        row = []
        for name, (i, j) in (("uu", (0, 0)), ("vv", (1, 1)), ("ww", (2, 2)), ("uw", (0, 2))):
            ref = float(np.interp(tt, t, np.asarray(var[name], dtype=float)))
            row.append(f"{name} {R0[i, j]: .5e} / {ref: .5e}")
        print(f"   t = {tt:8.2f}   " + "   ".join(row))


def compute(cfg, args) -> int:
    ly = args.ly if args.ly is not None else cfg.ly
    items = _snapshot_files(cfg, args.files, args.t_min, args.t_max, args.every)
    if not items:
        raise SystemExit("no snapshot in the requested time window")
    h0 = items[0][2]
    ny = h0.ny_hst
    ystretch = h0.htcoeff if h0.htcoeff > 0 else cfg.ystretch
    dy_max = args.dy_max if args.dy_max is not None else 0.5 * ly
    nlag_max = min(ny - 1, int(np.floor(dy_max / (ly / ny) + 1e-9)))
    if ystretch > 0 and nlag_max > 0:
        raise SystemExit("the y points are not uniform (ystretch > 0): lags in y are not defined; use --dy-max 0")
    keep = sorted({int(k) for k in (args.keep_lags.split(",") if args.keep_lags else ["0"])})
    lags = sorted(set(range(0, nlag_max + 1, max(1, args.dy_stride))) | set(keep) | {0})
    if max(keep) >= ny:
        raise SystemExit(f"--keep-lags must be < ny = {ny}")
    print(f"{len(items)} snapshots, t = {items[0][0]:.2f} .. {items[-1][0]:.2f};  ly = {ly:.10g}, ny = {ny};"
          f"  {len(lags)} lags (dy = 0 .. {lags[-1] * ly / ny:.4g}), plane kept at lags {keep}", flush=True)

    Sx, Sz, Phi_sum, times, wraps, files = [], [], None, [], [], []
    for n, (t, path, h) in enumerate(items):
        t0 = _time.time()
        try:
            snap = Snapshot(path)
        except ValueError as e:
            raise SystemExit(str(e))
        geom = geometry_of(snap.header, ly)
        if n == 0:
            geom0 = geom
        elif (geom.nx, geom.ny, geom.nz) != (geom0.nx, geom0.ny, geom0.nz) \
                or abs(geom.alpha0 - geom0.alpha0) > 1e-12 or abs(geom.beta0 - geom0.beta0) > 1e-12:
            raise SystemExit(f"{path}: the mesh or the box differs from the first snapshot")
        out = correlate_snapshot(snap, geom, lags, keep, plane_mean=args.remove_plane_mean,
                                 workers=args.workers, chunk_cols=args.chunk_cols)
        Sx.append(out["Sx"])
        Sz.append(out["Sz"])
        if out["Phi"] is not None:
            Phi_sum = out["Phi"] if Phi_sum is None else Phi_sum + out["Phi"]
        times.append(snap.header.time)
        wraps.append(out["wrap"])
        files.append(str(path))
        flag = "" if out["wrap"] < 3.0 else "   <-- the periodic image does not continue the last row: check ly"
        print(f"  {path.name}: t = {snap.header.time:9.3f}  shift = ({geom.shift_x:.4f}, {geom.shift_z:.4f})"
              f"  wrap-continuity ratio {out['wrap']:.2f}  [{_time.time() - t0:.1f} s]{flag}", flush=True)
    Sx = np.stack(Sx)
    Sz = np.stack(Sz)
    lags_a = np.array(lags, dtype=int)
    lag0 = int(np.where(lags_a == 0)[0][0])
    R0_each = Sz[:, lag0].sum(axis=1).real                       # (nsnap, 3, 3)
    h = items[0][2]
    meta = {
        "version": 1, "nx": geom0.nx, "ny": geom0.ny, "nz": geom0.nz, "alpha0": geom0.alpha0, "beta0": geom0.beta0,
        "lx": geom0.lx, "ly": geom0.ly, "lz": geom0.lz, "S": h.S, "S2": h.S2, "re": h.re,
        "times": times, "files": files, "wrap_ratio": wraps, "remove_plane_mean": bool(args.remove_plane_mean),
        "run_dir": str(cfg.run_dir), "t_min": args.t_min, "t_max": args.t_max, "every": args.every,
    }
    rec = {"lags": lags_a, "keep": np.array(keep, dtype=int), "Sx": Sx, "Sz": Sz, "meta": json.dumps(meta)}
    if Phi_sum is not None:
        rec["Phi_mean"] = Phi_sum / len(items)
    out_path = Path(args.out) if args.out else Path(cfg.run_dir) / "twopoint.npz"
    np.savez(out_path, **rec)
    print(f"wrote {out_path}  ({out_path.stat().st_size / 1e6:.1f} MB)")
    q2 = np.trace(R0_each, axis1=1, axis2=2)
    print(f"q2 = <u_i u_i> per snapshot: mean {q2.mean():.6f}, min {q2.min():.6f}, max {q2.max():.6f}")
    _check_against_run(cfg, times, R0_each)
    return 0


def _parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="twopoint", description="Two-point velocity correlations from snapshots (see the module docstring).")
    p.add_argument("files", nargs="*", help="snapshots (default: <run dir>/fields/field*.fld)")
    g = p.add_argument_group("compute (the snapshots to the reduced spectra, one .npz)")
    g.add_argument("--t-min", type=float, default=0.0, help="first snapshot time (the initial transient is not included)")
    g.add_argument("--t-max", type=float, default=None, help="last snapshot time")
    g.add_argument("--every", type=int, default=1, help="use every n-th snapshot of the window")
    g.add_argument("--dy-max", type=float, default=None, help="largest separation in y (default Ly/2)")
    g.add_argument("--dy-stride", type=int, default=1, help="use every n-th row as a lag (cheaper)")
    g.add_argument("--keep-lags", default="0", help="comma-separated y lags (rows) at which the full (dx, dz) plane is kept")
    g.add_argument("--remove-plane-mean", action="store_true",
                   help="remove the whole (0,0) column (u00(y), w00(y)), not only the box mean")
    g.add_argument("--workers", type=int, default=1, help="threads")
    g.add_argument("--chunk-cols", type=int, default=2048, help="columns per work unit (memory per thread)")
    g.add_argument("--ly", type=float, default=None, help="box height (default: the deck's ly)")
    g.add_argument("-o", "--out", default=None, help="the .npz written (default <run dir>/twopoint.npz)")
    e = p.add_argument_group("export (the .npz to CSV files, maps, figures; no deck needed)")
    e.add_argument("--export", metavar="NPZ", default=None, help="evaluate this .npz")
    e.add_argument("--outdir", default="twopoint_out", help="directory of the CSV files and maps")
    e.add_argument("--frame", choices=("lab", "shear", "both"), default="lab",
                   help="lab: cuts along x, y, z; shear: components and cuts along (S, S2) and across it")
    e.add_argument("--theta", type=float, default=None, help="shear angle in degrees (default atan2(S2, S))")
    e.add_argument("--oversample", type=float, default=2.0, help="output points per mode pair (exact interpolation)")
    e.add_argument("--rmax", type=float, default=None, help="largest |r| of the shear-frame cuts (default half the box)")
    e.add_argument("--plot", action="store_true", help="also write figures (needs matplotlib)")
    return p


def main(argv=None, cfg=None) -> int:
    args = _parser().parse_args(argv)
    if args.export:
        return export(Path(args.export), Path(args.outdir), args.oversample, args.frame, args.theta,
                      args.rmax, args.plot)
    if cfg is None:
        from types import SimpleNamespace
        from ..config import load_config
        try:
            cfg = load_config(None)                        # hst.in in the current directory
        except FileNotFoundError:
            if args.ly is None or not args.files:
                raise SystemExit("no hst.in here: run from a run directory, or pass snapshot files and --ly")
            cfg = SimpleNamespace(run_dir=Path("."), ly=args.ly, ystretch=0.0)
    return compute(cfg, args)


def deckless(argv) -> bool:
    """``--export`` works from the ``.npz`` alone: the dispatcher then needs no deck."""
    return "--export" in argv


def run(cfg, argv) -> int:
    """Entry point of ``python3 -m post.python twopoint [deck] ...``."""
    return main(argv, cfg)


if __name__ == "__main__":
    sys.exit(main())
