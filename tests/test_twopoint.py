#!/usr/bin/env python3
"""Test of post/python/tools/twopoint.py against a brute-force correlation in physical space.

Synthetic snapshots are written in the real file format (CPL header and array, ghost rows
filled with garbage), with random band-limited fields, a box mean, a y-dependent plane
mean, and a shear-periodic image displaced by a whole number of grid cells (so that
``np.roll`` is an exact independent implementation of the image).  The correlations

    R_ij(dx, dy, dz) = < u_i(x, y, z) u_j(x + dx, y + dy, z + dz) >

are then computed in physical space, as the mean of a product over every point of the
grid and every row (exact for a band-limited field on a grid of more than twice the
number of modes), and compared with the tool: the cuts along x, y, z (also the negative
dy), the (dx, dy), (dy, dz) and (dx, dz) maps, the Reynolds stresses, the standard errors,
the plane-mean option, the rotation of the components and the evaluation at arbitrary
points.  The reader is checked against ``post.python.io.read_field``.

Needs numpy only; exits 0 on success.   usage:  python3 tests/test_twopoint.py
"""

from __future__ import annotations

import struct
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from post.python.io import read_field, read_header                      # noqa: E402
from post.python.tools import twopoint as tp                            # noqa: E402

NX, NZ, NY = 5, 4, 12
LX, LY, LZ = 7.0, 3.0, 5.0
A0, B0 = 2 * np.pi / LX, 2 * np.pi / LZ
NXG, NZG = 12, 9                      # the physical grid: > 2 NX and > 2 NZ, the sizes of the tool's default output
failures: list[str] = []


def check(name: str, err: float, tol: float = 1e-12) -> None:
    ok = err <= tol
    print(f"  {'ok  ' if ok else 'FAIL'} {name}: {err:.2e}")
    if not ok:
        failures.append(name)


def random_spectrum(rng) -> np.ndarray:
    """``(ny, 2 nz + 1, nx + 1, 3)`` spectral coefficients of a real field, correlated in y."""
    F = rng.normal(size=(NY, 2 * NZ + 1, NX + 1, 3)) + 1j * rng.normal(size=(NY, 2 * NZ + 1, NX + 1, 3))
    F = (F + np.roll(F, 1, axis=0) + np.roll(F, -1, axis=0)) / 3.0
    F /= (1.0 + np.arange(-NZ, NZ + 1)[None, :, None, None] ** 2 + np.arange(NX + 1)[None, None, :, None] ** 2)
    plane = F[:, :, 0, :]
    F[:, :, 0, :] = 0.5 * (plane + np.conj(plane[:, ::-1, :]))        # the ix = 0 plane is Hermitian in z
    F[:, NZ, 0, :] += rng.normal(size=3)[None, :] * 0.3                # a box mean ...
    F[:, NZ, 0, :] += 0.1 * rng.normal(size=(NY, 3))                   # ... and a y-dependent plane mean
    return F


def full_spectrum(F: np.ndarray) -> np.ndarray:
    """``(ny, 2 nz + 1, 2 nx + 1, 3)`` over ix = -nx..nx from the half spectrum (conjugate symmetry)."""
    G = np.zeros((NY, 2 * NZ + 1, 2 * NX + 1, 3), dtype=complex)
    G[:, :, NX:, :] = F
    for ix in range(1, NX + 1):
        G[:, :, NX - ix, :] = np.conj(F[:, ::-1, ix, :])
    return G


def physical(F: np.ndarray) -> np.ndarray:
    """``u[c, y, j, l]`` on the grid x_j = j LX / NXG, z_l = l LZ / NZG."""
    G = full_spectrum(F)
    ix = np.arange(-NX, NX + 1)
    iz = np.arange(-NZ, NZ + 1)
    Ex = np.exp(1j * A0 * ix[:, None] * (np.arange(NXG) * LX / NXG)[None, :])
    Ez = np.exp(1j * B0 * iz[:, None] * (np.arange(NZG) * LZ / NZG)[None, :])
    u = np.einsum("yzxc,xj,zl->cyjl", G, Ex, Ez)
    assert np.abs(u.imag).max() < 1e-12, "the field is not real"
    return u.real


def write_snapshot(path: Path, F: np.ndarray, time: float, gamma_x: float, gamma_y: float, S=1.0, S2=0.0, rng=None):
    """A velocity file as ``hst`` writes it (post/python/io.py: the CPL layout)."""
    head = (f"nx={NX} \tny={NZ} \tnz={NY + 1} \talpha0={A0!r} \tbeta0={B0!r} \thtcoeff=-1.0000000000000000 "
            f"\tRe=1000.0 \tPr=0.71\ndeltat=0.01 \tt_max=100.0 \tdt_field=10.0 \tdt_save=10.0\nt_field={time!r}\n"
            "meanpx=0 \tmeanflowx=0 \tmeanpy=0 \tmeanflowy=0\n").encode()
    raw = lambda x: struct.pack("<d", x)                                     # noqa: E731
    head += (b"time=\n" + raw(time) + b"\nS=\n" + raw(S) + b"\nS2=\n" + raw(S2) + b"\ngamma_x=\n" + raw(gamma_x)
             + b"\ngamma_y=\n" + raw(gamma_y) + b"\nVfield=\n")
    a = rng.normal(size=(NX + 1, 2 * NZ + 1, NY + 4, 3)) + 1j * rng.normal(size=(NX + 1, 2 * NZ + 1, NY + 4, 3))
    a[:, :, 2:2 + NY, 0] = F[..., 0].transpose(2, 1, 0)                     # u
    a[:, :, 2:2 + NY, 1] = F[..., 2].transpose(2, 1, 0)                     # CPL v = spanwise w
    a[:, :, 2:2 + NY, 2] = F[..., 1].transpose(2, 1, 0)                     # CPL w = vertical v
    path.write_bytes(head + a.astype("<c16").tobytes())


def brute_lag(u: np.ndarray, m: int, ax: int, az: int) -> np.ndarray:
    """``R[p, q, i, j] = mean over (y, x, z) of u_i(x, y, z) u_j(x + p, y + m, z + q)``, p, q in grid cells.

    Rows past the box edge are the image displaced by (ax, az) cells: u(y + ny) = u(y)(x - sx, z - sz),
    and below it the image displaced the other way.
    """
    ny = u.shape[1]
    out = np.zeros((NXG, NZG, 3, 3))
    for y in range(ny):
        yy = y + m
        if yy >= ny:
            Uj = np.roll(u[:, yy - ny], (ax, az), axis=(1, 2))
        elif yy < 0:
            Uj = np.roll(u[:, yy + ny], (-ax, -az), axis=(1, 2))
        else:
            Uj = u[:, yy]
        Ui = u[:, y]
        for p in range(NXG):
            Up = np.roll(Uj, -p, axis=1)                                     # Up[x] = Uj[x + p]
            for q in range(NZG):
                Upq = np.roll(Up, -q, axis=2)
                out[p, q] += np.einsum("ixz,jxz->ij", Ui, Upq) / (NXG * NZG)
    return out / ny


def main() -> int:
    rng = np.random.default_rng(20261210)
    tmp = Path(tempfile.mkdtemp(prefix="twopoint_test_"))
    ax_cells = [3, 7]                  # whole grid cells of the image displacement of the two snapshots
    az_cells = [2, 4]
    snaps, brutes_mean, brutes_pm = [], [], []
    for n in range(2):
        F = random_spectrum(rng)
        sx = ax_cells[n] * LX / NXG + (2 + n) * LX           # a displacement of cells plus whole boxes
        sz = az_cells[n] * LZ / NZG + (1 + n) * LZ
        path = tmp / f"field{n + 1}.fld"
        write_snapshot(path, F, time=100.0 + 10 * n, gamma_x=sx / LY, gamma_y=sz / LY, rng=rng)
        snaps.append((path, F, ax_cells[n], az_cells[n]))

    print("reader")
    path, F, ax, az = snaps[0]
    fld = read_field(path)
    hdr, _ = read_header(path)
    check("read_header = read_field header (time, gamma_x)", abs(hdr.time - fld.header.time) + abs(hdr.gamma_x - fld.header.gamma_x), 0.0)
    snap = tp.Snapshot(path)
    cols = snap.columns(2, 4)                                                  # ix = 2, 3
    ref = np.concatenate([fld.vel[:, :, ix, :].transpose(1, 0, 2) for ix in (2, 3)], axis=0)   # (iz, y, comp)
    check("Snapshot.columns = read_field", np.abs(cols - ref).max(), 0.0)
    check("read_field = the spectrum written", np.abs(fld.vel - F.transpose(0, 1, 2, 3)).max(), 0.0)

    for plane_mean in (False, True):
        print(f"cuts and maps (plane mean removed: {plane_mean})")
        npz = tmp / f"tp_{int(plane_mean)}.npz"
        argv = [str(s[0]) for s in snaps] + ["--keep-lags", "0,3", "-o", str(npz), "--workers", "2", "--chunk-cols", "20"]
        if plane_mean:
            argv.append("--remove-plane-mean")
        cfg = SimpleNamespace(run_dir=tmp, ly=LY, ystretch=0.0)
        assert tp.main(argv, cfg) == 0
        rec = tp.load_record(npz)
        res = tp.evaluate(rec, oversample=1.0)
        nxo, nzo = len(res["cuts"]["x"]["r"]), len(res["cuts"]["z"]["r"])
        assert (nxo, nzo) == (NXG, NZG), (nxo, nzo)
        lags = list(range(-NY // 2, NY // 2 + 1))
        brute = {m: 0.0 for m in lags}
        for (path, F, ax, az) in snaps:
            u = physical(F)
            if plane_mean:
                u = u - u.mean(axis=(2, 3), keepdims=True)                    # each row's plane mean
            else:
                u = u - u.mean(axis=(1, 2, 3), keepdims=True)                 # the box mean
            for m in lags:
                brute[m] = brute[m] + brute_lag(u, m, ax, az) / len(snaps)

        def grid(a, axis, n=None):                                            # separations 0..n-1 -> centered
            return np.fft.fftshift(a, axes=axis)
        r0 = brute[0]
        check("R(0) = <u_i u_j>", np.abs(res["R0"] - r0[0, 0]).max())
        check("x cut (dy = dz = 0)", np.abs(res["cuts"]["x"]["R"] - grid(r0[:, 0], 0, NXG)).max())
        check("z cut (dx = dy = 0)", np.abs(res["cuts"]["z"]["R"] - grid(r0[0, :], 0, NZG)).max())
        ycut = np.array([brute[m][0, 0] for m in lags])
        check("y cut, dy < 0 and dy > 0", np.abs(res["cuts"]["y"]["R"] - ycut).max())
        check("y cut: dy values", np.abs(res["cuts"]["y"]["r"] - np.array(lags) * LY / NY).max())
        xy = np.array([brute[m][:, 0] for m in lags])                          # (lag, p, i, j)
        check("(dx, dy) map at dz = 0", np.abs(res["maps"]["xy"]["R"] - np.fft.fftshift(xy, axes=1)).max())
        yz = np.array([brute[m][0, :] for m in lags])
        check("(dy, dz) map at dx = 0", np.abs(res["maps"]["yz"]["R"] - np.fft.fftshift(yz, axes=1)).max())
        for lag in (0, 3):
            pl = np.fft.fftshift(brute[lag], axes=(0, 1))
            check(f"(dx, dz) plane at dy = {lag} rows", np.abs(res["maps"][f"xz_lag{lag}"]["R"] - pl).max())
        # symmetry R_ij(r) = R_ji(-r)
        Rx = res["cuts"]["x"]["R"]
        j = np.arange(NXG)
        mirrored = np.swapaxes(Rx[(2 * (NXG // 2) - j) % NXG], -1, -2)           # -r on the centered grid
        check("x cut: R_ij(r) = R_ji(-r)", np.abs(Rx - mirrored).max())
        # the standard error is the one over the two snapshots
        per = []
        for (path, F, ax, az) in snaps:
            u = physical(F)
            u = u - (u.mean(axis=(2, 3), keepdims=True) if plane_mean else u.mean(axis=(1, 2, 3), keepdims=True))
            per.append(np.fft.fftshift(brute_lag(u, 0, ax, az)[:, 0], axes=0))
        se_ref = np.abs(per[0] - per[1]) / 2.0                                  # std (ddof 1) / sqrt 2 of two samples
        check("standard error of the x cut", np.abs(res["cuts"]["x"]["se"] - se_ref).max())

    print("rotation and arbitrary points")
    rec = tp.load_record(tmp / "tp_0.npz")
    Phi = rec["Phi_mean"][0]
    u_all = [physical(F) - physical(F).mean(axis=(1, 2, 3), keepdims=True) for (_, F, _, _) in snaps]
    # a direction along a grid vector: (a, b) cells, tan(theta) = (b LZ/NZG) / (a LX/NXG)
    a, b = 2, 3
    theta = np.arctan2(b * LZ / NZG, a * LX / NXG)
    T = tp.rotation_matrix(theta)
    ks = np.arange(-2, 3)
    dxs, dzs = ks * a * LX / NXG, ks * b * LZ / NZG
    Rp = tp.eval_points(tp.rotate_tensor(Phi, T), A0, B0, dxs, dzs)                # (k, 3, 3)
    ref = np.zeros((len(ks), 3, 3))
    for u in u_all:
        up = np.einsum("ai,iyxz->ayxz", T, u)
        for n, k in enumerate(ks):
            Uk = np.roll(up, (-k * a, -k * b), axis=(2, 3))
            ref[n] += np.einsum("iyxz,jyxz->ij", up, Uk) / (NY * NXG * NZG) / len(u_all)
    check("rotated components along a grid vector (eval_points)", np.abs(Rp - ref).max())
    pts = tp.eval_points(Phi, A0, B0, np.array([1.3, -2.1]), np.array([0.7, 2.2]))
    # the same points through the FFT plane evaluated on a fine grid (oversample 4 includes them? no: compare to the sum)
    direct = np.zeros((2, 3, 3))
    for n, (dx, dz) in enumerate(((1.3, 0.7), (-2.1, 2.2))):
        s = 0.0
        for ix in range(NX + 1):
            for iz in range(-NZ, NZ + 1):
                s = s + (1.0 if ix == 0 else 2.0) * Phi[ix, iz + NZ] * np.exp(1j * (A0 * ix * dx + B0 * iz * dz))
        direct[n] = s.real
    check("eval_points = the direct sum", np.abs(pts - direct).max())

    print("export")
    out = tmp / "out"
    assert tp.main(["--export", str(tmp / "tp_0.npz"), "--outdir", str(out), "--frame", "both", "--theta", "30"]) == 0
    cx = np.loadtxt(out / "cut_x.csv")
    ev = tp.evaluate(tp.load_record(tmp / "tp_0.npz"), oversample=2.0, frame="both", theta=np.radians(30.0))
    check("cut_x.csv: r, R_uu, R_vw", np.abs(cx[:, 0] - ev["cuts"]["x"]["r"]).max() + np.abs(cx[:, 2] - ev["cuts"]["x"]["R"][:, 0, 0]).max()
          + np.abs(cx[:, 2 + 5] - ev["cuts"]["x"]["R"][:, 1, 2]).max(), 1e-8)
    for name in ("cut_y.csv", "cut_z.csv", "cut_par.csv", "cut_perp.csv", "cut_y_shear.csv", "maps.npz"):
        assert (out / name).is_file(), name
    # at theta = 0 the shear frame is the lab frame
    rec = tp.load_record(tmp / "tp_0.npz")
    lab = tp.evaluate(rec, oversample=1.0, frame="both", theta=0.0, rmax=0.4 * LX)
    check("shear frame at theta = 0: y cut = lab y cut", np.abs(lab["cuts"]["y_shear"]["R"] - lab["cuts"]["y"]["R"]).max())
    par = lab["cuts"]["par"]
    xcut = lab["cuts"]["x"]
    on_grid = np.isin(np.round(par["r"], 12), np.round(xcut["r"], 12))
    if on_grid.sum() > 3:
        idx = [int(np.argmin(np.abs(xcut["r"] - r))) for r in par["r"][on_grid]]
        check("shear frame at theta = 0: par cut = x cut (grid points)", np.abs(par["R"][on_grid] - xcut["R"][idx]).max())

    if failures:
        print("FAILED:", ", ".join(failures))
        return 1
    print("PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
