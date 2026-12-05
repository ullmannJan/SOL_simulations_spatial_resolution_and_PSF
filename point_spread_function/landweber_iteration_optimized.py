
from __future__ import annotations

"""Landweber iteration with optional CuPy acceleration.

The iteration logic matches the MATLAB code path used in this project:
- compare the current deviation only against the previous iteration
- update G_out only when the current step improves over the previous one
- adapt omega from that same previous-step comparison
- stop on prec_min or after N iterations
"""

from functools import lru_cache
from typing import Any

import matplotlib.pyplot as plt
import numpy as np

try:
    import cupy as cp

    _HAS_CUPY = True
except Exception:
    cp = None
    _HAS_CUPY = False


def _xp(use_gpu: bool):
    if use_gpu and _HAS_CUPY:
        return cp
    return np


def _is_gpu_array(value: Any) -> bool:
    return _HAS_CUPY and isinstance(value, cp.ndarray)


def _to_numpy(value: Any):
    if _is_gpu_array(value):
        return cp.asnumpy(value)
    return value


def _as_float(value: Any) -> float:
    if _is_gpu_array(value):
        return float(value.item())
    array = np.asarray(value)
    if array.ndim == 0:
        return float(array)
    return float(array.flat[0])


def _grid_spacing(grid: Any) -> float:
    grid = np.asarray(grid)
    if grid.ndim == 1:
        if grid.size < 2:
            raise ValueError("Grid must contain at least two samples.")
        return float(grid[1] - grid[0])
    if grid.ndim != 2:
        raise ValueError("Grid must be one- or two-dimensional.")
    if grid.shape[1] >= 2:
        spacing = float(grid[0, 1] - grid[0, 0])
        if spacing != 0:
            return spacing
    if grid.shape[0] >= 2:
        spacing = float(grid[1, 0] - grid[0, 0])
        if spacing != 0:
            return spacing
    raise ValueError("Grid must vary along at least one axis.")


@lru_cache(maxsize=64)
def _cached_frequency_grids(nx: int, ny: int, dx: float, dy: float):
    if nx % 2 == 0:
        freq_x_idx = np.arange(-nx // 2, nx // 2)
    else:
        half_x = (nx - 1) // 2
        freq_x_idx = np.arange(-half_x, half_x + 1)

    if ny % 2 == 0:
        freq_y_idx = np.arange(-ny // 2, ny // 2)
    else:
        half_y = (ny - 1) // 2
        freq_y_idx = np.arange(-half_y, half_y + 1)

    space_freq_x = (2 * np.pi / (nx * dx)) * freq_x_idx
    space_freq_y = (2 * np.pi / (ny * dy)) * freq_y_idx
    return np.meshgrid(space_freq_x, space_freq_y)


def landweber_iteration(
    X,
    Y,
    F_in,
    R_in,
    omega=1e-9,
    N=100,
    plot=False,
    prec_min=np.inf,
    G=None,
    use_gpu=True,
    normalize=True,
    print_iteration=False,
):
    """Perform Landweber iteration to solve F = R * G for G."""
    xp = _xp(use_gpu)

    F_in = xp.asarray(F_in)
    R_in = xp.asarray(R_in)

    F_max = xp.max(xp.abs(F_in))
    R_max = xp.max(xp.abs(R_in))
    if normalize:
        F_in = F_in / F_max
        R_in = R_in / R_max

    if F_in.shape != R_in.shape:
        raise ValueError("F_in and R_in must have identical shape.")

    F = xp.fft.fftshift(xp.fft.fft2(F_in))
    R = xp.fft.fftshift(xp.fft.fft2(R_in))
    R_star = xp.conj(R).T

    if G is None:
        G_temp = xp.zeros_like(F, dtype=F.dtype)
    else:
        G_temp = xp.array(G, dtype=F.dtype, copy=True)
        if G_temp.shape != F.shape:
            raise ValueError("G must have the same shape as F_in.")

    G_out = G_temp.copy()
    deviation = np.zeros(N, dtype=float)
    residual = xp.empty_like(F)

    X = np.asarray(X)
    Y = np.asarray(Y)
    dx = _grid_spacing(X)
    dy = _grid_spacing(Y)
    ny, nx = F.shape
    kx, ky = _cached_frequency_grids(nx, ny, dx, dy)

    if plot:
        plot_points = set(np.floor(np.linspace(1, N, 100)).astype(int))
    else:
        plot_points = None

    iterations = 0

    for kk in range(1, N + 1):
        gradient = xp.zeros_like(G_temp)

        # compute proper Landweber gradient
        for Fi, Ri, Ri_star in zip(F, R, R_star):
            residual = Ri * G_temp - Fi
            gradient += Ri_star * residual

        dev_temp = _as_float(xp.sum(xp.abs(gradient)))

        G_temp -= omega * gradient

        if kk > 1:
            previous_dev = deviation[kk - 2]
            if dev_temp < previous_dev:
                G_out = G_temp.copy()
                if previous_dev != 0:
                    diff_temp = (previous_dev - dev_temp) / previous_dev
                else:
                    diff_temp = np.inf
                if diff_temp < 0.05:
                    omega = 1.2 * omega
            else:
                omega = 0.2 * omega

        if plot and kk in plot_points:
            plt.figure("Landweber Iteration Progress")
            plt.clf()
            plt.semilogy(np.arange(1, kk + 1), deviation[:kk], ".r")
            plt.title("Find G=F*R^{-1}")
            if np.isfinite(prec_min):
                plt.semilogy(np.arange(1, N + 1), np.full(N, prec_min), "b--")
            plt.grid(True)
            plt.xlim(0, N)
            plt.draw()
            plt.pause(0.001)
        
        if print_iteration and kk % 500 == 0:
            print(f"Iteration {kk}/{N}, Deviation: {dev_temp:.4e}, Omega: {omega:.2e}")

        iterations = kk

        if np.isfinite(prec_min) and dev_temp <= prec_min:
            break

    Rconv = G_out * R
    convoluted_signal = xp.real(xp.fft.ifft2(xp.fft.ifftshift(Rconv)))
    g_shape = xp.fft.fftshift(xp.real(xp.fft.ifft2(xp.fft.ifftshift(G_out))))

    if normalize:
        # Rescale Gshape back to physical units
        g_shape *= F_max / R_max

    return {
        "G_final": _to_numpy(G_temp),
        "G": _to_numpy(G_out),
        "Gshape": _to_numpy(g_shape),
        "kx": kx,
        "ky": ky,
        "Rconv": _to_numpy(Rconv),
        "ConvolutedSignal": _to_numpy(convoluted_signal),
        "deviation": deviation,
        "devFinal": deviation[iterations - 1] if iterations else np.nan,
    }


def c_lim_max(map_array):
    map_array = np.asarray(map_array)
    mmax = np.max(map_array)
    mmin = np.min(map_array)
    if mmax > abs(mmin):
        return np.array([-mmax, mmax])
    return np.array([mmin, -mmin])
