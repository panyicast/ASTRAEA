"""Non-singular Pines normalized spherical harmonics gravity evaluator (km, s)."""

from __future__ import annotations

import json
import math
import pathlib
import threading
import numpy as np


class SphericalHarmonicsGravity:
    """Evaluates non-singular Cartesian spherical harmonic gravitational potential & acceleration."""

    def __init__(
        self,
        gm_km3_s2: float,
        r_ref_km: float,
        C: np.ndarray,
        S: np.ndarray,
        max_degree: int,
    ) -> None:
        self.gm = float(gm_km3_s2)
        self.r_ref = float(r_ref_km)
        self.C = np.asarray(C, dtype=float)
        self.S = np.asarray(S, dtype=float)
        self.max_degree = min(int(max_degree), self.C.shape[0] - 1)

        # Precompute recursion coefficients alpha_{n,m}, beta_{n,m} and diagonal factors
        nmax = self.max_degree
        self._diag = np.zeros(nmax + 1, dtype=float)
        self._diag[0] = 1.0
        if nmax >= 1:
            self._diag[1] = math.sqrt(3.0)
        for m in range(2, nmax + 1):
            self._diag[m] = math.sqrt((2 * m + 1) / (2 * m))

        self._subdiag = np.zeros(nmax + 1, dtype=float)
        for m in range(0, nmax):
            self._subdiag[m] = math.sqrt(2 * m + 3)

        self._alpha = np.zeros((nmax + 1, nmax + 1), dtype=float)
        self._beta = np.zeros((nmax + 1, nmax + 1), dtype=float)
        for m in range(0, nmax + 1):
            for n in range(m + 2, nmax + 1):
                denom = (n - m) * (n + m)
                self._alpha[n, m] = math.sqrt(((2 * n + 1) * (2 * n - 1)) / denom)
                self._beta[n, m] = math.sqrt(
                    ((2 * n + 1) * (n - m - 1) * (n + m - 1)) / ((2 * n - 3) * denom)
                )
        # Native Python float lists for fast scalar indexing in CPython hot loops
        self._C_l = self.C.tolist()
        self._S_l = self.S.tolist()
        self._diag_l = self._diag.tolist()
        self._subdiag_l = self._subdiag.tolist()
        self._alpha_l = self._alpha.tolist()
        self._beta_l = self._beta.tolist()
        # Thread-local mutable workspace buffers (zero per-call allocation, thread-safe)
        self._tls = threading.local()

    def _get_workspace(self) -> tuple[list[float], list[float], list[list[float]], list[list[float]]]:
        ws = getattr(self._tls, "ws", None)
        if ws is None:
            nmax = self.max_degree
            ws = (
                [0.0] * (nmax + 1),
                [0.0] * (nmax + 1),
                [[0.0] * (nmax + 1) for _ in range(nmax + 1)],
                [[0.0] * (nmax + 1) for _ in range(nmax + 1)],
            )
            self._tls.ws = ws
        return ws

    @staticmethod
    def _smooth_fade(ratio: float, r_start: float, r_end: float) -> float:
        """C1-smooth Hermite step from 1.0 (ratio <= r_start) to 0.0 (ratio >= r_end)."""
        if ratio <= r_start:
            return 1.0
        if ratio >= r_end:
            return 0.0
        x = (ratio - r_start) / (r_end - r_start)
        return 1.0 - x * x * (3.0 - 2.0 * x)

    @staticmethod
    def _smooth_fade_and_deriv(ratio: float, r_start: float, r_end: float) -> tuple[float, float]:
        """Return (w, dw/d(ratio)) for the C1-smooth Hermite fade."""
        if ratio <= r_start:
            return 1.0, 0.0
        if ratio >= r_end:
            return 0.0, 0.0
        span = r_end - r_start
        x = (ratio - r_start) / span
        return 1.0 - x * x * (3.0 - 2.0 * x), (-6.0 * x * (1.0 - x)) / span

    @classmethod
    def from_json(cls, path: str | pathlib.Path, max_degree: int | None = None) -> "SphericalHarmonicsGravity":
        data = json.loads(pathlib.Path(path).read_text(encoding="utf-8"))
        deg = int(data["max_degree"]) if max_degree is None else min(int(max_degree), int(data["max_degree"]))
        return cls(
            gm_km3_s2=float(data["gm_km3_s2"]),
            r_ref_km=float(data["r_ref_km"]),
            C=np.asarray(data["C"], dtype=float),
            S=np.asarray(data["S"], dtype=float),
            max_degree=deg,
        )

    def effective_degree(self, r_mag: float, requested_degree: int | None = None) -> int:
        """Distance-adaptive degree truncation for high efficiency in cislunar transfers."""
        cap = self.max_degree if requested_degree is None else min(int(requested_degree), self.max_degree)
        ratio = r_mag / self.r_ref
        if ratio < 0.99:
            return 0
        if ratio <= 12.0:
            return cap
        if ratio <= 30.0:
            return min(cap, 2)
        return 0

    def potential_and_accel_perturbation(
        self,
        pos_bf_km: np.ndarray,
        degree_limit: int | None = None,
        adaptive: bool = True,
    ) -> tuple[float, np.ndarray]:
        """Compute nonspherical perturbation potential U_pert (km^2/s^2) and acceleration (km/s^2).

        Excludes the central monopole (n=0) term. Valid everywhere including exact poles (x=0, y=0).
        """
        x, y, z = float(pos_bf_km[0]), float(pos_bf_km[1]), float(pos_bf_km[2])
        r = math.sqrt(x * x + y * y + z * z)
        # Unconditional Brillouin-sphere divergence guard (prevents (R_ref/r)^n blow-up during trial impacts)
        if r < 0.99 * self.r_ref:
            return 0.0, np.zeros(3, dtype=float)

        nmax = (
            self.effective_degree(r, degree_limit)
            if adaptive
            else (self.max_degree if degree_limit is None else min(int(degree_limit), self.max_degree))
        )
        if nmax < 2:
            return 0.0, np.zeros(3, dtype=float)

        inv_r = 1.0 / r
        s = x * inv_r
        t = y * inv_r
        u = z * inv_r
        rho = self.r_ref * inv_r

        # Reuse thread-local preallocated native Python list workspaces
        R, I, A, dA = self._get_workspace()
        R[0] = 1.0
        I[0] = 0.0
        for m in range(1, nmax + 1):
            rm1 = R[m - 1]
            im1 = I[m - 1]
            R[m] = s * rm1 - t * im1
            I[m] = s * im1 + t * rm1

        # Derived normalized Legendre polynomials A[n][m](u) and dA/du
        diag = self._diag_l
        subdiag = self._subdiag_l
        alpha_m = self._alpha_l
        beta_m = self._beta_l
        A[0][0] = 1.0
        dA[0][0] = 0.0
        for m in range(0, nmax + 1):
            if m >= 1:
                A[m][m] = diag[m] * A[m - 1][m - 1]
                dA[m][m] = 0.0
            if m + 1 <= nmax:
                sd = subdiag[m]
                amm = A[m][m]
                A[m + 1][m] = sd * u * amm
                dA[m + 1][m] = sd * amm
            for n in range(m + 2, nmax + 1):
                alpha = alpha_m[n][m]
                beta = beta_m[n][m]
                an1 = A[n - 1][m]
                an2 = A[n - 2][m]
                A[n][m] = alpha * u * an1 - beta * an2
                dA[n][m] = alpha * (an1 + u * dA[n - 1][m]) - beta * dA[n - 2][m]

        mu_over_r = self.gm * inv_r
        rho_n = rho  # rho^1
        u_sum = 0.0
        a1 = 0.0
        a2 = 0.0
        a3 = 0.0
        a4 = 0.0

        C = self._C_l
        S = self._S_l
        if adaptive:
            ratio = r / self.r_ref
            w_j2, dw_j2_dratio = self._smooth_fade_and_deriv(ratio, 26.0, 30.0)
            w_hi, dw_hi_dratio = self._smooth_fade_and_deriv(ratio, 10.0, 12.0)
            dw_j2_dr = dw_j2_dratio / self.r_ref
            dw_hi_dr = dw_hi_dratio / self.r_ref
        else:
            w_j2 = 1.0
            w_hi = 1.0
            dw_j2_dr = 0.0
            dw_hi_dr = 0.0

        fade_rad_sum = 0.0
        for n in range(2, nmax + 1):
            rho_n *= rho  # rho^n
            if n == 2:
                w_n = w_j2
                dw_n_dr = dw_j2_dr
            else:
                w_n = w_hi
                dw_n_dr = dw_hi_dr
            if w_n <= 0.0 and dw_n_dr == 0.0:
                continue
            rho_eff = rho_n * w_n
            Cn = C[n]
            Sn = S[n]
            An = A[n]
            dAn = dA[n]

            # m = 0
            c0 = Cn[0]
            sum_d = An[0] * c0
            sum_du = dAn[0] * c0
            sum_e = 0.0
            sum_f = 0.0

            # m = 1..n
            for m in range(1, n + 1):
                cnm = Cn[m]
                snm = Sn[m]
                rm1 = R[m - 1]
                im1 = I[m - 1]
                d_nm = cnm * R[m] + snm * I[m]
                e_nm = cnm * rm1 + snm * im1
                f_nm = snm * rm1 - cnm * im1
                anm = An[m]
                sum_d += anm * d_nm
                sum_du += dAn[m] * d_nm
                m_anm = m * anm
                sum_e += m_anm * e_nm
                sum_f += m_anm * f_nm

            u_sum += rho_eff * sum_d
            if dw_n_dr != 0.0:
                fade_rad_sum += dw_n_dr * rho_n * sum_d
            a1 += rho_eff * sum_e
            a2 += rho_eff * sum_f
            a3 += rho_eff * sum_du
            a4 += (n + 1) * rho_eff * sum_d

        u_pert = mu_over_r * u_sum
        a1 *= mu_over_r
        a2 *= mu_over_r
        a3 *= mu_over_r
        a4 *= mu_over_r

        dot = s * a1 + t * a2 + u * a3 + a4
        fade_rad = mu_over_r * fade_rad_sum
        ax = (a1 - s * dot) * inv_r + s * fade_rad
        ay = (a2 - t * dot) * inv_r + t * fade_rad
        az = (a3 - u * dot) * inv_r + u * fade_rad
        return u_pert, np.array([ax, ay, az], dtype=float)

    def accel_perturbation(
        self,
        pos_bf_km: np.ndarray,
        degree_limit: int | None = None,
        adaptive: bool = True,
    ) -> np.ndarray:
        """Return nonspherical perturbation acceleration (km/s^2) in body-fixed coordinates."""
        _, acc = self.potential_and_accel_perturbation(pos_bf_km, degree_limit=degree_limit, adaptive=adaptive)
        return acc
