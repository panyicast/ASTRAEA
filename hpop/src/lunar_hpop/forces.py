"""Unified High-Precision Orbit Propagator (HPOP) force model (units: km, s, kg)."""

from __future__ import annotations

from dataclasses import dataclass
import math
import numpy as np
from scipy.interpolate import PchipInterpolator

from .constants import (
    AU_KM,
    C_LIGHT,
    GM_EARTH,
    GM_JUPITER,
    GM_MARS,
    GM_MERCURY,
    GM_MOON,
    GM_NEPTUNE,
    GM_SATURN,
    GM_SUN,
    GM_URANUS,
    GM_VENUS,
    OMEGA_EARTH,
    OMEGA_MARS,
    P_SRP_1AU,
    R_EARTH,
    R_MARS,
    R_MOON,
    R_SUN,
)
from .ephemeris import DE440Ephemeris
from .gravity import SphericalHarmonicsGravity
from .time_frames import earth_rotation_matrix, mars_rotation_matrix, moon_rotation_matrix

# Piecewise exponential US76 / Vallado atmospheric density table (h0 km, rho0 kg/m^3, H km)
_ATMOS_TABLE: list[tuple[float, float, float]] = [
    (0.0, 1.225, 8.5),
    (100.0, 5.297e-7, 5.877),
    (150.0, 2.070e-9, 26.82),
    (200.0, 2.789e-10, 37.105),
    (250.0, 7.248e-11, 45.546),
    (300.0, 2.418e-11, 53.628),
    (350.0, 9.518e-12, 53.298),
    (400.0, 3.725e-12, 58.515),
    (450.0, 1.585e-12, 60.828),
    (500.0, 6.967e-13, 63.822),
    (600.0, 1.454e-13, 71.835),
    (700.0, 3.614e-14, 88.667),
    (800.0, 1.170e-14, 124.64),
    (900.0, 5.245e-15, 181.05),
    (1000.0, 3.019e-15, 268.00),
]


_ATMOS_H = np.array([row[0] for row in _ATMOS_TABLE[1:]], dtype=float)
_ATMOS_RHO = np.array([row[1] for row in _ATMOS_TABLE[1:]], dtype=float)
_LOG_RHO_INTERP = PchipInterpolator(_ATMOS_H, np.log(_ATMOS_RHO), extrapolate=True)


def exponential_atmosphere_density(alt_km: float) -> float:
    """Return smooth C1 atmospheric density (kg/m^3) for geometric altitude alt_km (< 1000 km)."""
    if alt_km >= 1000.0:
        return 0.0
    if alt_km < 100.0:
        alt_km = 100.0 - 10.0 * math.tanh((100.0 - alt_km) / 10.0)
    return float(math.exp(float(_LOG_RHO_INTERP(alt_km))))


# Mars-GRAM / NASA Mars reference atmosphere density knots (h_km, rho kg/m^3)
_MARS_ATMOS_H = np.array([0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 200.0, 250.0, 300.0], dtype=float)
_MARS_ATMOS_RHO = np.array([
    2.0e-2, 3.2e-3, 4.5e-4, 5.2e-5, 5.1e-6, 4.8e-7,
    4.2e-8, 3.8e-9, 4.5e-10, 1.5e-11, 5.0e-13, 3.0e-14,
], dtype=float)
_MARS_LOG_RHO_INTERP = PchipInterpolator(_MARS_ATMOS_H, np.log(_MARS_ATMOS_RHO), extrapolate=True)


def mars_atmosphere_density(alt_km: float) -> float:
    """Return smooth C1 Mars atmospheric density (kg/m^3) for altitude alt_km (< 300 km)."""
    if alt_km >= 300.0:
        return 0.0
    if alt_km < 0.0:
        alt_km = -5.0 * math.tanh(-alt_km / 5.0)
    return float(math.exp(float(_MARS_LOG_RHO_INTERP(alt_km))))


def _norm3(v: np.ndarray) -> float:
    return math.sqrt(float(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]))


def conical_shadow_factor(r_sc_rel_body: np.ndarray, r_sun_rel_body: np.ndarray, r_body: float) -> float:
    """Compute conical sunlight illumination factor nu in [0, 1] due to an occulting body.

    0.0 = total umbra, 1.0 = full sunlight, (0, 1) = penumbra.
    """
    d_sc = _norm3(r_sc_rel_body)
    if d_sc <= r_body:
        return 0.0
    s_vec = r_sun_rel_body - r_sc_rel_body
    d_sun = _norm3(s_vec)
    # Vector from spacecraft to body center
    b_vec = -r_sc_rel_body
    s_hat = s_vec / d_sun
    proj = float(np.dot(b_vec, s_hat))
    # If occulting body is behind the spacecraft relative to the Sun, no eclipse
    if proj <= 0.0:
        return 1.0

    # Apparent angular radii as seen from spacecraft
    sin_a = min(1.0, R_SUN / d_sun)
    sin_b = min(1.0, r_body / d_sc)
    a = math.asin(sin_a)
    b = math.asin(sin_b)

    cos_c = max(-1.0, min(1.0, float(np.dot(s_hat, b_vec / d_sc))))
    c = math.acos(cos_c)

    if c >= a + b:
        return 1.0
    if b > a and c <= b - a:
        return 0.0
    if a > b and c <= a - b:
        # Annular eclipse
        return max(0.0, 1.0 - (b * b) / (a * a))

    # Partial / penumbral overlap of two disks of angular radii a and b separated by c
    x = (c * c + a * a - b * b) / (2.0 * c)
    y = math.sqrt(max(0.0, a * a - x * x))
    area_overlap = (
        a * a * math.acos(max(-1.0, min(1.0, x / a)))
        + b * b * math.acos(max(-1.0, min(1.0, (c - x) / b)))
        - c * y
    )
    return max(0.0, min(1.0, 1.0 - area_overlap / (math.pi * a * a)))


@dataclass
class SpacecraftConfig:
    mass_kg: float = 2400.0
    dry_mass_kg: float = 1150.0
    area_m2: float = 15.0
    cr: float = 1.3
    cd: float = 2.2
    isp_s: float = 309.0
    main_thrust_n: float = 490.0
    tcm_thrust_n: float = 150.0
    tcm_isp_s: float = 295.0
    engine_name: str = "490N Bipropellant"


@dataclass
class ForceModelConfig:
    central_body: str = "earth"  # "earth" | "sun" | "mars"
    earth_degree: int = 8
    moon_degree: int = 8
    mars_degree: int = 8
    use_earth_harmonics: bool = True
    use_moon: bool = True
    use_moon_harmonics: bool = True
    use_mars_harmonics: bool = True
    use_sun_and_planets: bool = True
    use_srp: bool = True
    use_drag: bool = True
    use_mars_drag: bool = False
    use_relativity: bool = True
    adaptive_harmonics: bool = False


class HPOPForceModel:
    """Unified ICRF high-precision force model supporting Earth-, Sun-, and Mars-centered frames."""

    def __init__(
        self,
        ephemeris: DE440Ephemeris,
        earth_gravity: SphericalHarmonicsGravity,
        moon_gravity: SphericalHarmonicsGravity,
        sc_config: SpacecraftConfig | None = None,
        force_config: ForceModelConfig | None = None,
        mars_gravity: SphericalHarmonicsGravity | None = None,
    ) -> None:
        self.ephem = ephemeris
        self.earth_grav = earth_gravity
        self.moon_grav = moon_gravity
        self.mars_grav = mars_gravity
        self.sc = sc_config or SpacecraftConfig()
        self.cfg = force_config or ForceModelConfig()

    def acceleration(
        self,
        jd_tdb: float,
        r_km: np.ndarray,
        v_kms: np.ndarray,
        mass_kg: float | None = None,
    ) -> np.ndarray:
        """Compute total inertial ICRF acceleration in km/s^2 in the configured central_body frame."""
        m_kg = self.sc.mass_kg if mass_kg is None else float(mass_kg)
        cb = self.cfg.central_body.lower()
        if cb == "sun":
            return self._acceleration_sun_centered(jd_tdb, r_km, v_kms, m_kg)
        if cb == "mars":
            return self._acceleration_mars_centered(jd_tdb, r_km, v_kms, m_kg)

        r_mag = _norm3(r_km)
        inv_r3 = 1.0 / (r_mag * r_mag * r_mag)

        # 1. Earth central gravity
        acc = -GM_EARTH * inv_r3 * r_km

        # 2. Earth nonspherical harmonics
        if self.cfg.use_earth_harmonics and self.cfg.earth_degree >= 2 and (
            (not self.cfg.adaptive_harmonics) or (r_mag <= 30.0 * R_EARTH)
        ):
            r_mat_e = earth_rotation_matrix(jd_tdb)
            r_ecef = r_mat_e @ r_km
            a_ecef = self.earth_grav.accel_perturbation(
                r_ecef, degree_limit=self.cfg.earth_degree, adaptive=self.cfg.adaptive_harmonics
            )
            acc = acc + (r_mat_e.T @ a_ecef)

        # Fetch DE440s perturbing body positions (fast position-only lookup)
        if self.cfg.use_sun_and_planets or self.cfg.use_srp:
            bodies = self.ephem.all_perturbing_positions_geocentric(jd_tdb)
        elif self.cfg.use_moon:
            bodies = {"moon": self.ephem.moon_geocentric_pos(jd_tdb)}
        else:
            bodies = {}

        # 3. Moon central + nonspherical harmonics + indirect term
        if self.cfg.use_moon:
            r_moon = bodies["moon"]
            r_rel_m = r_km - r_moon
            d_sc_m = _norm3(r_rel_m)
            d_m = _norm3(r_moon)
            acc = acc - GM_MOON * (
                r_rel_m / (d_sc_m * d_sc_m * d_sc_m) + r_moon / (d_m * d_m * d_m)
            )
            if self.cfg.use_moon_harmonics and self.cfg.moon_degree >= 2 and (
                (not self.cfg.adaptive_harmonics) or (d_sc_m <= 30.0 * R_MOON)
            ):
                r_mat_m = moon_rotation_matrix(jd_tdb)
                r_m_fixed = r_mat_m @ r_rel_m
                a_m_fixed = self.moon_grav.accel_perturbation(
                    r_m_fixed, degree_limit=self.cfg.moon_degree, adaptive=self.cfg.adaptive_harmonics
                )
                acc = acc + (r_mat_m.T @ a_m_fixed)

        # 4. Sun & major planets third-body point-mass perturbations
        if self.cfg.use_sun_and_planets:
            for name, gm in (
                ("sun", GM_SUN),
                ("venus", GM_VENUS),
                ("mars", GM_MARS),
                ("jupiter", GM_JUPITER),
                ("saturn", GM_SATURN),
            ):
                r_b = bodies[name]
                r_rel = r_km - r_b
                d_sc_b = _norm3(r_rel)
                d_b = _norm3(r_b)
                acc = acc - gm * (r_rel / (d_sc_b * d_sc_b * d_sc_b) + r_b / (d_b * d_b * d_b))

        # 5. Solar Radiation Pressure (SRP) with dual Earth + Moon conical shadow
        if self.cfg.use_srp and m_kg > 0.0:
            r_sun = bodies["sun"]
            r_moon = bodies["moon"]
            r_sc_to_sun = r_sun - r_km
            d_sc_sun = _norm3(r_sc_to_sun)
            nu_earth = conical_shadow_factor(r_km, r_sun, R_EARTH)
            nu_moon = conical_shadow_factor(r_km - r_moon, r_sun - r_moon, R_MOON)
            nu = min(nu_earth, nu_moon)
            if nu > 0.0:
                # P_SRP in N/m^2 = kg/(m*s^2). (P * Cr * A / m) gives m/s^2 -> * 1e-3 for km/s^2
                p_mag_kms2 = (
                    nu
                    * P_SRP_1AU
                    * ((AU_KM / d_sc_sun) ** 2)
                    * self.sc.cr
                    * (self.sc.area_m2 / m_kg)
                    * 1e-3
                )
                # Force points away from Sun
                acc = acc - p_mag_kms2 * (r_sc_to_sun / d_sc_sun)

        # 6. Earth atmospheric drag (below 1000 km altitude)
        if self.cfg.use_drag and m_kg > 0.0:
            alt_km = r_mag - R_EARTH
            if alt_km < 1000.0:
                rho = exponential_atmosphere_density(alt_km)  # kg/m^3
                if rho > 0.0:
                    # Co-rotating atmosphere velocity in km/s: omega x r
                    v_atm = np.array([-OMEGA_EARTH * r_km[1], OMEGA_EARTH * r_km[0], 0.0], dtype=float)
                    v_rel = v_kms - v_atm  # km/s
                    v_rel_mag_kms = float(np.linalg.norm(v_rel))
                    v_rel_mag_ms = v_rel_mag_kms * 1000.0
                    # a_drag [m/s^2] = -0.5 * rho * Cd * (A/m) * |v_rel_ms| * v_rel_ms -> * 1e-3 for km/s^2
                    # Since v_rel is in km/s (= 1e-3 * v_rel_ms), factor is -0.5 * rho * Cd * (A/m) * v_rel_mag_ms * v_rel
                    factor = -0.5 * rho * self.sc.cd * (self.sc.area_m2 / m_kg) * v_rel_mag_ms
                    acc = acc + factor * v_rel

        # 7. General relativity 1PN Earth Schwarzschild correction
        if self.cfg.use_relativity:
            v2 = float(np.dot(v_kms, v_kms))
            rv = float(np.dot(r_km, v_kms))
            coef = GM_EARTH / (C_LIGHT * C_LIGHT * (r_mag**3))
            acc = acc + coef * ((4.0 * GM_EARTH / r_mag - v2) * r_km + 4.0 * rv * v_kms)

        return acc

    def _acceleration_sun_centered(
        self,
        jd_tdb: float,
        r_km: np.ndarray,
        v_kms: np.ndarray,
        m_kg: float,
    ) -> np.ndarray:
        """Heliocentric ICRF acceleration (Sun central + N-body planets + harmonics near Earth/Mars + SRP + 1PN)."""
        r_mag = _norm3(r_km)
        acc = -GM_SUN / (r_mag * r_mag * r_mag) * r_km

        if self.cfg.use_sun_and_planets:
            bodies = self.ephem.all_perturbing_positions_heliocentric(jd_tdb)
            for name, gm in (
                ("mercury", GM_MERCURY),
                ("venus", GM_VENUS),
                ("earth", GM_EARTH),
                ("moon", GM_MOON),
                ("mars", GM_MARS),
                ("jupiter", GM_JUPITER),
                ("saturn", GM_SATURN),
                ("uranus", GM_URANUS),
                ("neptune", GM_NEPTUNE),
            ):
                r_b = bodies[name]
                r_rel = r_km - r_b
                d_sc_b = _norm3(r_rel)
                d_b = _norm3(r_b)
                acc = acc - gm * (r_rel / (d_sc_b * d_sc_b * d_sc_b) + r_b / (d_b * d_b * d_b))

            # Earth nonspherical harmonics when within 30 Earth radii
            if self.cfg.use_earth_harmonics and self.cfg.earth_degree >= 2:
                r_rel_e = r_km - bodies["earth"]
                if _norm3(r_rel_e) <= 30.0 * R_EARTH:
                    r_mat_e = earth_rotation_matrix(jd_tdb)
                    a_ecef = self.earth_grav.accel_perturbation(
                        r_mat_e @ r_rel_e, degree_limit=self.cfg.earth_degree, adaptive=True
                    )
                    acc = acc + (r_mat_e.T @ a_ecef)

            # Mars nonspherical harmonics when within 30 Mars radii
            if self.cfg.use_mars_harmonics and self.mars_grav is not None and self.cfg.mars_degree >= 2:
                r_rel_m = r_km - bodies["mars"]
                if _norm3(r_rel_m) <= 30.0 * R_MARS:
                    r_mat_m = mars_rotation_matrix(jd_tdb)
                    a_mbf = self.mars_grav.accel_perturbation(
                        r_mat_m @ r_rel_m, degree_limit=self.cfg.mars_degree, adaptive=True
                    )
                    acc = acc + (r_mat_m.T @ a_mbf)
        else:
            bodies = {}

        # Solar Radiation Pressure (points radially away from Sun at origin)
        if self.cfg.use_srp and m_kg > 0.0:
            nu = 1.0
            if bodies:
                r_e = bodies["earth"]
                if _norm3(r_km - r_e) < 50.0 * R_EARTH:
                    nu = min(nu, conical_shadow_factor(r_km - r_e, -r_e, R_EARTH))
                r_m = bodies["mars"]
                if _norm3(r_km - r_m) < 50.0 * R_MARS:
                    nu = min(nu, conical_shadow_factor(r_km - r_m, -r_m, R_MARS))
            if nu > 0.0:
                p_mag_kms2 = (
                    nu
                    * P_SRP_1AU
                    * ((AU_KM / r_mag) ** 2)
                    * self.sc.cr
                    * (self.sc.area_m2 / m_kg)
                    * 1e-3
                )
                acc = acc + p_mag_kms2 * (r_km / r_mag)

        # 1PN Solar Schwarzschild general relativity
        if self.cfg.use_relativity:
            v2 = float(np.dot(v_kms, v_kms))
            rv = float(np.dot(r_km, v_kms))
            coef = GM_SUN / (C_LIGHT * C_LIGHT * (r_mag**3))
            acc = acc + coef * ((4.0 * GM_SUN / r_mag - v2) * r_km + 4.0 * rv * v_kms)

        return acc

    def _acceleration_mars_centered(
        self,
        jd_tdb: float,
        r_km: np.ndarray,
        v_kms: np.ndarray,
        m_kg: float,
    ) -> np.ndarray:
        """Mars-centered ICRF (MCI) acceleration (Mars central + GMM-3 harmonics + N-body + SRP + Mars drag + 1PN)."""
        r_mag = _norm3(r_km)
        acc = -GM_MARS / (r_mag * r_mag * r_mag) * r_km

        # Mars nonspherical spherical harmonics (Pines)
        if self.cfg.use_mars_harmonics and self.mars_grav is not None and self.cfg.mars_degree >= 2 and (
            (not self.cfg.adaptive_harmonics) or (r_mag <= 30.0 * R_MARS)
        ):
            r_mat_m = mars_rotation_matrix(jd_tdb)
            r_mbf = r_mat_m @ r_km
            a_mbf = self.mars_grav.accel_perturbation(
                r_mbf, degree_limit=self.cfg.mars_degree, adaptive=self.cfg.adaptive_harmonics
            )
            acc = acc + (r_mat_m.T @ a_mbf)

        if self.cfg.use_sun_and_planets or self.cfg.use_srp:
            bodies = self.ephem.all_perturbing_positions_mars_centered(jd_tdb)
        else:
            bodies = {}

        if self.cfg.use_sun_and_planets:
            for name, gm in (
                ("sun", GM_SUN),
                ("earth", GM_EARTH),
                ("venus", GM_VENUS),
                ("jupiter", GM_JUPITER),
                ("saturn", GM_SATURN),
            ):
                r_b = bodies[name]
                r_rel = r_km - r_b
                d_sc_b = _norm3(r_rel)
                d_b = _norm3(r_b)
                acc = acc - gm * (r_rel / (d_sc_b * d_sc_b * d_sc_b) + r_b / (d_b * d_b * d_b))

        if self.cfg.use_srp and m_kg > 0.0:
            r_sun = bodies["sun"]
            r_sc_to_sun = r_sun - r_km
            d_sc_sun = _norm3(r_sc_to_sun)
            nu_mars = conical_shadow_factor(r_km, r_sun, R_MARS)
            if nu_mars > 0.0:
                p_mag_kms2 = (
                    nu_mars
                    * P_SRP_1AU
                    * ((AU_KM / d_sc_sun) ** 2)
                    * self.sc.cr
                    * (self.sc.area_m2 / m_kg)
                    * 1e-3
                )
                acc = acc - p_mag_kms2 * (r_sc_to_sun / d_sc_sun)

        if self.cfg.use_mars_drag and m_kg > 0.0:
            alt_km = r_mag - R_MARS
            if alt_km < 300.0:
                rho = mars_atmosphere_density(alt_km)
                if rho > 0.0:
                    r_mat_m = mars_rotation_matrix(jd_tdb)
                    omega_vec = r_mat_m.T @ np.array([0.0, 0.0, OMEGA_MARS], dtype=float)
                    v_atm = np.cross(omega_vec, r_km)
                    v_rel = v_kms - v_atm
                    v_rel_mag_ms = _norm3(v_rel) * 1000.0
                    factor = -0.5 * rho * self.sc.cd * (self.sc.area_m2 / m_kg) * v_rel_mag_ms
                    acc = acc + factor * v_rel

        if self.cfg.use_relativity:
            v2 = float(np.dot(v_kms, v_kms))
            rv = float(np.dot(r_km, v_kms))
            coef = GM_MARS / (C_LIGHT * C_LIGHT * (r_mag**3))
            acc = acc + coef * ((4.0 * GM_MARS / r_mag - v2) * r_km + 4.0 * rv * v_kms)

        return acc
