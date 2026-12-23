"""Physical and astronomical constants for the unified Lunar HPOP (units: km, s, kg)."""

from __future__ import annotations

# Gravitational parameters (DE440 / IAU 2015, km^3 / s^2)
GM_EARTH = 398600.435507
GM_MOON = 4902.800118
GM_SUN = 132712440041.27942
GM_MERCURY = 22031.868551
GM_VENUS = 324858.592000
GM_MARS = 42828.375816
GM_JUPITER = 126712764.100000
GM_SATURN = 37940584.841800
GM_URANUS = 5794556.400000
GM_NEPTUNE = 6836527.100580

# Reference radii (km)
R_EARTH = 6378.1363
R_MOON = 1737.4
R_MERCURY = 2439.7
R_VENUS = 6051.8
R_MARS = 3396.19
R_MARS_MEAN = 3389.5
# Oblate ellipsoid flattening coefficients (WGS-84 / IAU 2015)
F_EARTH = 1.0 / 298.257223563
F_MARS = (3396.19 - 3376.20) / 3396.19
R_JUPITER = 71492.0
R_SATURN = 60268.0
R_URANUS = 25559.0
R_NEPTUNE = 24764.0
R_PLUTO = 1188.3
R_SUN = 695700.0

# Speed of light (km/s), Astronomical Unit (km), standard gravity (km/s^2)
C_LIGHT = 299792.458
AU_KM = 149597870.7
G0_KM_S2 = 9.80665e-3

# Solar radiation pressure at 1 AU (N/m^2 = kg / (m * s^2))
P_SRP_1AU = 4.56e-6

# Planetary J2 oblateness coefficients (HgM005 / MGNP180U)
J2_MERCURY = 5.032e-5
J2_VENUS = 4.458e-6

# Sidereal rotation rates (rad/s)
OMEGA_EARTH = 7.292115146706979e-5
OMEGA_MARS = 7.088218127178316e-5
OMEGA_MERCURY = 1.2400134412426198e-6
OMEGA_VENUS = -2.9923691869737844e-7  # retrograde rotation

# Time constants
SECONDS_PER_DAY = 86400.0
MARS_SOL_SEC = 88775.244
JD_J2000 = 2451545.0
TT_MINUS_TAI = 32.184

# System characteristic values
MOON_SOI_APPROX_KM = 66183.0
MERCURY_SOI_APPROX_KM = 112000.0
VENUS_SOI_APPROX_KM = 616000.0
MARS_SOI_APPROX_KM = 577000.0
