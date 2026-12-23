###Pioneer 11 Trajectory Bundle

####Pioneer 11 Trajectory in Heliocentric Coordinates for 1990 - 1999 Data Collection

    START_TIME                     = 1990-01-01T00:00:00
    STOP_TIME                      = 1999-12-31T23:59:59
    PRODUCER_FULL_NAME             = John F. Cooper, R. Sardi Parthasarathy

#####References:

Lozier, D. W., Technical coordination memorandum, DPTRAJ inputs for the Pioneer 11 
NSSDC trajectory ephemeris archive, NASA-ARC, Pioneer Missions Office, SFP:244-14/2-003, Jan. 1992.

***

####Collection Overview

This collection contains Pioneer 11 Trajectory in Heliocentric Coordinates for 1990-1999 
from NSSDC's Satellite Situation Center (SSC).

Data Set Coverage (yyyy-mm-dd): 1990-01-01 to 1999-12-31

   Parameter format:

      YY DDD  RAD.AU  SECLAT  SECLON  HELLAT  HELLON  HILLON

|---------|------------------------------------------------------------------------------|
|YY       |2-digit year                                                                  |
|DDD      |Fractional day of year (1= Jan. 1)                                            |
|RAD.AU   |Heliospheric radial disance in AU                                             |
|SECLAT   |Solar ecliptic latitude in degrees                                            |
|SECLON   |Solar ecliptic longitude in degrees                                           |
|HELLAT   |Solar Heliographic latitude of spacecraft in degrees                          |
|HELLON   |Solar Heliographic longitude of spacecraft in degrees                         |
|HILLON   |Solar Heliographic inertial longitude of spacecraft indegrees with respect to ascending node of solar equator on the ecliptic|

   Data Source:

   These data were obtained from running the program HELICOOR in the public
   VMS directory NSSDCA::ANON_DIR:[ACTIVE.HELIO]. These data are based on 
   predicted trajectories calculated with the GTDS code by the NSSDC Satellite
   Situation Center and converted to solar ecliptic and heliographic 
   coordinates by the HELIOCOOR program. The HELICOOR code was written by 
   R. (Sardi) Parthasarathy. The code PIOTRJSSC added the HILLON longitude.

   Note that the solar ecliptic coordinates are given with respect to true
   equinox and ecliptic of date. The solar ascending node was located at
   ecliptic longitude +74.367 degrees as of 1 Jan. 1900 at 1200 UT; this
   longitude increases by 1.4 degrees/century.
