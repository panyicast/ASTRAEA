###Pioneer 11 Trajectory Bundle

####Pioneer 11 Trajectory in Heliocentric Coordinates Data Collection

    START_TIME                     = 1973-04-06T00:00:00
    STOP_TIME                      = 1990-01-01T23:59:59
    PRODUCER_FULL_NAME             = John F. Cooper

#####References:

Lozier, D. W., Technical coordination memorandum, DPTRAJ inputs for the Pioneer 11
NSSDC trajectory ephemeris archive, NASA-ARC, Pioneer Missions Office, SFP:244-14/2-003, Jan. 1992.

***

####Collection Overview

This collection contains Pioneer 11 trajectory interplanetary heliocentric
and planetocentric coordinates for cruise, Jupiter and Saturn planetary encounter from
1973-04-06 to 1990-01-01.

####Parameter format:

      YYYY FDOY HRANGP SECLAT SECLON HELLAT HELLON HILLON REARSC

|---------|------------------------------------------------------------------------------|
|YYYY     |4-digit year                                                                  |
|FDOY     |Fractional day of year (1.5 = Jan. 1 at 1200 SCUT)                            |
|HRANGP   |Distance from Sun to spacecraft in km                                         |
|SECLAT   |Solar ecliptic latitude of spacecraft with respect to true-of-date Ecliptic   |
|SECLON   |Solar ecliptic longitude of spacecraft with respect to true-of-date Ecliptic  |
|HELLAT   |Heliographic latitude of spacecraft                                           |
|HELLON   |Heliographic longitude of spacecraft                                          |
|HILLON   |Heliographic inertial longitude of spacecraft with respect to direction of zero heliographic longitude on 1 Jan. 1854 at 1200 UT|
|REARSC   |Distance from Earth to spacecraft in AU (used to calculate Earth Received Time - UT) |

####Data Source:

   10/18/95: The previous data for 1990 have been changed slightly, and the
             data after that are provided monthly instead of daily as before.
             This is expected to be the final definitive trajectory collection
             for the Pioneer 11 mission.
