###Pioneer 10 Trajectory Bundle

####Pioneer 10 Trajectory Light Time Data Collection

    PDS3 DATA_SET_ID               = P11-J-POS-6-LIGHT-TIME-V1.0
    START_TIME                     = 1973-04-06T00:00:00
    STOP_TIME                      = 1992-12-31T23:59:59
    PRODUCER_FULL_NAME             = John F. Cooper
#####References:

Lozier, D. W., Technical coordination memorandum, DPTRAJ inputs for the Pioneer 11
NSSDC trajectory ephemeris archive, NASA-ARC, Pioneer Missions Office, SFP:244-14/2-003, Jan. 1992.

***

####Collection Overview

This collection contains one-way time delay data at daily intervals 
for radio signal to travel between the Earth and Pioneer 11 for the years
1973 to 1992. These data cover additional dates that include 1973-04-06 to 1974-11-03
and 1975-01-01 to 1992-12-31.

####Parameter format:

|-------|-------------------------------------------------------------------|
| Year  | 2-digit year                                                      |
| Day   | Spacecraft day of year in format (ddd)                            |
| Hour  | Spacecraft hour of day in format (hh)                             |
| Minute| Spacecraft minute of hour in format (mm)                          |
| SC    | Spacecraft second of minute in format (ss)                        |
| Delay | One-way time delay at daily intervals for radio signal to travel between the Earth and Pioneer 11 measured in seconds|