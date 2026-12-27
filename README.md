# Navigation

MATLAB code for navigation concepts: great circles, celestial navigation, satellite look angles, and position fixing. Everything also runs in GNU Octave.

The code goes with a series of posts at [ohmdsp.github.io](https://ohmdsp.github.io/). Latitudes are positive north, longitudes are positive east, and all angles are in degrees unless noted. Most of the code assumes a spherical Earth, so it is for learning and not for real navigation.

| File | What it does |
| --- | --- |
| `great_small_circles.m` | Great circle distance and heading, small circles, and a fix from two circles of position |
| `great_circle.m` | Great circle distance between two positions |
| `range_and_bearing.m` | Great circle range and starting bearing |
| `newtons_method.m` | Newton's method for one equation, two circles on a flat map, and two stars |
| `Newtons_Demo.m` | Newton's method for the intersection of two circles |
| `star_fix.m` | Position of a moving ship from three stars, using Newton's method with least squares |
| `celestNav.m` | Position from three star sights taken on a moving ship |
| `lunar_distance.m` | Greenwich time and longitude from the angle between the Moon and a star |
| `star_azel.m` | Azimuth and elevation of a star |
| `calcHCZ.m` | Star elevation and azimuth from declination and local hour angle |
| `calc_GHA_Aries.m` | Greenwich hour angle of Aries for a date and time |
| `geostat_azel.m` | Azimuth, elevation, and range to a geostationary satellite |
| `tv_satellite_fix.m` | Position from the elevation of two TV satellites, treating them like stars |
| `position_geostat.m` | Position from azimuth and elevation of geostationary satellites, using least squares |
| `position_geostat_newtons.m` | Position from the elevation of two geostationary satellites, using Newton's method |
| `gps_fix.m` | GPS position and clock error from four satellites, using Newton's method |
| `gps_azel.m` | Azimuth, elevation, and range to a GPS satellite from almanac data |
| `orbit_height.m` | Orbit height and radius from the orbit period |
| `orbit_view.m` | Area of the Earth that a satellite can see |
