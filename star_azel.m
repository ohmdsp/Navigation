% Script - star_azel.m
% Computes look angles from input lat/lon to a star using data from
% the nautical almanac for given data and time.
%
% Inputs: 
%   lat -           Observer latitude (eg. 39.0 N)
%   lon -           Observer longitude (east positive, eg. -77.0)
%   SHA -           Sidereal hour angle (degrees west of vernal equinox)
%   dec -           declination (degrees north/south of celestial equator)
%   GHA_Aries -     Greenwich Mean Hour Angle for Aries
%
% Ouputs:
%   az -        azimuth to star from observer position
%   el -        elevation to star from observer position
%
% Author: ohmdsp
%-------------------------------------------------------------------------
 
% Example: Lone Tree, Colorado at 04:00:00 (UT) October 14th, 2020.
lat = 39.54;             % earth observer latitude
lon = -104.90;            % earth observer longitude  
yyyy = 2020;
mm = 10;
dd = 14;
HH = 4;
MM = 0;
SS = 00;

%-Example: Star is Vega, Convert data to decimal degrees 
SHA = 80 + 35.6/60;
dec = 38 + 48.5/60;
GHA_Aries = calc_GHA_Aries(yyyy,mm,dd,HH,MM,SS);

%-Compute Azimuth and Elevation angles from location to celestial object
GHA = GHA_Aries + SHA;
LHA = GHA + lon;   
%-Add or subtract multiples of 360 to get in range of 0 - 360
while LHA > 360
    LHA = LHA-360;
end
while LHA < 0 
    LHA = LHA + 360;
end

[Hc,Z] = calcHCZ(dec,lat,LHA);
Az = Z
El = Hc


