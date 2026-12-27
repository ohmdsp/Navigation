function [range_km, range_mile, bearing_deg] = range_and_bearing(lat1, lon1, lat2, lon2)

% Computes the range and bearing between two lat/lon positions on
% surface of the earth using (1) spherical geometry solution. 
% Note: within 100nmi (1nmi = 1852 meters), can assume flat earth with 
% error less than 0.3nmi.
%
% Inputs: 
%   lat1 -          position 1 latitude 
%   lon1 -          position 1 longitude
%   lat2 -          position 2 latitude 
%   lon2 -          position 2 longitude
%
% Ouputs:
%   dist_km -       range in kilometers
%   bearing -       initial bearing along great circle measured clockwise
%                   in degrees from north
%
% Author: ohmdsp
%-------------------------------------------------------------------------

%-Constants
R = 6371;                    % mean radius of the earth (km)

%-Convert positions to ECEF coordinates
az = R*sind(lat1);
ax = R*cosd(lat1)*cosd(lon1);
ay = R*cosd(lat1)*sind(lon1);

bz = R*sind(lat2);
bx = R*cosd(lat2)*cosd(lon2);
by = R*cosd(lat2)*sind(lon2);

%-Form vectors from ECEF components
A = [ax ay az]';
B = [bx by bz]';

%-Compute angle between the vectors, then the range
% (atan2 stays accurate when the two points are close together)
theta_c = atan2(norm(cross(A,B)), dot(A,B));

range_km = R*theta_c;
range_mile = R*theta_c * .621371;

%-Compute bearing
y = sind(lon2-lon1)*cosd(lat2);
x = cosd(lat1)*sind(lat2) - sind(lat1)*cosd(lat2)*cosd(lon2-lon1);
bearing_tmp = atan2d(y,x);
bearing_deg = mod(bearing_tmp,360);
