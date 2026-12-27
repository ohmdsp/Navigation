function [dist_km, dist_mile] = great_circle(lat1, lon1, lat2, lon2)

% Computes the great circle distance between two lat/lon positions on
% surface of the earth.
%
% Inputs: 
%   lat1 -          position 1 latitude 
%   lon1 -          position 1 longitude
%   lat2 -          position 2 latitude 
%   lon2 -          position 2 longitude
%
% Ouputs:
%   dist_km -       great circle distance in kilometers
%   dist_mile -     great circle distance in miles 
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

%-Compute angle between the vectors, then the distance
% (atan2 stays accurate when the two points are close together)
theta_c = atan2(norm(cross(A,B)), dot(A,B));

dist_km = R*theta_c;
dist_mile = R*theta_c * .621371;
