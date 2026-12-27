function [Az,El,rho] = geostat_azel(theta_e, phi_e, phi_s, hemisphere)

% Computes look angles from input lat/lon to geostationay satellite.
%
% Inputs: 
%   theta_e -       Observer latitude (eg. 39.0 N)
%   phi_e -         Observer longitude (east positive, eg. -110.0)
%   phi_s -         satellite longitude (east positive, eg. -119.0) 
%   hemisphere -    not used, kept so older scripts still run
%
% Ouputs:
%   az -        Satellite azimuth from observer position
%   el -        Satellite elevation from observer position
%   rho -       range to satellite from observer position
%
% Author: ohmdsp
%-------------------------------------------------------------------------

%-Constants
R = 6378.137;                % equitorial radius of the earth (km) - WGS84
rs = 42200;                  % mean radius of geostationary orbit (km)

%-Compute difference in satellite and observer longitude
phi_se = phi_s - phi_e;    

%-Compute satellite azimuth and elevation from specified earth station using
%-Richharia's equations (Satellite Communication Systems, 2nd ed., M. Richharia) 
delta = 0;                  % declination (or inclination)
eta_s = asind( sind(delta)*sind(theta_e) + cosd(delta)*cosd(theta_e)*cosd(phi_se) );
El = atand( (sind(eta_s) - R/rs)/cosd(eta_s) );

%-atan2 gives the correct quadrant in both hemispheres
Az = mod(atan2( sind(phi_se), -sind(theta_e)*cosd(phi_se) )*180/pi, 360);
   
%-Compute range from observer to satellite
rho = sqrt( rs^2 - R^2*cosd(El)^2 ) - R*sind(El);