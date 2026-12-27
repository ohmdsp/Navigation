function [sqmview, sqmlview, coverage, N] = orbit_view(height)

% Compute approximate satellite visibility on ground in square miles 
% base on orbit height.
%
% Inputs: 
%   height       -   Height of orbit (km)
%   
% Ouputs:
%   sqmview     -   Approximate visibility in square km
%   sqmlview    -   Approximate visibility in square miles
%   coverage    -   Approximate % coverage of earth by single satellite
%   N           -   Lower limit on satellites needed to cover entire earth 
%
% Author: ohmdsp
%-------------------------------------------------------------------------

%-Constants
Re = 6378.137;          % equitorial radius of the earth (km) - WGS84

%-Compute view area (spherical cap out to the horizon)
theta = acos(Re/(Re + height));              % angle from satellite point to horizon
sqmview = 2*pi*Re^2*(1 - cos(theta));        % footprint in square km
sqmlview = sqmview / 1.609344^2;             % footprint in square miles

%-Compute % coverage of earth surface by one satellite
R_area = 4*pi*Re^2;      % square km
coverage = sqmview/R_area * 100;     % percentage of earth coverage 

%-Lower limit on the number of satellites needed to cover the entire earth
% (footprints must overlap, so the real number is larger)
N = ceil(100/coverage);
