% position_geostat_newtons.m
%
% Find position from azimuth and elevation observations for two or more
% geostationary satellites using Newtons Method.
%
% Author: ohmdsp
% -----------------------------------------------------
clear all;close all;clc

%-Constants
R = 6378.137;                % equitorial radius of the earth (km) - WGS84
rs = 42200;                  % mean radius of geostationary orbit (km)

%-True position (Washington Monument)
lat = 38.8895;
lon = -77.0353;

phi_s = [-115; -27.5];       % satellite longitudes (degrees, east positive)

%-Simulated elevation measurements (degrees)
[~, elev_1] = geostat_azel(lat, lon, phi_s(1), 1);
[~, elev_2] = geostat_azel(lat, lon, phi_s(2), 1);
meas = tand([elev_1; elev_2]);

%-Starting coordinates (Assumed Position)
X = [41; -75];               % latitude, longitude (degrees)

%-Start iteration
for i = 1:10

    %-Predicted tangent of elevation (geo satellite declination = 0)
    d = phi_s - X(2);
    s = cosd(X(1))*cosd(d);              % sin(eta_s)
    c = sqrt(1 - s.^2);                  % cos(eta_s)
    tanEl = (s - R/rs)./c;

    %-Jacobian matrix, d(tanEl)/d(lat) and d(tanEl)/d(lon), per radian
    g = (1 + tanEl.*s./c)./c;
    J = [-g.*sind(X(1)).*cosd(d), g.*cosd(X(1)).*sind(d)];

    %-Solve for the step and convert it from radians to degrees
    DeltaX = J\(meas - tanEl)*180/pi;
    X = X + DeltaX;
    fprintf('%2d   latitude %9.5f   longitude %10.5f\n', i, X);

    if norm(DeltaX) < 1e-6, break; end
end
