% ECEF XYZ (meters)
X = -1438147.8520;
Y =  5682240.1114;
Z =  2510042.7436;

% WGS84 parameters
a = 6378137.0;                 % semi-major axis
f = 1 / 298.257223563;         
e2 = 2*f - f^2;                % first eccentricity squared

% Longitude
lon = atan2(Y, X);

% Iterative computation of latitude
p = sqrt(X^2 + Y^2);
lat = atan2(Z, p*(1 - e2));    % initial value

for i = 1:10
    N = a / sqrt(1 - e2*sin(lat)^2);
    h = p / cos(lat) - N;
    lat = atan2(Z, p*(1 - e2*N/(N+h)));
end

% Convert to degrees
lat_deg = rad2deg(lat);
lon_deg = rad2deg(lon);

fprintf('Latitude  = %.8f°\n', lat_deg);
fprintf('Longitude = %.8f°\n', lon_deg);
fprintf('Height    = %.3f m\n', h);
