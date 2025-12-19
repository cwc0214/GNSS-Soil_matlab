% ===============================
% Station configuration parameters
% ===============================

azi_lim = [0, 220];                          % double
azi_mask = [NaN, NaN];                       % double
elv_lim = [5, 15];                           % double

sta_asl = 2;                                % double
sta_lat = 38.422;                            % double
sta_lon = -105.105;                          % double

station_belong = 'USA';                      % char
station_name   = 'p037';                     % char

staxyz = [-1304151.8558, ...
          -4831831.4094, ...
           3943232.9982];                    % double

tide_range = [-2, 2.5];                      % double

% ===============================
% Save to MAT file
% ===============================
save('station_config.mat', ...
     'azi_lim', 'azi_mask', 'elv_lim', ...
     'sta_asl', 'sta_lat', 'sta_lon', ...
     'station_belong', 'station_name', ...
     'staxyz', 'tide_range');
