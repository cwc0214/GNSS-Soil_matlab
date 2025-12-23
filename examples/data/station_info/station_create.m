% ===============================
% Station configuration parameters
% ===============================

azi_lim = [0, 220];                          % double
azi_mask = [NaN, NaN];                       % double
elv_lim = [5, 30];                           % double

sta_asl = 2;                                % double
sta_lat = 34.147;                            % double
sta_lon = -103.407;                          % double

station_belong = 'USA';                      % char
station_name   = 'p038';                     % char

staxyz = [-1225471.8084, ...
          -5141071.4857, ...
           3560657.2355];                    % double

tide_range = [-2, 2.5];                      % double

% ===============================
% Save to MAT file
% ===============================
save('station_config.mat', ...
     'azi_lim', 'azi_mask', 'elv_lim', ...
     'sta_asl', 'sta_lat', 'sta_lon', ...
     'station_belong', 'station_name', ...
     'staxyz', 'tide_range');
