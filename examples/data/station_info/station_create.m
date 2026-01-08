% ===============================
% Station configuration parameters
% ===============================

azi_lim = [0, 180];                          % double
azi_mask = [NaN, NaN];                       % double
elv_lim = [5, 15];                           % double

sta_asl = 2;                                % double
sta_lat =  23.3217;                            % double
sta_lon = 104.2030;                          % double

station_belong = 'USA';                      % char
station_name   = 'YOU4';                     % char

staxyz = [-1438147.8520, ...
          5682240.1114, ...
           2510042.7436];                    % double

tide_range = [-2, 2.5];                      % double

% ===============================
% Save to MAT file
% ===============================
save('station_config.mat', ...
     'azi_lim', 'azi_mask', 'elv_lim', ...
     'sta_asl', 'sta_lat', 'sta_lon', ...
     'station_belong', 'station_name', ...
     'staxyz', 'tide_range');
