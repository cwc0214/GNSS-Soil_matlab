function [slvlr,lspy,cnt] = analyze(app,SNRdata,ahgt,ahgt_bounds,band,gnss_system,hgtlim,plim,tlim ...
    ,nol1,tropd,hell ...
    ,tempsnr,templsp,cnt,ltdrun,tdatenum,doo,aa,axes_dsnr,axes_lsp,pant,tmant,eant,ah,aw,lambda,tmlim,elim,orbit_dir)

global Operation_settings
plat = Operation_settings.station_l(2);
plon = Operation_settings.station_l(1);
elv_low  = Operation_settings.elv(1);
elv_high = Operation_settings.elv(2);
slvlr = [];
lspy = [];
sinelv = sind(SNRdata(:,2));
useWavelet = strcmp(app.window_choose_2.Value, 'On');
useKar = strcmp(app.window_choose_4.Value, 'On');

SNR = sqrt(10.^(SNRdata(:,7)./10));
deln = isnan(SNR(:,1)) == 1;
SNR(deln,:) = [];
sinelv(deln,:) = [];
elv = SNRdata(:,2);
elv(deln) = [];
sord=orbit_dir;

Lcar = get_wave_length(gnss_system, band, aa);

% lack enough data
if numel(sinelv) < 5
    return
end


%% The first retrieval
hgtlim = [hgtlim(2), hgtlim(1)];
[reflh1, id, psd, pks, dsnr, f] = snr2RH_lsp(sinelv, SNR, Lcar, hell, hgtlim,useWavelet);
if isnan(pks)
    return
end

%% Trop correction
if tropd == 1
    % trop delay
    preh = reflh1(id);
    hsfc  = hell-preh;
    if hsfc < hgtlim(2) && hsfc > hgtlim(1)
        psfc = interp1(hgtlim,plim,hsfc,'linear');
        tmsfc = interp1(hgtlim,tmlim,hsfc,'linear');
        esfc = interp1(hgtlim,elim,hsfc,'linear');


        clear thetarefr
        curdt = datetime(tdatenum,'convertfrom','datenum');
        curjd = juliandate(curdt);
        for jj = 1:numel(elv)
            tau = trop_delay_tp(curjd,plat,hell,hsfc,elv(jj),pant,tmant,eant,ah,aw,lambda,psfc,tmsfc,esfc);
            thetarefr(jj) = asind( sind(elv(jj)) + 0.5*tau/preh );
        end

        sinelv = sind(thetarefr).';
        % =========================
        % 可视化：对流层对高度角的影响（仅显示，不参与反演）
        % =========================
            % figure('Name','Tropospheric Effect on Elevation Angle');
            % subplot(2,1,1)
            % plot(elv, thetarefr' - elv, '.');
            % grid on
            % xlabel('原始高度角')
            % ylabel('高度角补偿增量')
            % title('对流层精细建模高度角补偿优化')
            % 
            % subplot(2,1,2)
            % plot(elv, sind(thetarefr) - sind(elv), '.');
            % grid on
            % xlabel('Geometric elevation angle (deg)')
            % ylabel('\Delta sin(elevation)')
            % title('Change in sin(elevation)')
            % 

        

        [reflh1, id, psd, pks, dsnr, f] = snr2RH_lsp(sinelv, SNR, Lcar, hell, hgtlim,useWavelet);
        if isnan(pks)
            return
        end
    else
        thetarefr = SNRdata(:,2);
    end

elseif tropd==2
    % refraction
    preh = reflh1(id);
    hsfc = hell-preh;
    if hsfc > hgtlim(1) && hsfc < hgtlim(2)
        psfc = interp1(hgtlim,plim,hsfc,'linear');
        tsfc = interp1(hgtlim,tlim,hsfc,'linear');

        dele = (1/60) * 510 * psfc / ((9/5*tsfc+492) * 1010.16) .*cotd(elv+7.31./(elv+4.4));

        sinelv=sind(elv+dele);
        thetarefr = elv+dele;
        [reflh1, id, psd, pks, dsnr, f] = snr2RH_lsp(sinelv, SNR, Lcar, hell, hgtlim,useWavelet);
        if isnan(pks)
            return
        end
    else
        thetarefr=SNRdata(:,2);
    end
end
trop_cor = preh - reflh1(id);

% Validation
if reflh1(id) < ahgt-ahgt_bounds || reflh1(id) > ahgt+ahgt_bounds || max(psd)<4*mean(pks(1:end-1))
    nol1 = 1;
end

%% output fresnel & plot SNR
if string(app.fresnel_kml.Value) == "Yes" && nol1==0
    % currently for L1 signal, could change to L2, see function description
    fresout = [pwd,'\fresnel_kml\'];
    if ~exist(fresout, "dir")
        mkdir(fresout)
    end
    set(0,'DefaultFigureVisible', 'off');
    filename1 = googlefresnel(plat,plon,SNRdata(1,2),SNRdata(1,3),doo,fresout,reflh1(id),299792458/Lcar);
    filename2 = googlefresnel(plat,plon,SNRdata(end,2),SNRdata(end,3),doo,fresout,reflh1(id),299792458/Lcar);
    set(0,'DefaultFigureVisible', 'on');
end

if tempsnr==1 || templsp==1
    fsz = 11;      % Fontsize
    lw = 1.5;      % LineWidth
    msz = 5;       % MarkerSize
    set(0,'defaultLineLineWidth',lw);   % set the default line width to lw
    set(0,'defaultLineMarkerSize',msz); % set the default line marker size to msz
    close all
end

% SNR PLOT
if tempsnr==1 && nol1==0
    plot(axes_dsnr,asind(sinelv),dsnr,'b','linewidth',0.8);
    xlabel(axes_dsnr,'Elevation angle','interpreter','latex','fontsize',fsz)
    ylabel(axes_dsnr,'$\delta SNR$','interpreter','latex','fontsize',fsz)
    set(axes_dsnr,'ticklabelinterpreter','latex','fontsize',fsz-1)
    axis(axes_dsnr,[elv_low elv_high -50 50])
    drawnow

end
% PERIODOGRAM
if templsp==1 && nol1==0
    plot(axes_lsp,reflh1,psd,'r');
    xlabel(axes_lsp,'RH','interpreter','latex','fontsize',fsz)
    ylabel(axes_lsp,'Power','interpreter','latex','fontsize',fsz)
    set(axes_lsp,'ticklabelinterpreter','latex','fontsize',fsz-1)
    drawnow

end

cnt = cnt+1;
if ltdrun~=0
    if cnt == ltdrun
        return
    end
end

%% Save results
if nol1 == 0
    slvlr(cnt,1) = tdatenum + mean(SNRdata(:,4))/86400;       % datenum
    slvlr(cnt,2) = doo;                                       % prn
    if tropd ~= 0                                             % tan(th)/dth/dt
        %slvlr(cnt,3)=tand(mean(thetarefr(:)))/(((pi/180)*(thetarefr(end)-thetarefr(1)))...
        %    /(SNRdata(end,4)-SNRdata(1,4)));
        %clear thetarefr
        slvlr(cnt,3)=sord;
    else
        %slvlr(cnt,3)=tand(mean(SNRdata(:,2)))/(((pi/180)*(SNRdata(end,2)-SNRdata(1,2)))...
        %    /(SNRdata(end,4)-SNRdata(1,4)));
        slvlr(cnt,3)=sord;
    end
    slvlr(cnt,4)=min(SNRdata(:,2));                          % THETA MIN
    slvlr(cnt,5)=max(SNRdata(:,2));                          % THETA MAX
    slvlr(cnt,6)=nanmean(SNRdata(:,3));                      % MEAN AZI

    if nol1==0
        slvlr(cnt,7) = reflh1(id);                           % L1 slvl
        % =========================
        % 已知量
        % =========================
        A = dsnr(:);          % SNR 残差（列向量）
        d = sinelv(:);        % sin(仰角)
        h = reflh1(id);       % 反射高度
        Lcar = Lcar;          % 载波波长

        %% =========================
        % 经验初值
        %% =========================
        B0 = (max(A) - min(A))/2;  % 半振幅初值
        B0=15;
        e0 = 0;                   % 相位初值

        %% =========================
        % 是否启用 PID 初值优化
        %% =========================
        usePID = strcmp(app.window_choose_3.Value, 'On');

        if usePID
            %% =========================
            % PID 启发式初值优化
            %% =========================
            B = B0;
            e = e0;

            % PID 参数（经验即可，不影响后续收敛）
            Kp = 0.6;
            Ki = 0.05;
            Kd = 0.2;

            alphaB = 0.01;   % 振幅步长
            alphae = 0.02;   % 相位步长

            E_prev = inf;
            E_int  = 0;
            maxIter = 30;

            for k = 1:maxIter
                % 模型预测
                A_hat = B * cos((4*pi*h/Lcar).*d + e);

                % 均方误差
                E = mean((A - A_hat).^2);

                % PID 控制量
                dE = E - E_prev;
                E_int = max(min(E_int + E, 1e3), -1e3);

                u = Kp*E + Ki*E_int + Kd*dE;
                u = max(min(u, 1e3), -1e3);

                % 参数更新
                B = B - alphaB * u;
                e = e - alphae * u;

                % 物理约束
                B = max(min(B, 2*B0), 0);

                % 相位约束 [-pi, pi]
                if e > pi
                    e = e - 2*pi;
                elseif e < -pi
                    e = e + 2*pi;
                end

                E_prev = E;
            end

            x0 = [B, e];     % PID 优化后的初值

        else
            %% =========================
            % 不使用 PID：直接经验初值
            %% =========================
            x0 = [B0, e0];
        end
         %% =========================
        % 是否启用 线性 初值优化
        %% =========================
        usetd = strcmp(app.window_choose_5.Value, 'On');

        if usetd
            N = length(A);
            Y = fft(A - mean(A));        % 去掉均值
            [~, idx] = max(abs(Y(2:floor(N/2))));
            idx = idx + 1;               % 对应主频
            B0td = 2*abs(Y(idx))/N;        % 初步振幅
            phi0 = angle(Y(idx));        % 初步相位
            x0 = [B0td, phi0];
            % =========================
            % Hilbert 初值估计
            % =========================

            % A0 = A - mean(A);              % 去直流
            % omega = 4*pi*h / Lcar;         % 已知几何频率
            % 
            % z = hilbert(A0);               % 解析信号
            % phi = unwrap(angle(z));        % 瞬时相位
            % 
            % % 相位初值
            % e0_hilbert = mean(phi - omega*d);
            % 
            % % 振幅初值（可选）
            % B0_hilbert = mean(abs(z));
            % x0 = [B0_hilbert, e0_hilbert];





        else
            %% =========================
            % 不使用线性：直接经验初值
            %% =========================
            x0 = [B0, e0];
        end

        %% =========================
        % 非线性最小二乘拟合
        %% =========================
        fun = @(x,d) x(1) * cos((4*pi*h/Lcar).*d + x(2));
        options = optimoptions('lsqcurvefit','Display','off');
        [x, ~] = lsqcurvefit(fun, x0, d, A, [], [], options);

        B_nls = x(1);
        e_nls = x(2);

        %% =========================
        % SNR 周期法校正（NLS）
        %=========================
        % while e_nls >  2*pi
        %     e_nls = e_nls - 2*pi;
        % end
        % while e_nls < -2*pi
        %     e_nls = e_nls + 2*pi;
        % end
        % if B_nls < 0
        %     B_nls = -B_nls;
        %     e_nls = e_nls + pi;
        % end
        % while e_nls >  2*pi
        %     e_nls = e_nls - 2*pi;
        % end
        % while e_nls < -2*pi
        %     e_nls = e_nls + 2*pi;
        % end

        % %% =========================
        % % 新增：相位随几何变化的斜率 (phase_slope)
        % %% =========================
        % 
        % % 1. 去直流
        % A0 = A - mean(A);
        % 
        % % 2. Hilbert 获取瞬时相位
        % z  = hilbert(A0);
        % phi_inst = unwrap(angle(z));    % 瞬时相位
        % 
        % % 3. 几何变量
        % x_geo = d(:);
        % y_phi = phi_inst(:);
        % 
        % % 4. 剔除异常值
        % good = isfinite(x_geo) & isfinite(y_phi);
        % x_geo = x_geo(good);
        % y_phi = y_phi(good);
        % 
        % % 5. 平滑处理（移动平均）
        % window_len = 5; % 可调，平滑窗口大小
        % y_phi_smooth = movmean(y_phi, window_len);
        % 
        % % 6. 多段拟合取平均斜率
        % nseg = 2; % 可调，分段数量
        % seg_edges = linspace(min(x_geo), max(x_geo), nseg+1);
        % slopes = zeros(nseg,1);
        % 
        % for i = 1:nseg
        %     idx_seg = x_geo >= seg_edges(i) & x_geo < seg_edges(i+1);
        %     if sum(idx_seg) > 5
        %         p_seg = polyfit(x_geo(idx_seg), y_phi_smooth(idx_seg), 1);
        %         slopes(i) = p_seg(1);
        %     else
        %         slopes(i) = NaN;  % 段内数据不足
        %     end
        % end
        % 
        % % 7. 最终 phase_slope
        % phase_slope = nanmean(slopes);  % 平均多段斜率
        % phase_intercept = nan;          % 可选，不再使用

        % NLS 拟合值
        A_nls_fit = B_nls * cos((4*pi*h/Lcar).*d + e_nls);

        % 计算 NLS MSE
        mse_nls = mean((A - A_nls_fit).^2);


        %% =========================
        % NLS 拟合结果可视化
        % =========================

        % figure; hold on; grid on;
        % 
        % % 1. 原始 SNR 残差散点
        % scatter(d, A, 25, 'b', 'filled', ...
        %     'DisplayName', 'Observed SNR residuals');
        % 
        % % 2. 为了画平滑曲线，对 d 排序
        % [d_sort, idx] = sort(d);
        % A_fit_sort = A_nls_fit(idx);
        % 
        % % 3. 拟合曲线
        % plot(d_sort, A_fit_sort, 'r-', 'LineWidth', 2, ...
        %     'DisplayName', 'NLS fitted curve');
        % 
        % % 4. 坐标与标题
        % xlabel('sin(Elevation)');
        % ylabel('SNR Residual');
        % title(sprintf('NLS Fit: B = %.3f, e = %.3f rad, MSE = %.4e', ...
        %     B_nls, e_nls, mse_nls));
        % 
        % legend('Location','best');

%% =========================
% 使用卡尔曼滤波（EKF）拟合 dsnr（GNSS-IR 物理一致版本）
%% =========================
useKF = strcmp(app.window_choose_4.Value, 'On');   % 复用原开关

omega = 4*pi*h/Lcar;

if useKF
    %% ---------- EKF 初始化 ----------
    xk = [abs(B0); e0];                 % 状态：[振幅 B (>0); 相位 e]
    Pk = diag([0.1^2, 0.1^2]);           % 初始协方差

    F = eye(2);                         % 状态转移矩阵
    Q = diag([1e-6, 1e-6]);              % 过程噪声（控制平滑度）
    R = var(dsnr);                      % 观测噪声

    N = length(d);
    dsnr_kf_fit = zeros(N,1);

    %% ---------- EKF 递推 ----------
    for k = 1:N
        % ===== 预测 =====
        x_pred = F * xk;
        P_pred = F * Pk * F' + Q;

        % ===== 观测模型（关键：负 cos）=====
        dk = d(k);
        h_pred = - x_pred(1) * cos(omega*dk + x_pred(2));

        % ===== 雅可比矩阵 =====
        Hk = [ ...
            -cos(omega*dk + x_pred(2)), ...
             x_pred(1)*sin(omega*dk + x_pred(2)) ];

        % ===== 卡尔曼增益 =====
        S = Hk * P_pred * Hk' + R;
        K = P_pred * Hk' / S;

        % ===== 更新 =====
        xk = x_pred + K * (dsnr(k) - h_pred);
        Pk = (eye(2) - K*Hk) * P_pred;

        % ===== 强制振幅为正（物理约束）=====
        if xk(1) < 0
            xk(1) = -xk(1);
            xk(2) = xk(2) + pi;
        end

        % ===== 保存当前拟合值 =====
        dsnr_kf_fit(k) = - xk(1) * cos(omega*dk + xk(2));
    end

    %% ---------- EKF 最终参数 ----------
    B_est = xk(1);
    e_est = xk(2);

    % 相位归一化到 [-pi, pi]
    e_est = atan2(sin(e_est), cos(e_est));

    %% ---------- 用最终参数重新生成完整拟合曲线 ----------
    dsnr_kf_fit = - B_est * cos(omega*d + e_est);

    %% =========================
    % 画图：dsnr 原始点 + EKF 拟合曲线
    % =========================
    [ds, idx] = sort(d);

    figure;
    scatter(d, dsnr, 18, 'k', 'filled'); hold on;
    plot(ds, dsnr_kf_fit(idx), 'r-', 'LineWidth', 2);

    xlabel('d');
    ylabel('dsnr');
    title('dsnr 原始点与卡尔曼滤波拟合曲线（GNSS-IR）');

    legend('dsnr 原始点', '卡尔曼滤波拟合曲线', 'Location', 'best');
    grid on;

else
    fprintf('卡尔曼滤波未启用，保持原算法\n');
    B_est = B_nls;
    e_est = e_nls;
end



%%   SNR_Result_Nom采用的输出
        % 获取当前 App 类名
        appName = class(app);  % 假设 app 是你的 App 对象

        % 判断是否是指定 App
        if strcmp(appName, 'SNR_Result_NoM')
            %% =========================
            % 非线性最小二乘拟合（sin 拟合）
            %% =========================
            fun = @(x,d) x(1) * sin((4*pi*h/Lcar).*d + x(2));

            options = optimoptions('lsqcurvefit','Display','off');
            [x, ~] = lsqcurvefit(fun, x0, d, A, [], [], options);

            B_est = x(1);   % 振幅
            e_est = x(2);   % 相位（弧度）

            %% =========================
            % Python 风格相位修正
            %% =========================

            % 整周期 ±2π
            while e_est > 2*pi
                e_est = e_est - 2*pi;
            end
            while e_est < -2*pi
                e_est = e_est + 2*pi;
            end

            % 半周期处理（振幅为负）
            if B_est < 0
                B_est = -B_est;
                e_est = e_est + pi;
            end

            % 再次整周期约束 ±2π
            while e_est > 2*pi
                e_est = e_est - 2*pi;
            end
            while e_est < -2*pi
                e_est = e_est + 2*pi;
            end
        end

        %% =========================
        % 结果存储
        %% =========================
        slvlr(cnt,7) = B_est;
        slvlr(cnt,8) = e_est;
        %slvlr(cnt,8) = phase_slope;




    else
        slvlr(cnt,7) = NaN;
        slvlr(cnt,8)=Nan;
    end
    y = SNR-dsnr;
    %slvlr(cnt,8) = mean(y, 'omitnan');                       % mean mag. tSNR
    slvlr(cnt,9) = max(psd);                                  % the peak
    %slvlr(cnt,10)= var(SNR);                               % the variance
    slvlr(cnt,10)=reflh1(id);
    try
        slvlr(cnt,11:13) = double(band);
    catch
        slvlr(cnt,11:12) = double(band);
    end
    if gnss_system == "GPS"
        slvlr(cnt,14) = double('G');
    elseif gnss_system == "GLONASS"
        slvlr(cnt,14) = double('R');
    elseif gnss_system == "GALILEO"
        slvlr(cnt,14) = double('E');
    elseif gnss_system == "BDS"
        slvlr(cnt,14) = double('C');
    end
    slvlr(cnt,15) = trop_cor;

    lspy_flim = 300;
    lspy(cnt,:)=interp1(f,psd,1:1:lspy_flim);
end
end