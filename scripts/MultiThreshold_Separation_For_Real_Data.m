%% ========================================================================
%  REAL DATA MAGNETIC SEPARATION & DEPTH ESTIMATION (COMPLETE + YDir + Excel per Method)
%  Input: Excel file with columns x, y, z (magnetic field)
% ========================================================================
clc; clear; close all;

%% ---------- 1. Load Excel Data ----------
[excelFile, excelPath] = uigetfile('*.xlsx;*.xls', 'Select Excel file with x, y, z columns');
if isequal(excelFile, 0)
    error('No file selected. Exiting.');
end
data = readmatrix(fullfile(excelPath, excelFile));
x = data(:,1);
y = data(:,2);
z = data(:,3);

% Remove NaN/Inf if any
valid = isfinite(x) & isfinite(y) & isfinite(z);
x = x(valid); y = y(valid); z = z(valid);

fprintf('Loaded %d data points from: %s\n', length(x), excelFile);

%% ---------- 2. Gridding (Interpolation to regular mesh) ----------
prompt = {'Number of grid cells in X direction:', 'Number of grid cells in Y direction:'};
dlgtitle = 'Gridding Parameters';
dims = [1 35];
definput = {'200', '200'};
answer = inputdlg(prompt, dlgtitle, dims, definput);
if isempty(answer)
    Nx = 200; Ny = 200;
else
    Nx = str2double(answer{1});
    Ny = str2double(answer{2});
end

xmin = min(x); xmax = max(x);
ymin = min(y); ymax = max(y);
xg = linspace(xmin, xmax, Nx);
yg = linspace(ymin, ymax, Ny);
[Xg, Yg] = meshgrid(xg, yg);

Zg = griddata(x, y, z, Xg, Yg, 'linear');
if any(isnan(Zg(:)))
    Zg = fillmissing(Zg, 'nearest');
end

dt = Zg';  % size [Nx, Ny]  (transposed for FFT)
fprintf('Gridded data to size: %d x %d\n', Nx, Ny);
Lx = xmax - xmin;
Ly = ymax - ymin;
fprintf('Physical extent: X: %.2f m, Y: %.2f m\n', Lx, Ly);

%% ---------- 3. Remove linear trend ----------
dt_detrended = detrend2D(dt);
dt = dt_detrended;

%% ---------- 4. Create output folder ----------
timestamp = datestr(now, 'yyyy-mm-dd_HH-MM-SS');
[~, baseName, ~] = fileparts(excelFile);
mainOutDir = fullfile(excelPath, ['RealData_Results_' baseName '_' timestamp]);
mkdir(mainOutDir);
fprintf('\nOutput folder: %s\n', mainOutDir);
save(fullfile(mainOutDir, 'gridded_data.mat'), 'dt', 'xg', 'yg', 'Xg', 'Yg', 'Lx', 'Ly');

%% ---------- 5. Compute radial PSD ----------
DT = fftshift(fft2(dt));
PSD2 = abs(DT).^2;
fx = (-floor(Nx/2):ceil(Nx/2)-1) / Lx;
fy = (-floor(Ny/2):ceil(Ny/2)-1) / Ly;
[Fx, Fy] = meshgrid(fx, fy);
R = sqrt(Fx.^2 + Fy.^2);
Nr = round(min(Nx, Ny)/2);
rmax = max(R(:));
rbins = linspace(0, rmax, Nr);
rcent = 0.5 * (rbins(1:end-1) + rbins(2:end));
PSD_rad = zeros(1, Nr-1);
for k = 1:Nr-1
    mask = (R >= rbins(k)) & (R < rbins(k+1));
    vals = PSD2(mask);
    if ~isempty(vals)
        PSD_rad(k) = mean(vals);
    end
end
PSD_rad = fillmissing(PSD_rad, 'linear');
PSD_dB = 10 * log10(PSD_rad + eps);

%% ---------- 6. Define threshold methods ----------
methods = {
    '01_Kneedle',           @(r,p) kneedle_threshold(r,p);
    '02_MaxCurvature',      @(r,p) max_curvature_threshold(r,p);
    '03_BIC',               @(r,p) bic_threshold(r,p);
    '04_MDL',               @(r,p) mdl_threshold(r,p);
    '05_Otsu',              @(r,p) otsu_1d_threshold(r,p);
    '06_CumulativeEnergy95',@(r,p) cumulative_energy_threshold(r,p,0.95);
    '07_DerivativeZero',    @(r,p) derivative_zero_threshold(r,p);
    '08_KMeans',            @(r,p) kmeans_threshold(r,p);
};
nMethods = size(methods, 1);
fc_values = zeros(nMethods, 1);
results = cell(nMethods, 2);

%% ---------- 7. Run each method ----------
for m = 1:nMethods
    methodName = methods{m,1};
    thresholdFcn = methods{m,2};
    
    fc = thresholdFcn(rcent, PSD_dB);
    fc_values(m) = fc;
    
    delta = max(fc * 0.2, 1e-6);
    W = 1 ./ (1 + exp(-(R - fc)/delta));
    Regional = real(ifft2(ifftshift(DT .* (1 - W))));
    Residual  = real(ifft2(ifftshift(DT .* W)));
    results{m,1} = Regional;
    results{m,2} = Residual;
    
    subDir = fullfile(mainOutDir, methodName);
    mkdir(subDir);
    save(fullfile(subDir, 'regional.mat'), 'Regional');
    save(fullfile(subDir, 'residual.mat'), 'Residual');
    save(fullfile(subDir, 'fc.mat'), 'fc');
    
    % PSD plot (keep existing)
    figPSD = figure('Visible', 'off');
    semilogx(rcent, PSD_dB, 'b-', 'LineWidth', 2); hold on;
    y_fc = interp1(rcent, PSD_dB, fc);
    xline(fc, '--r', 'LineWidth', 2);
    plot(fc, y_fc, 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
    xlabel('Radial Frequency (cycle/m)'); ylabel('PSD (dB)');
    title(sprintf('%s : fc = %.6f', strrep(methodName,'_','\_'), fc));
    grid on;
    savefig(figPSD, fullfile(subDir, 'PSD_threshold.fig'));
    exportgraphics(figPSD, fullfile(subDir, 'PSD_threshold.png'), 'Resolution', 300);
    close(figPSD);
    
    % Separation plot with Y increasing upward (geographic)
    figSep = figure('Visible', 'off');
    subplot(1,2,1);
    imagesc(xg, yg, Regional'); axis image; colormap(jet); colorbar;
    set(gca, 'YDir', 'normal');
    title('Regional'); xlabel('X [m]'); ylabel('Y [m]');
    subplot(1,2,2);
    imagesc(xg, yg, Residual'); axis image; colormap(jet); colorbar;
    set(gca, 'YDir', 'normal');
    title('Residual'); xlabel('X [m]'); ylabel('Y [m]');
    sgtitle(strrep(methodName,'_','\_'));
    savefig(figSep, fullfile(subDir, 'Separation.fig'));
    exportgraphics(figSep, fullfile(subDir, 'Separation.png'), 'Resolution', 300);
    close(figSep);

    % ----- Export Excel file with X, Y, Original, Regional, Residual -----
    [XX, YY] = meshgrid(xg, yg);   % size Ny x Nx
    OrigZ_vec = Zg(:);              % Ny*Nx x 1, Zg is Ny x Nx
    Reg_vec = Regional';            % Regional is Nx x Ny -> transposed to Ny x Nx, then vectorized
    Reg_vec = Reg_vec(:);
    Res_vec = Residual';
    Res_vec = Res_vec(:);
    T_out = table(XX(:), YY(:), OrigZ_vec, Reg_vec, Res_vec, ...
        'VariableNames', {'X_m', 'Y_m', 'Original_nT', 'Regional_nT', 'Residual_nT'});
    excelFileOut = fullfile(subDir, [methodName '_Separated.xlsx']);
    writetable(T_out, excelFileOut);
    
    fprintf('Method %2d: %-25s  fc = %.6f  (Excel saved)\n', m, methodName, fc);
end

%% ---------- 8. Comparison plot ----------
figCmp = figure('Name', 'Threshold Comparison', 'Position', [100 100 1200 600]);
semilogx(rcent, PSD_dB, 'k-', 'LineWidth', 2); hold on;
min_fc = min(fc_values);
xlim([min_fc * 0.8, max(rcent)]);
colors = lines(nMethods);
for m = 1:nMethods
    fc = fc_values(m);
    yfc = interp1(rcent, PSD_dB, fc, 'linear', 'extrap');
    plot(fc, yfc, 'o', 'Color', colors(m,:), 'MarkerSize', 12, ...
         'MarkerFaceColor', colors(m,:), 'DisplayName', methods{m,1});
    xline(fc, '--', 'Color', colors(m,:), 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
xlabel('Radial Frequency (r) [cycle/m]'); ylabel('Power (dB)');
title('Comparison of All Threshold Detection Methods');
legend('Location', 'best', 'Interpreter', 'none');
grid on; set(gca, 'FontSize', 12);
savefig(figCmp, fullfile(mainOutDir, 'Threshold_Comparison.fig'));
exportgraphics(figCmp, fullfile(mainOutDir, 'Threshold_Comparison.png'), 'Resolution', 300);

%% ---------- 9. Save fc summary ----------
T = table((1:nMethods)', methods(:,1), fc_values, ...
    'VariableNames', {'Index', 'Method', 'fc'});
writetable(T, fullfile(mainOutDir, 'fc_summary.csv'));
disp(T);

%% ---------- 10. Depth Estimation (Spectral Slope) for All Methods ----------
fprintf('\n--- Depth Estimation via Spectral Slope for ALL Methods ---\n');
z_est_deep = zeros(nMethods, 1);
z_est_shal = zeros(nMethods, 1);
figDepthAll = figure('Name', 'Depth Estimation - All Methods', 'Position', [50 50 1600 900]);

for m = 1:nMethods
    methodName = methods{m,1};
    Regional = results{m,1};
    Residual = results{m,2};
    
    [~, rcent_reg, log_PSD_reg] = compute_radial_psd_log(Regional, Lx, Ly);
    [~, rcent_res, log_PSD_res] = compute_radial_psd_log(Residual, Lx, Ly);
    
    n_reg = length(rcent_reg);
    fit_range_reg = max(3, round(n_reg * 0.05)) : round(n_reg * 0.25);
    if length(fit_range_reg) >= 2
        p_reg = polyfit(rcent_reg(fit_range_reg), log_PSD_reg(fit_range_reg), 1);
        z_est_deep(m) = -p_reg(1) / (4 * pi);
    else
        z_est_deep(m) = NaN;
    end
    
    n_res = length(rcent_res);
    fit_range_res = round(n_res * 0.15) : round(n_res * 0.85);
    if length(fit_range_res) >= 2
        p_res = polyfit(rcent_res(fit_range_res), log_PSD_res(fit_range_res), 1);
        z_est_shal(m) = -p_res(1) / (4 * pi);
    else
        z_est_shal(m) = NaN;
    end
    
    subplot(2,4,m);
    plot(rcent_reg, log_PSD_reg, 'b-', 'LineWidth', 1); hold on;
    plot(rcent_reg(fit_range_reg), polyval(p_reg, rcent_reg(fit_range_reg)), 'r--', 'LineWidth', 1.5);
    plot(rcent_res, log_PSD_res, 'g-', 'LineWidth', 1);
    plot(rcent_res(fit_range_res), polyval(p_res, rcent_res(fit_range_res)), 'm--', 'LineWidth', 1.5);
    xlabel('r (cyc/m)'); ylabel('log(PSD)');
    title(sprintf('%s\nDeep=%.1f m, Shal=%.1f m', strrep(methodName,'_','\_'), ...
          z_est_deep(m), z_est_shal(m)), 'FontSize', 9);
    legend('Reg','Fit Reg','Res','Fit Res','Location','best','FontSize', 6);
    grid on;
end
savefig(figDepthAll, fullfile(mainOutDir, 'Depth_Slope_Fitting_AllMethods.fig'));
exportgraphics(figDepthAll, fullfile(mainOutDir, 'Depth_Slope_Fitting_AllMethods.png'), 'Resolution',300);

T_depth = table(methods(:,1), fc_values, z_est_deep, z_est_shal, ...
    'VariableNames', {'Method', 'fc', 'Est_Depth_Deep_m', 'Est_Depth_Shallow_m'});
writetable(T_depth, fullfile(mainOutDir, 'Depth_Estimates_AllMethods.csv'));
disp(T_depth);

%% ---------- 11. Bubble Depth Maps (Best Method: DerivativeZero) ----------
best_idx = 7;
fprintf('\n--- Computing Bubble Depth Maps using Method: %s ---\n', methods{best_idx,1});
Regional_best = results{best_idx, 1};
Residual_best = results{best_idx, 2};

winSize = 31; step = 5; halfWin = floor(winSize/2);
rowVec = halfWin+1 : step : Nx-halfWin;
colVec = halfWin+1 : step : Ny-halfWin;
[RR, CC] = meshgrid(rowVec, colVec);
rows = RR(:); cols = CC(:);
nPoints = length(rows);

depthVals_reg = nan(nPoints, 1);
depthVals_res = nan(nPoints, 1);
xCoords = xg(cols)';
yCoords = yg(rows)';

hWait = waitbar(0, 'Computing moving-window spectral depths...');
for idx = 1:nPoints
    i = rows(idx); j = cols(idx);
    rowRange = i-halfWin : i+halfWin;
    colRange = j-halfWin : j+halfWin;
    
    winReg = Regional_best(rowRange, colRange);
    z_reg = estimate_depth_from_window(winReg, Lx, Ly, 'low');
    if ~isnan(z_reg) && z_reg > 0 && z_reg < 10000
        depthVals_reg(idx) = z_reg;
    end
    
    winRes = Residual_best(rowRange, colRange);
    z_res = estimate_depth_from_window(winRes, Lx, Ly, 'high');
    if ~isnan(z_res) && z_res > 0 && z_res < 5000
        depthVals_res(idx) = z_res;
    end
    
    if mod(idx, 50) == 0
        waitbar(idx/nPoints, hWait);
    end
end
close(hWait);

validReg = ~isnan(depthVals_reg);
validRes = ~isnan(depthVals_res);

if any(validReg)
    figBubbleReg = figure('Name', 'Regional Depth Bubbles', 'Position', [100 100 1000 800]);
    imagesc(xg, yg, Regional_best'); axis image; colormap(jet); colorbar; hold on;
    set(gca, 'YDir', 'normal');
    scatter(xCoords(validReg), yCoords(validReg), 80, depthVals_reg(validReg), ...
        'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.5);
    c2 = colorbar; c2.Label.String = 'Estimated Depth (m)';
    colormap(c2, 'parula');
    caxis([min(depthVals_reg(validReg)), max(depthVals_reg(validReg))]);
    title(sprintf('Regional Depth Bubbles (%s)', methods{best_idx,1}));
    xlabel('X [m]'); ylabel('Y [m]');
    savefig(figBubbleReg, fullfile(mainOutDir, 'BubblePlot_Regional.fig'));
    exportgraphics(figBubbleReg, fullfile(mainOutDir, 'BubblePlot_Regional.png'), 'Resolution', 300);
end

if any(validRes)
    figBubbleRes = figure('Name', 'Residual Depth Bubbles', 'Position', [100 100 1000 800]);
    imagesc(xg, yg, Residual_best'); axis image; colormap(jet); colorbar; hold on;
    set(gca, 'YDir', 'normal');
    scatter(xCoords(validRes), yCoords(validRes), 80, depthVals_res(validRes), ...
        'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.5);
    c2 = colorbar; c2.Label.String = 'Estimated Depth (m)';
    colormap(c2, 'parula');
    caxis([min(depthVals_res(validRes)), max(depthVals_res(validRes))]);
    title(sprintf('Residual Depth Bubbles (%s)', methods{best_idx,1}));
    xlabel('X [m]'); ylabel('Y [m]');
    savefig(figBubbleRes, fullfile(mainOutDir, 'BubblePlot_Residual.fig'));
    exportgraphics(figBubbleRes, fullfile(mainOutDir, 'BubblePlot_Residual.png'), 'Resolution', 300);
end
fprintf('Bubble depth maps saved.\n');

%% ---------- 12. Generate Text Report ----------
reportFilePath = fullfile(mainOutDir, 'RealData_Report.txt');
fid = fopen(reportFilePath, 'w', 'n', 'UTF-8');
fprintf(fid, 'REAL DATA MAGNETIC SEPARATION REPORT\r\nGenerated: %s\r\n\r\n', datestr(now));
fprintf(fid, 'Input file: %s\r\n', excelFile);
fprintf(fid, 'Data points: %d\r\n', length(x));
fprintf(fid, 'Grid size: %d x %d\r\n', Nx, Ny);
fprintf(fid, 'Physical extent: X: %.2f - %.2f (%.2f m), Y: %.2f - %.2f (%.2f m)\r\n\r', xmin, xmax, Lx, ymin, ymax, Ly);
fprintf(fid, 'Cutoff frequencies and estimated depths:\r\n');
fprintf(fid, '%-25s %12s %12s %12s\r\n', 'Method', 'fc', 'Deep (m)', 'Shallow (m)');
for m = 1:nMethods
    fprintf(fid, '%-25s %12.6f %12.2f %12.2f\r\n', methods{m,1}, fc_values(m), z_est_deep(m), z_est_shal(m));
end
fprintf(fid, '\r\nOutput folder: %s\r\n', mainOutDir);
fclose(fid);
fprintf('Report saved: %s\n', reportFilePath);
fprintf('\n========== PROCESS COMPLETED ==========\n');

%% ========================================================================
%  ALL LOCAL FUNCTIONS
% ========================================================================

function dt_out = detrend2D(dt_in)
    [nx, ny] = size(dt_in);
    [X, Y] = meshgrid(1:ny, 1:nx);
    X = X(:); Y = Y(:); Z = dt_in(:);
    A = [ones(numel(X),1), X, Y];
    coeff = A \ Z;
    trend = coeff(1) + coeff(2)*X + coeff(3)*Y;
    trend = reshape(trend, nx, ny);
    dt_out = dt_in - trend;
end

function [PSD_rad, rcent, log_PSD] = compute_radial_psd_log(matrix, Lx, Ly)
    [Nx, Ny] = size(matrix);
    F = fftshift(fft2(matrix));
    PSD2 = abs(F).^2;
    fx = (-floor(Nx/2):ceil(Nx/2)-1) / Lx;
    fy = (-floor(Ny/2):ceil(Ny/2)-1) / Ly;
    [Fx, Fy] = meshgrid(fx, fy);
    R = sqrt(Fx.^2 + Fy.^2);
    Nr = round(min(Nx, Ny)/2);
    rmax = max(R(:));
    rbins = linspace(0, rmax, Nr);
    rcent = 0.5 * (rbins(1:end-1) + rbins(2:end));
    PSD_rad = zeros(1, Nr-1);
    for k = 1:Nr-1
        mask = (R >= rbins(k)) & (R < rbins(k+1));
        vals = PSD2(mask);
        if ~isempty(vals)
            PSD_rad(k) = mean(vals);
        end
    end
    PSD_rad = fillmissing(PSD_rad, 'linear');
    log_PSD = log(PSD_rad + eps);
end

function z_est = estimate_depth_from_window(window, Lx_win, Ly_win, band)
    [nx, ny] = size(window);
    if nx < 10 || ny < 10
        z_est = NaN; return;
    end
    window = detrend(window(:));
    window = reshape(window, nx, ny);
    [~, rcent, log_PSD] = compute_radial_psd_log(window, Lx_win, Ly_win);
    n_pts = length(rcent);
    if strcmp(band, 'low')
        fit_range = max(2, round(n_pts*0.05)) : round(n_pts*0.25);
    else
        fit_range = round(n_pts*0.15) : round(n_pts*0.85);
    end
    if length(fit_range) >= 3
        p = polyfit(rcent(fit_range), log_PSD(fit_range), 1);
        z_est = -p(1) / (4 * pi);
        if z_est < 0, z_est = NaN; end
    else
        z_est = NaN;
    end
end

% -------------------------------------------------------------------------
%  THRESHOLD DETECTION FUNCTIONS
% -------------------------------------------------------------------------
function fc = kneedle_threshold(x, y)
    idx = ~isnan(x) & ~isnan(y); x = x(idx); y = y(idx);
    if length(x) < 3, fc = x(round(end/2)); return; end
    x_norm = (x - min(x)) / (max(x) - min(x));
    y_norm = (y - min(y)) / (max(y) - min(y));
    A = y_norm(end) - y_norm(1); B = -1; C = y_norm(1);
    dist = abs(A*x_norm + B*y_norm + C) / sqrt(A^2+B^2);
    [~, idx_knee] = max(dist);
    fc = x(idx_knee);
end

function fc = max_curvature_threshold(x, y)
    idx = ~isnan(x) & ~isnan(y); x = x(idx); y = y(idx);
    if length(x) < 5, fc = x(round(end/2)); return; end
    y_s = smoothdata(y, 'loess', 5);
    dx = gradient(x);
    dy = gradient(y_s);
    d2y = gradient(dy) ./ dx;
    curvature = abs(d2y) ./ (1 + dy.^2).^(3/2);
    [~, idx_curv] = max(curvature(2:end-1));
    fc = x(idx_curv+1);
end

function fc = bic_threshold(x, y)
    idx = ~isnan(x) & ~isnan(y); x = x(idx); y = y(idx);
    n = length(x);
    if n < 5, fc = x(round(end/2)); return; end
    logx = log10(x+eps); logy = log10(y+eps);
    BIC = zeros(1, n-2);
    for k = 3:n-2
        p1 = polyfit(logx(1:k), logy(1:k), 1);
        rss1 = sum((logy(1:k) - polyval(p1, logx(1:k))).^2);
        p2 = polyfit(logx(k+1:end), logy(k+1:end), 1);
        rss2 = sum((logy(k+1:end) - polyval(p2, logx(k+1:end))).^2);
        rss = rss1 + rss2;
        BIC(k) = n*log(rss/n) + 4*log(n);
    end
    [~, idx_min] = min(BIC(3:end-2));
    fc = x(idx_min+2);
end

function fc = mdl_threshold(x, y)
    idx = ~isnan(x) & ~isnan(y); x = x(idx); y = y(idx);
    n = length(x);
    if n < 5, fc = x(round(end/2)); return; end
    logx = log10(x+eps); logy = log10(y+eps);
    MDL = zeros(1, n-2);
    for k = 3:n-2
        p1 = polyfit(logx(1:k), logy(1:k), 1);
        rss1 = sum((logy(1:k) - polyval(p1, logx(1:k))).^2);
        p2 = polyfit(logx(k+1:end), logy(k+1:end), 1);
        rss2 = sum((logy(k+1:end) - polyval(p2, logx(k+1:end))).^2);
        rss = rss1 + rss2;
        MDL(k) = n*log(rss/n) + 4*log(n) + 2*log(k) + 2*log(n-k);
    end
    [~, idx_min] = min(MDL(3:end-2));
    fc = x(idx_min+2);
end

function fc = otsu_1d_threshold(x, y)
    idx = ~isnan(x) & ~isnan(y); x = x(idx); y = y(idx);
    y_norm = (y - min(y)) / (max(y) - min(y));
    [counts, edges] = histcounts(y_norm, 100);
    level = otsuthresh(counts);
    threshVal = level * (max(y_norm)-min(y_norm)) + min(y_norm);
    idx_thresh = find(y_norm > threshVal, 1, 'first');
    if isempty(idx_thresh), idx_thresh = round(length(x)/2); end
    fc = x(idx_thresh);
end

function fc = cumulative_energy_threshold(x, y, pct)
    idx = ~isnan(x) & ~isnan(y); x = x(idx); y = y(idx);
    cumEnergy = cumtrapz(x, y);
    totalEnergy = cumEnergy(end);
    idx_thresh = find(cumEnergy >= pct * totalEnergy, 1, 'first');
    if isempty(idx_thresh), idx_thresh = round(length(x)/2); end
    fc = x(idx_thresh);
end

function fc = derivative_zero_threshold(x, y)
    idx = ~isnan(x) & ~isnan(y); x = x(idx); y = y(idx);
    logy = log10(y + eps);
    d2 = gradient(gradient(logy));
    sign_d2 = sign(d2);
    cross = find(diff(sign_d2) ~= 0, 1, 'first');
    if isempty(cross), cross = round(length(x)/2); end
    fc = x(cross);
end

function fc = kmeans_threshold(x, y)
    idx = ~isnan(x) & ~isnan(y); x = x(idx); y = y(idx);
    data = [x(:), y(:)];
    [clusterIdx, ~] = kmeans(data, 2, 'Replicates', 5);
    meanY = [mean(y(clusterIdx==1)), mean(y(clusterIdx==2))];
    [~, highCluster] = max(meanY);
    fc = min(x(clusterIdx == highCluster));
end