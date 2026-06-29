%% ========================================================================
%  MULTI-THRESHOLD MAGNETIC SEPARATION WITH DEPTH ESTIMATION
%  Tests 8 threshold detection methods + RMSE/SSIM + Depth Estimation
% ========================================================================
%  Features:
%     - Automatic fc detection via 8 methods
%     - Saves .mat and .fig for each method
%     - Optional overlay of deep/shallow prisms (black edges)
%     - Optional evaluation against true regional/residual matrices
%     - Depth estimation using fc (top, center, bottom) for each method
% ========================================================================

clc; clear; close all;

%% ---------- 1. Load magnetic data ----------
[matFile, matPath] = uigetfile('*.mat', 'Select MAT file containing variable ''dt''');
if isequal(matFile, 0)
    error('No file selected. Exiting.');
end
S = load(fullfile(matPath, matFile));
if ~isfield(S, 'dt')
    error('Selected file does not contain variable ''dt''.');
end
dt = double(S.dt);
[Nx, Ny] = size(dt);
fprintf('Loaded magnetic data: %s (%dx%d)\n', matFile, Nx, Ny);

%% ---------- 2. (Optional) Select DEEP prism model file ----------
[deepFile, deepPath] = uigetfile('*.m', 'Select DEEP prism model file (Cancel to skip)', matPath);
if isequal(deepFile, 0)
    deepFullPath = '';
    fprintf('No deep model file selected.\n');
else
    deepFullPath = fullfile(deepPath, deepFile);
    fprintf('Deep model file: %s\n', deepFile);
end

%% ---------- 3. (Optional) Select SHALLOW prism model file ----------
[shallowFile, shallowPath] = uigetfile('*.m', 'Select SHALLOW prism model file (Cancel to skip)', matPath);
if isequal(shallowFile, 0)
    shallowFullPath = '';
    fprintf('No shallow model file selected.\n');
else
    shallowFullPath = fullfile(shallowPath, shallowFile);
    fprintf('Shallow model file: %s\n', shallowFile);
end

%% ---------- 4. Extract model dimensions (if available) ----------
modelDims = [];
if ~isempty(deepFullPath)
    modelDims = extract_model_dimensions(deepFullPath);
elseif ~isempty(shallowFullPath)
    modelDims = extract_model_dimensions(shallowFullPath);
end
if isempty(modelDims)
    xmax = Nx; ymax = Ny;
    fprintf('Using default dimensions: X = %d, Y = %d\n', xmax, ymax);
else
    xmax = modelDims(1); ymax = modelDims(2);
    fprintf('Model dimensions: X = %.1f m, Y = %.1f m\n', xmax, ymax);
end

%% ---------- 5. Parse prisms (if any) ----------
deepPrisms = []; shallowPrisms = [];
if ~isempty(deepFullPath)
    deepPrisms = parse_prism_model_file(deepFullPath);
    fprintf('Parsed %d deep prism(s).\n', length(deepPrisms));
end
if ~isempty(shallowFullPath)
    shallowPrisms = parse_prism_model_file(shallowFullPath);
    fprintf('Parsed %d shallow prism(s).\n', length(shallowPrisms));
end

%% ---------- 6. (Optional) Load ground truth matrices ----------
fprintf('\n--- Ground Truth (Optional) ---\n');
answer = questdlg('Do you have ground truth regional/residual matrices?', ...
    'Performance Evaluation', 'Yes', 'No', 'No');
hasGroundTruth = strcmp(answer, 'Yes');
trueRegional = []; trueResidual = [];
if hasGroundTruth
    [trueRegFile, trueRegPath] = uigetfile('*.mat', ...
        'Select TRUE REGIONAL matrix file (e.g., dt_Model_Xu_Regional.mat)', matPath);
    if ~isequal(trueRegFile, 0)
        T = load(fullfile(trueRegPath, trueRegFile));
        fn = fieldnames(T);
        trueRegional = double(T.(fn{1}));
        fprintf('Loaded true regional: %s\n', trueRegFile);
    end
    [trueResFile, trueResPath] = uigetfile('*.mat', ...
        'Select TRUE RESIDUAL matrix file (e.g., dt_Model_Xu_Residual.mat)', matPath);
    if ~isequal(trueResFile, 0)
        T = load(fullfile(trueResPath, trueResFile));
        fn = fieldnames(T);
        trueResidual = double(T.(fn{1}));
        fprintf('Loaded true residual: %s\n', trueResFile);
    end
    if isempty(trueRegional) || isempty(trueResidual)
        fprintf('Ground truth incomplete. Skipping RMSE/SSIM evaluation.\n');
        hasGroundTruth = false;
    end
end

%% ---------- 7. Compute radial PSD (common for all methods) ----------
DT = fftshift(fft2(dt));
PSD2 = abs(DT).^2;
fx = (-floor(Nx/2):ceil(Nx/2)-1) / Nx;
fy = fx;
[Fx, Fy] = meshgrid(fx, fy);
R = sqrt(Fx.^2 + Fy.^2);
Nr = round(Nx/2);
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

%% ---------- 8. Define threshold methods ----------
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
results = cell(nMethods, 2);  % {Regional, Residual}

%% ---------- 9. Create main output folder ----------
timestamp = datestr(now, 'yyyy-mm-dd_HH-MM-SS');
mainOutDir = fullfile(matPath, ['MultiThreshold_Results_' timestamp]);
mkdir(mainOutDir);
fprintf('\nMain output folder: %s\n', mainOutDir);

%% ---------- 10. Run each method and save results ----------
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
    
    % PSD plot
    figPSD = figure('Visible', 'off');
    semilogx(rcent, PSD_dB, 'b-', 'LineWidth', 2); hold on;
    y_fc = interp1(rcent, PSD_dB, fc);
    xline(fc, '--r', 'LineWidth', 2);
    plot(fc, y_fc, 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
    xlabel('Radial Frequency'); ylabel('PSD (dB)');
    title(sprintf('%s : fc = %.6f', strrep(methodName,'_','\_'), fc));
    grid on;
    savefig(figPSD, fullfile(subDir, 'PSD_threshold.fig'));
    exportgraphics(figPSD, fullfile(subDir, 'PSD_threshold.png'), 'Resolution', 300);
    close(figPSD);
    
    % Separation plot
    figSep = figure('Visible', 'off');
    subplot(1,2,1);
    imagesc([0 xmax], [0 ymax], Regional); axis image; colormap(jet); colorbar;
    set(gca, 'YDir', 'normal');
    title('Regional'); xlabel('X [m]'); ylabel('Y [m]');
    subplot(1,2,2);
    imagesc([0 xmax], [0 ymax], Residual); axis image; colormap(jet); colorbar;
    set(gca, 'YDir', 'normal');
    title('Residual'); xlabel('X [m]'); ylabel('Y [m]');
    sgtitle(strrep(methodName,'_','\_'));
    savefig(figSep, fullfile(subDir, 'Separation.fig'));
    exportgraphics(figSep, fullfile(subDir, 'Separation.png'), 'Resolution', 300);
    close(figSep);
    
    % Prism overlays
    if ~isempty(deepPrisms) || ~isempty(shallowPrisms)
        if ~isempty(deepPrisms)
            figRegPrism = figure('Visible', 'off');
            imagesc([0 xmax], [0 ymax], Regional); axis image; colormap(jet); colorbar; hold on;
            set(gca, 'YDir', 'normal');
            title(sprintf('Regional with Deep Prisms (%s)', strrep(methodName,'_','\_')));
            xlabel('X [m]'); ylabel('Y [m]');
            plot_prisms_real_coords(deepPrisms, 'k');
            savefig(figRegPrism, fullfile(subDir, 'Regional_with_DeepPrisms.fig'));
            exportgraphics(figRegPrism, fullfile(subDir, 'Regional_with_DeepPrisms.png'), 'Resolution', 300);
            close(figRegPrism);
        end
        if ~isempty(shallowPrisms)
            figResPrism = figure('Visible', 'off');
            imagesc([0 xmax], [0 ymax], Residual); axis image; colormap(jet); colorbar; hold on;
            set(gca, 'YDir', 'normal');
            title(sprintf('Residual with Shallow Prisms (%s)', strrep(methodName,'_','\_')));
            xlabel('X [m]'); ylabel('Y [m]');
            plot_prisms_real_coords(shallowPrisms, 'k');
            savefig(figResPrism, fullfile(subDir, 'Residual_with_ShallowPrisms.fig'));
            exportgraphics(figResPrism, fullfile(subDir, 'Residual_with_ShallowPrisms.png'), 'Resolution', 300);
            close(figResPrism);
        end
    end
    
    fprintf('Method %2d: %-25s  fc = %.6f\n', m, methodName, fc);
end

%% ---------- 11. Performance evaluation (if ground truth available) ----------
if hasGroundTruth
    fprintf('\n--- Performance Evaluation (RMSE & SSIM) ---\n');
    metrics = zeros(nMethods, 4);
    for m = 1:nMethods
        reg = results{m,1}; res = results{m,2};
        metrics(m,1) = sqrt(mean((reg(:) - trueRegional(:)).^2));
        metrics(m,2) = sqrt(mean((res(:) - trueResidual(:)).^2));
        try
            metrics(m,3) = ssim(reg, trueRegional);
            metrics(m,4) = ssim(res, trueResidual);
        catch
            metrics(m,3) = NaN; metrics(m,4) = NaN;
        end
    end
    T_perf = table((1:nMethods)', methods(:,1), ...
        metrics(:,1), metrics(:,2), metrics(:,3), metrics(:,4), ...
        'VariableNames', {'Index', 'Method', 'RMSE_Reg', 'RMSE_Res', 'SSIM_Reg', 'SSIM_Res'});
    writetable(T_perf, fullfile(mainOutDir, 'Performance_Report.csv'));
    disp(T_perf);
    if all(~isnan(metrics(:,3)))
        avg_ssim = mean(metrics(:,3:4), 2);
        [best_val, best_idx] = max(avg_ssim);
        fprintf('\n*** BEST PERFORMING METHOD (Avg SSIM): %s (%.4f) ***\n', methods{best_idx,1}, best_val);
    end
end

%% ---------- 12. Comparison plot ----------
figCmp = figure('Name', 'Threshold Comparison', 'Position', [100 100 1200 600]);
semilogx(rcent, PSD_dB, 'k-', 'LineWidth', 2); hold on;
min_fc = min(fc_values);
max_fc = max(fc_values);
xlim([min_fc * 0.8, max(rcent)]);
colors = lines(nMethods);
for m = 1:nMethods
    fc = fc_values(m);
    yfc = interp1(rcent, PSD_dB, fc, 'linear', 'extrap');
    plot(fc, yfc, 'o', 'Color', colors(m,:), 'MarkerSize', 12, ...
         'MarkerFaceColor', colors(m,:), 'DisplayName', methods{m,1});
    xline(fc, '--', 'Color', colors(m,:), 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
xlabel('Radial Frequency (r)'); ylabel('Power (dB)');
title('Comparison of All Threshold Detection Methods');
legend('Location', 'best', 'Interpreter', 'none');
grid on; set(gca, 'FontSize', 12);
xt = [0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5];
xt = xt(xt >= min_fc*0.8 & xt <= max(rcent));
set(gca, 'XTick', xt);
savefig(figCmp, fullfile(mainOutDir, 'Threshold_Comparison.fig'));
exportgraphics(figCmp, fullfile(mainOutDir, 'Threshold_Comparison.png'), 'Resolution', 300);

%% ---------- 13. Save summary ----------
T = table((1:nMethods)', methods(:,1), fc_values, ...
    'VariableNames', {'Index', 'Method', 'fc'});
writetable(T, fullfile(mainOutDir, 'fc_summary.csv'));
disp(T);

%% ========================================================================
%  SECTION 14: COMPREHENSIVE DEPTH ESTIMATION (MULTI-SCENARIO WITH ACTUAL VALUES)
% ========================================================================
fprintf('\n--- Comprehensive Depth Estimation (Multi-Scenario) ---\n');

% -------------------------------------------------------------------------
% 1. Recompute actual depths from prism models (average over all prisms)
% -------------------------------------------------------------------------
if ~isempty(deepPrisms)
    d_deep_top    = mean([deepPrisms.depth]);
    d_deep_thick  = mean([deepPrisms.thickness]);
    d_deep_center = d_deep_top + d_deep_thick/2;
    d_deep_bottom = d_deep_top + d_deep_thick;
else
    d_deep_top = NaN; d_deep_center = NaN; d_deep_bottom = NaN;
end

if ~isempty(shallowPrisms)
    d_shal_top    = mean([shallowPrisms.depth]);
    d_shal_thick  = mean([shallowPrisms.thickness]);
    d_shal_center = d_shal_top + d_shal_thick/2;
    d_shal_bottom = d_shal_top + d_shal_thick;
else
    d_shal_top = NaN; d_shal_center = NaN; d_shal_bottom = NaN;
end

% -------------------------------------------------------------------------
% 2. Loop over methods to compute spectral slope depth (z_est)
% -------------------------------------------------------------------------
Lx = xmax; Ly = ymax;
nMeth = nMethods;
MethodNames = methods(:,1);

z_est_deep = zeros(nMeth, 1);
z_est_shal = zeros(nMeth, 1);

figDepthAll = figure('Name', 'Depth Estimation - All Methods', 'Position', [50 50 1600 900]);

for m = 1:nMeth
    methodName = MethodNames{m};
    Regional = results{m,1};
    Residual = results{m,2};
    
    % ---- Compute radial PSD for Regional ----
    [Nx_reg, Ny_reg] = size(Regional);
    F = fftshift(fft2(Regional));
    PSD2 = abs(F).^2;
    fx = (-floor(Nx_reg/2):ceil(Nx_reg/2)-1) / Lx;
    fy = (-floor(Ny_reg/2):ceil(Ny_reg/2)-1) / Ly;
    [Fx, Fy] = meshgrid(fx, fy);
    R = sqrt(Fx.^2 + Fy.^2);
    Nr = round(min(Nx_reg, Ny_reg)/2);
    rmax = max(R(:));
    rbins = linspace(0, rmax, Nr);
    rcent_reg = 0.5 * (rbins(1:end-1) + rbins(2:end));
    PSD_rad_reg = zeros(1, Nr-1);
    for k = 1:Nr-1
        mask = (R >= rbins(k)) & (R < rbins(k+1));
        vals = PSD2(mask);
        if ~isempty(vals)
            PSD_rad_reg(k) = mean(vals);
        end
    end
    PSD_rad_reg = fillmissing(PSD_rad_reg, 'linear');
    log_PSD_reg = log(PSD_rad_reg + eps);
    
    % ---- Compute radial PSD for Residual ----
    [Nx_res, Ny_res] = size(Residual);
    F = fftshift(fft2(Residual));
    PSD2 = abs(F).^2;
    fx = (-floor(Nx_res/2):ceil(Nx_res/2)-1) / Lx;
    fy = (-floor(Ny_res/2):ceil(Ny_res/2)-1) / Ly;
    [Fx, Fy] = meshgrid(fx, fy);
    R = sqrt(Fx.^2 + Fy.^2);
    Nr = round(min(Nx_res, Ny_res)/2);
    rmax = max(R(:));
    rbins = linspace(0, rmax, Nr);
    rcent_res = 0.5 * (rbins(1:end-1) + rbins(2:end));
    PSD_rad_res = zeros(1, Nr-1);
    for k = 1:Nr-1
        mask = (R >= rbins(k)) & (R < rbins(k+1));
        vals = PSD2(mask);
        if ~isempty(vals)
            PSD_rad_res(k) = mean(vals);
        end
    end
    PSD_rad_res = fillmissing(PSD_rad_res, 'linear');
    log_PSD_res = log(PSD_rad_res + eps);
    
    % ---- Regional fit (low frequencies) ----
    n_reg = length(rcent_reg);
    fit_range_reg = max(3, round(n_reg * 0.05)) : round(n_reg * 0.25);
    if length(fit_range_reg) >= 2
        p_reg = polyfit(rcent_reg(fit_range_reg), log_PSD_reg(fit_range_reg), 1);
        z_est_deep(m) = -p_reg(1) / (4 * pi);
    else
        z_est_deep(m) = NaN;
    end
    
    % ---- Residual fit (high frequencies) ----
    n_res = length(rcent_res);
    fit_range_res = round(n_res * 0.15) : round(n_res * 0.85);
    if length(fit_range_res) >= 2
        p_res = polyfit(rcent_res(fit_range_res), log_PSD_res(fit_range_res), 1);
        z_est_shal(m) = -p_res(1) / (4 * pi);
    else
        z_est_shal(m) = NaN;
    end
    
    % ---- Plot ----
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

% -------------------------------------------------------------------------
% 3. Multi-scenario analysis for DEEP sources
% -------------------------------------------------------------------------
if ~isempty(deepPrisms)
    % Scenario A: z_est = Top
    est_top_A = z_est_deep;
    est_cen_A = z_est_deep + d_deep_thick/2;
    est_bot_A = z_est_deep + d_deep_thick;
    
    % Scenario B: z_est = Center
    est_top_B = z_est_deep - d_deep_thick/2;
    est_cen_B = z_est_deep;
    est_bot_B = z_est_deep + d_deep_thick/2;
    
    % Scenario C: z_est = Bottom
    est_top_C = z_est_deep - d_deep_thick;
    est_cen_C = z_est_deep - d_deep_thick/2;
    est_bot_C = z_est_deep;
    
    % Similarity percentages (capped at 0)
    sim_top_A = max(0, 100 * (1 - abs(est_top_A - d_deep_top)/d_deep_top));
    sim_cen_A = max(0, 100 * (1 - abs(est_cen_A - d_deep_center)/d_deep_center));
    sim_bot_A = max(0, 100 * (1 - abs(est_bot_A - d_deep_bottom)/d_deep_bottom));
    
    sim_top_B = max(0, 100 * (1 - abs(est_top_B - d_deep_top)/d_deep_top));
    sim_cen_B = max(0, 100 * (1 - abs(est_cen_B - d_deep_center)/d_deep_center));
    sim_bot_B = max(0, 100 * (1 - abs(est_bot_B - d_deep_bottom)/d_deep_bottom));
    
    sim_top_C = max(0, 100 * (1 - abs(est_top_C - d_deep_top)/d_deep_top));
    sim_cen_C = max(0, 100 * (1 - abs(est_cen_C - d_deep_center)/d_deep_center));
    sim_bot_C = max(0, 100 * (1 - abs(est_bot_C - d_deep_bottom)/d_deep_bottom));
    
    T_deep = table(MethodNames, fc_values, z_est_deep, ...
        repmat(d_deep_top, nMeth, 1), repmat(d_deep_center, nMeth, 1), repmat(d_deep_bottom, nMeth, 1), ...
        est_top_A, est_cen_A, est_bot_A, sim_top_A, sim_cen_A, sim_bot_A, ...
        est_top_B, est_cen_B, est_bot_B, sim_top_B, sim_cen_B, sim_bot_B, ...
        est_top_C, est_cen_C, est_bot_C, sim_top_C, sim_cen_C, sim_bot_C);
    
    T_deep.Properties.VariableNames = {...
        'Method', 'fc', 'z_est', ...
        'Actual_Top', 'Actual_Center', 'Actual_Bottom', ...
        'Est_Top_A', 'Est_Center_A', 'Est_Bottom_A', 'Sim_Top_A', 'Sim_Center_A', 'Sim_Bottom_A', ...
        'Est_Top_B', 'Est_Center_B', 'Est_Bottom_B', 'Sim_Top_B', 'Sim_Center_B', 'Sim_Bottom_B', ...
        'Est_Top_C', 'Est_Center_C', 'Est_Bottom_C', 'Sim_Top_C', 'Sim_Center_C', 'Sim_Bottom_C'};
    
    writetable(T_deep, fullfile(mainOutDir, 'Depth_Deep_MultiScenario.csv'));
    fprintf('\nDeep source multi-scenario analysis saved.\n');
    disp(T_deep);
end

% -------------------------------------------------------------------------
% 4. Multi-scenario analysis for SHALLOW sources
% -------------------------------------------------------------------------
if ~isempty(shallowPrisms)
    est_top_A = z_est_shal;
    est_cen_A = z_est_shal + d_shal_thick/2;
    est_bot_A = z_est_shal + d_shal_thick;
    
    est_top_B = z_est_shal - d_shal_thick/2;
    est_cen_B = z_est_shal;
    est_bot_B = z_est_shal + d_shal_thick/2;
    
    est_top_C = z_est_shal - d_shal_thick;
    est_cen_C = z_est_shal - d_shal_thick/2;
    est_bot_C = z_est_shal;
    
    sim_top_A = max(0, 100 * (1 - abs(est_top_A - d_shal_top)/d_shal_top));
    sim_cen_A = max(0, 100 * (1 - abs(est_cen_A - d_shal_center)/d_shal_center));
    sim_bot_A = max(0, 100 * (1 - abs(est_bot_A - d_shal_bottom)/d_shal_bottom));
    
    sim_top_B = max(0, 100 * (1 - abs(est_top_B - d_shal_top)/d_shal_top));
    sim_cen_B = max(0, 100 * (1 - abs(est_cen_B - d_shal_center)/d_shal_center));
    sim_bot_B = max(0, 100 * (1 - abs(est_bot_B - d_shal_bottom)/d_shal_bottom));
    
    sim_top_C = max(0, 100 * (1 - abs(est_top_C - d_shal_top)/d_shal_top));
    sim_cen_C = max(0, 100 * (1 - abs(est_cen_C - d_shal_center)/d_shal_center));
    sim_bot_C = max(0, 100 * (1 - abs(est_bot_C - d_shal_bottom)/d_shal_bottom));
    
    % Save similarity values for later use in report
    sim_top_B_shal = sim_top_B;
    sim_cen_B_shal = sim_cen_B;
    sim_bot_B_shal = sim_bot_B;
    
    T_shal = table(MethodNames, fc_values, z_est_shal, ...
        repmat(d_shal_top, nMeth, 1), repmat(d_shal_center, nMeth, 1), repmat(d_shal_bottom, nMeth, 1), ...
        est_top_A, est_cen_A, est_bot_A, sim_top_A, sim_cen_A, sim_bot_A, ...
        est_top_B, est_cen_B, est_bot_B, sim_top_B, sim_cen_B, sim_bot_B, ...
        est_top_C, est_cen_C, est_bot_C, sim_top_C, sim_cen_C, sim_bot_C);
    
    T_shal.Properties.VariableNames = {...
        'Method', 'fc', 'z_est', ...
        'Actual_Top', 'Actual_Center', 'Actual_Bottom', ...
        'Est_Top_A', 'Est_Center_A', 'Est_Bottom_A', 'Sim_Top_A', 'Sim_Center_A', 'Sim_Bottom_A', ...
        'Est_Top_B', 'Est_Center_B', 'Est_Bottom_B', 'Sim_Top_B', 'Sim_Center_B', 'Sim_Bottom_B', ...
        'Est_Top_C', 'Est_Center_C', 'Est_Bottom_C', 'Sim_Top_C', 'Sim_Center_C', 'Sim_Bottom_C'};
    
    writetable(T_shal, fullfile(mainOutDir, 'Depth_Shallow_MultiScenario.csv'));
    fprintf('Shallow source multi-scenario analysis saved.\n');
    disp(T_shal);
end

%% ========================================================================
%  SECTION 15: EULER-STYLE BUBBLE DEPTH MAPS (MOVING-WINDOW SPECTRAL DEPTH)
% ========================================================================
% Determine best method index (use from performance if available, else default)
if ~exist('best_idx', 'var')
    best_idx = 7;   % Default to DerivativeZero
end
fprintf('\n--- Computing Bubble Depth Maps for Best Method (%s) ---\n', methods{best_idx,1});

Regional_best = results{best_idx, 1};
Residual_best = results{best_idx, 2};
bestMethodName = methods{best_idx, 1};

% Parameters for moving window
winSize = 31;          % window size (odd)
step = 5;              % spacing between depth estimates (pixels)
halfWin = floor(winSize/2);

% Create grid of points where depth will be estimated
rowVec = halfWin+1 : step : Nx-halfWin;
colVec = halfWin+1 : step : Ny-halfWin;
[RR, CC] = meshgrid(rowVec, colVec);
rows = RR(:);
cols = CC(:);
nPoints = length(rows);

% Preallocate depth arrays
depthVals_reg = nan(nPoints, 1);
depthVals_res = nan(nPoints, 1);
xCoords = (cols - 1) * (xmax / (Nx - 1));
yCoords = (rows - 1) * (ymax / (Ny - 1));

hWait = waitbar(0, 'Computing moving-window spectral depths for bubble plot...');

for idx = 1:nPoints
    i = rows(idx);
    j = cols(idx);
    
    rowRange = i-halfWin : i+halfWin;
    colRange = j-halfWin : j+halfWin;
    
    % Regional window
    winReg = Regional_best(rowRange, colRange);
    z_reg = estimate_depth_from_window_bubble(winReg, xmax, ymax, 'low');
    if ~isnan(z_reg) && z_reg > 0 && z_reg < 1000
        depthVals_reg(idx) = z_reg;
    end
    
    % Residual window
    winRes = Residual_best(rowRange, colRange);
    z_res = estimate_depth_from_window_bubble(winRes, xmax, ymax, 'high');
    if ~isnan(z_res) && z_res > 0 && z_res < 500
        depthVals_res(idx) = z_res;
    end
    
    if mod(idx, 50) == 0
        waitbar(idx/nPoints, hWait);
    end
end
close(hWait);

% Remove NaNs for plotting
validReg = ~isnan(depthVals_reg);
validRes = ~isnan(depthVals_res);

% -------------------------------------------------------------------------
% Figure: Regional Bubble Plot
% -------------------------------------------------------------------------
if any(validReg)
    figBubbleReg = figure('Name', 'Regional Depth Bubbles', 'Position', [100 100 1000 800]);
    imagesc([0 xmax], [0 ymax], Regional_best);
    colormap(gca, 'jet');
    c1 = colorbar;
    c1.Label.String = 'Magnetic Field (nT)';
    c1.Label.FontSize = 12;
    axis image;
    set(gca, 'YDir', 'normal');
    hold on;
    
    scatter(xCoords(validReg), yCoords(validReg), 80, depthVals_reg(validReg), ...
        'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.5);
    
    c2 = colorbar('Location', 'eastoutside');
    c2.Label.String = 'Estimated Depth (m)';
    c2.Label.FontSize = 12;
    colormap(c2, 'parula');
    caxis([min(depthVals_reg(validReg)), max(depthVals_reg(validReg))]);
    
    title(sprintf('Regional Component with Depth Bubbles (%s)', bestMethodName), 'FontSize', 14);
    xlabel('X [m]'); ylabel('Y [m]');
    
    if ~isempty(deepPrisms)
        plot_prisms_real_coords(deepPrisms, 'w');
    end
    hold off;
    
    savefig(figBubbleReg, fullfile(mainOutDir, 'BubblePlot_Regional.fig'));
    exportgraphics(figBubbleReg, fullfile(mainOutDir, 'BubblePlot_Regional.png'), 'Resolution', 300);
end

% -------------------------------------------------------------------------
% Figure: Residual Bubble Plot
% -------------------------------------------------------------------------
if any(validRes)
    figBubbleRes = figure('Name', 'Residual Depth Bubbles', 'Position', [100 100 1000 800]);
    imagesc([0 xmax], [0 ymax], Residual_best);
    colormap(gca, 'jet');
    c1 = colorbar;
    c1.Label.String = 'Magnetic Field (nT)';
    c1.Label.FontSize = 12;
    axis image;
    set(gca, 'YDir', 'normal');
    hold on;
    
    scatter(xCoords(validRes), yCoords(validRes), 80, depthVals_res(validRes), ...
        'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.5);
    
    c2 = colorbar('Location', 'eastoutside');
    c2.Label.String = 'Estimated Depth (m)';
    c2.Label.FontSize = 12;
    colormap(c2, 'parula');
    caxis([min(depthVals_res(validRes)), max(depthVals_res(validRes))]);
    
    title(sprintf('Residual Component with Depth Bubbles (%s)', bestMethodName), 'FontSize', 14);
    xlabel('X [m]'); ylabel('Y [m]');
    
    if ~isempty(shallowPrisms)
        plot_prisms_real_coords(shallowPrisms, 'w');
    end
    hold off;
    
    savefig(figBubbleRes, fullfile(mainOutDir, 'BubblePlot_Residual.fig'));
    exportgraphics(figBubbleRes, fullfile(mainOutDir, 'BubblePlot_Residual.png'), 'Resolution', 300);
end

fprintf('Bubble depth maps saved.\n');

%% ========================================================================
%  SECTION 16: GENERATE COMPREHENSIVE TEXT REPORT
% ========================================================================
fprintf('\n--- Generating Comprehensive Text Report ---\n');

reportFilePath = fullfile(mainOutDir, 'Comprehensive_Report.txt');
fid = fopen(reportFilePath, 'w', 'n', 'UTF-8');

fprintf(fid, '================================================================================\n');
fprintf(fid, '        COMPREHENSIVE MAGNETIC SEPARATION & DEPTH ESTIMATION REPORT\n');
fprintf(fid, '================================================================================\n');
fprintf(fid, 'Generated: %s\n\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));

% --- 1. Model Specifications ---
fprintf(fid, '---------------------------------- 1. MODEL SPECIFICATIONS ----------------------------------\n');
fprintf(fid, 'Data file: %s\n', matFile);
fprintf(fid, 'Matrix dimensions: %d x %d\n', Nx, Ny);
fprintf(fid, 'Physical dimensions: X = %.2f m, Y = %.2f m\n', xmax, ymax);
fprintf(fid, 'Grid spacing (dx): %.2f m (assuming uniform)\n\n', xmax/(Nx-1));

if ~isempty(deepPrisms)
    fprintf(fid, '>>> DEEP SOURCES (Regional)\n');
    fprintf(fid, 'Number of prisms: %d\n', length(deepPrisms));
    fprintf(fid, 'Average parameters:\n');
    fprintf(fid, '  - Susceptibility (SI): %.4f\n', mean([deepPrisms.suscept]));
    fprintf(fid, '  - Density (kg/m^3): %.1f\n', mean([deepPrisms.density]));
    fprintf(fid, '  - Width (m): %.1f\n', mean([deepPrisms.width]));
    fprintf(fid, '  - Length (m): %.1f\n', mean([deepPrisms.length]));
    fprintf(fid, '  - Thickness (m): %.1f\n', d_deep_thick);
    fprintf(fid, '  - Top Depth (m): %.1f\n', d_deep_top);
    fprintf(fid, '  - Center Depth (m): %.1f\n', d_deep_center);
    fprintf(fid, '  - Bottom Depth (m): %.1f\n\n', d_deep_bottom);
else
    fprintf(fid, '>>> DEEP SOURCES: Not provided.\n\n');
end

if ~isempty(shallowPrisms)
    fprintf(fid, '>>> SHALLOW SOURCES (Residual)\n');
    fprintf(fid, 'Number of prisms: %d\n', length(shallowPrisms));
    fprintf(fid, 'Average parameters:\n');
    fprintf(fid, '  - Susceptibility (SI): %.4f\n', mean([shallowPrisms.suscept]));
    fprintf(fid, '  - Density (kg/m^3): %.1f\n', mean([shallowPrisms.density]));
    fprintf(fid, '  - Width (m): %.1f\n', mean([shallowPrisms.width]));
    fprintf(fid, '  - Length (m): %.1f\n', mean([shallowPrisms.length]));
    fprintf(fid, '  - Thickness (m): %.1f\n', d_shal_thick);
    fprintf(fid, '  - Top Depth (m): %.1f\n', d_shal_top);
    fprintf(fid, '  - Center Depth (m): %.1f\n', d_shal_center);
    fprintf(fid, '  - Bottom Depth (m): %.1f\n\n', d_shal_bottom);
else
    fprintf(fid, '>>> SHALLOW SOURCES: Not provided.\n\n');
end

% --- 2. Threshold Methods Results ---
fprintf(fid, '---------------------------- 2. THRESHOLD DETECTION RESULTS -----------------------------\n');
fprintf(fid, '%-5s %-25s %12s\n', 'Idx', 'Method', 'fc');
fprintf(fid, '%-5s %-25s %12s\n', '---', '------', '--');
for m = 1:nMethods
    fprintf(fid, '%3d   %-25s %12.6f\n', m, methods{m,1}, fc_values(m));
end
fprintf(fid, '\n');

if hasGroundTruth && exist('metrics','var')
    fprintf(fid, 'Performance Metrics (RMSE & SSIM):\n');
    fprintf(fid, '%-25s %10s %10s %10s %10s\n', 'Method', 'RMSE_Reg', 'RMSE_Res', 'SSIM_Reg', 'SSIM_Res');
    for m = 1:nMethods
        fprintf(fid, '%-25s %10.4f %10.4f %10.4f %10.4f\n', ...
            methods{m,1}, metrics(m,1), metrics(m,2), metrics(m,3), metrics(m,4));
    end
    if exist('best_val','var') && exist('best_idx','var')
        fprintf(fid, '\nBest Method (Avg SSIM): %s (%.4f)\n\n', methods{best_idx,1}, best_val);
    end
end

% --- 3. Spectral Slope Depth Estimates ---
fprintf(fid, '------------------------- 3. SPECTRAL SLOPE DEPTH ESTIMATES -------------------------\n');
if ~isempty(deepPrisms)
    fprintf(fid, 'Deep Sources (Actual: Top=%.1f, Center=%.1f, Bottom=%.1f m)\n', d_deep_top, d_deep_center, d_deep_bottom);
    fprintf(fid, '%-25s %10s %10s %10s %10s %10s %10s\n', 'Method', 'z_est', 'Sim_Top_B', 'Sim_Cen_B', 'Sim_Bot_B', 'BestMatch', 'BestSim');
    for m = 1:nMethods
        [bestSim, scen] = max([sim_top_B(m), sim_cen_B(m), sim_bot_B(m)]);
        scenStr = {'Top','Center','Bottom'};
        fprintf(fid, '%-25s %10.2f %10.1f %10.1f %10.1f %10s %10.1f\n', ...
            methods{m,1}, z_est_deep(m), sim_top_B(m), sim_cen_B(m), sim_bot_B(m), scenStr{scen}, bestSim);
    end
    fprintf(fid, '\n');
end

if ~isempty(shallowPrisms) && exist('sim_top_B_shal','var')
    fprintf(fid, 'Shallow Sources (Actual: Top=%.1f, Center=%.1f, Bottom=%.1f m)\n', d_shal_top, d_shal_center, d_shal_bottom);
    fprintf(fid, '%-25s %10s %10s %10s %10s %10s %10s\n', 'Method', 'z_est', 'Sim_Top_B', 'Sim_Cen_B', 'Sim_Bot_B', 'BestMatch', 'BestSim');
    for m = 1:nMethods
        [bestSim, scen] = max([sim_top_B_shal(m), sim_cen_B_shal(m), sim_bot_B_shal(m)]);
        scenStr = {'Top','Center','Bottom'};
        fprintf(fid, '%-25s %10.2f %10.1f %10.1f %10.1f %10s %10.1f\n', ...
            methods{m,1}, z_est_shal(m), sim_top_B_shal(m), sim_cen_B_shal(m), sim_bot_B_shal(m), scenStr{scen}, bestSim);
    end
    fprintf(fid, '\n');
end

% --- 4. Bubble Plot Depth Estimates ---
fprintf(fid, '--------------------------- 4. BUBBLE PLOT (MOVING WINDOW) ---------------------------\n');
if exist('depthVals_reg','var') && any(validReg)
    fprintf(fid, 'Regional Depth Map:\n');
    fprintf(fid, '  - Number of estimates: %d\n', sum(validReg));
    fprintf(fid, '  - Mean depth: %.2f m\n', mean(depthVals_reg(validReg)));
    fprintf(fid, '  - Std deviation: %.2f m\n', std(depthVals_reg(validReg)));
    fprintf(fid, '  - Min depth: %.2f m\n', min(depthVals_reg(validReg)));
    fprintf(fid, '  - Max depth: %.2f m\n\n', max(depthVals_reg(validReg)));
else
    fprintf(fid, 'Regional Depth Map: Not computed.\n\n');
end

if exist('depthVals_res','var') && any(validRes)
    fprintf(fid, 'Residual Depth Map:\n');
    fprintf(fid, '  - Number of estimates: %d\n', sum(validRes));
    fprintf(fid, '  - Mean depth: %.2f m\n', mean(depthVals_res(validRes)));
    fprintf(fid, '  - Std deviation: %.2f m\n', std(depthVals_res(validRes)));
    fprintf(fid, '  - Min depth: %.2f m\n', min(depthVals_res(validRes)));
    fprintf(fid, '  - Max depth: %.2f m\n\n', max(depthVals_res(validRes)));
else
    fprintf(fid, 'Residual Depth Map: Not computed.\n\n');
end

% --- 5. Output Files Summary ---
fprintf(fid, '-------------------------------- 5. OUTPUT FILES -----------------------------------\n');
fprintf(fid, 'Main output directory:\n  %s\n\n', mainOutDir);
fprintf(fid, 'Key files generated:\n');
fprintf(fid, '  - Performance_Report.csv (if ground truth provided)\n');
fprintf(fid, '  - fc_summary.csv\n');
fprintf(fid, '  - Depth_Deep_MultiScenario.csv\n');
fprintf(fid, '  - Depth_Shallow_MultiScenario.csv\n');
fprintf(fid, '  - Depth_Slope_Fitting_AllMethods.png\n');
fprintf(fid, '  - Threshold_Comparison.png\n');
if exist('figBubbleReg','var')
    fprintf(fid, '  - BubblePlot_Regional.png\n');
end
if exist('figBubbleRes','var')
    fprintf(fid, '  - BubblePlot_Residual.png\n');
end
fprintf(fid, '\n');

fprintf(fid, '================================================================================\n');
fprintf(fid, '                            END OF REPORT\n');
fprintf(fid, '================================================================================\n');

fclose(fid);
fprintf('Comprehensive report saved to:\n%s\n', reportFilePath);

%% ========================================================================
%  ALL LOCAL FUNCTIONS MUST BE PLACED AT THE END OF THE SCRIPT
% ========================================================================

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

function modelDims = extract_model_dimensions(filename)
    modelDims = [];
    fid = fopen(filename, 'r');
    if fid == -1, return; end
    content = fread(fid, '*char')';
    fclose(fid);
    dimExpr = 'grav_mag_ut\s*\(\s*([\d\.]+)\s*,\s*([\d\.]+)\s*,';
    dimTokens = regexp(content, dimExpr, 'tokens');
    if ~isempty(dimTokens)
        modelDims = [str2double(dimTokens{1}{1}), str2double(dimTokens{1}{2})];
    end
end

function prisms = parse_prism_model_file(filename)
    prisms = [];
    fid = fopen(filename, 'r');
    if fid == -1, return; end
    content = fread(fid, '*char')';
    fclose(fid);
    expr = 'p\d+\s*=\s*\[([^\]]+)\]';
    matches = regexp(content, expr, 'tokens');
    if isempty(matches), return; end
    for i = 1:length(matches)
        nums = sscanf(matches{i}{1}, '%f,');
        if length(nums) >= 10
            prisms(i).width    = nums(4);
            prisms(i).length   = nums(5);
            prisms(i).thickness = nums(6);
            prisms(i).xc       = nums(7);
            prisms(i).yc       = nums(8);
            prisms(i).depth    = nums(9);
            prisms(i).strike   = nums(10);
            prisms(i).suscept  = nums(1);   % for report
            prisms(i).density  = nums(3);   % for report
        end
    end
end

function plot_prisms_real_coords(prisms, edgeColor)
    hold on;
    for k = 1:length(prisms)
        p = prisms(k);
        w2 = p.width / 2;
        l2 = p.length / 2;
        x_local = [-w2,  w2, w2, -w2, -w2];
        y_local = [-l2, -l2, l2,  l2, -l2];
        theta = deg2rad(p.strike);
        Rmat = [cos(theta), -sin(theta); sin(theta), cos(theta)];
        rot = Rmat * [x_local; y_local];
        x_rot = rot(1,:) + p.xc;
        y_rot = rot(2,:) + p.yc;
        plot(x_rot, y_rot, 'Color', edgeColor, 'LineWidth', 1.5);
    end
    hold off;
end

function z_est = estimate_depth_from_window_bubble(window, Lx_win, Ly_win, band)
    [nx, ny] = size(window);
    if nx < 10 || ny < 10
        z_est = NaN;
        return;
    end
    window = detrend(window(:));
    window = reshape(window, nx, ny);
    F = fftshift(fft2(window));
    PSD2 = abs(F).^2;
    fx = (-floor(nx/2):ceil(nx/2)-1) / Lx_win;
    fy = (-floor(ny/2):ceil(ny/2)-1) / Ly_win;
    [Fx, Fy] = meshgrid(fx, fy);
    R = sqrt(Fx.^2 + Fy.^2);
    Nr = round(min(nx, ny)/2);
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
    n_pts = length(rcent);
    if strcmp(band, 'low')
        fit_range = max(2, round(n_pts*0.05)) : round(n_pts*0.25);
    else
        fit_range = round(n_pts*0.15) : round(n_pts*0.85);
    end
    if length(fit_range) >= 3
        p = polyfit(rcent(fit_range), log_PSD(fit_range), 1);
        z_est = -p(1) / (4 * pi);
        if z_est < 0
            z_est = NaN;
        end
    else
        z_est = NaN;
    end
end