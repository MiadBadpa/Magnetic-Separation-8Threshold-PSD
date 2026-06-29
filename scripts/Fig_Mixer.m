%% ترکیب چهار نمودار Derivative Zero با اندیس ۷ و گرفتن تصویر
clear; close all; clc;

% انتخاب چهار فایل .fig (به ترتیب مدل ۱ تا ۴)
nFiles = 4;
filePaths = cell(1, nFiles);
for i = 1:nFiles
    [filename, pathname] = uigetfile('*.fig', sprintf('فایل مدل %d (Depth_Slope_Fitting_AllMethods.fig) را انتخاب کنید', i));
    if isequal(filename, 0)
        error('انتخاب فایل لغو شد.');
    end
    filePaths{i} = fullfile(pathname, filename);
end

% نام مدل‌ها و عمق‌های تخمینی (از جدول ۴ - بر اساس خروجی Derivative Zero)
modelNames = {'Model 1', 'Model 2', 'Model 3', 'Model 4'};
depths = [9.71, 2.63; 104.1, 15.9; 8.97, 3.75; 3295.2, 127.0];

% آرایه برای ذخیره تصاویر
snapshots = cell(1, nFiles);

for i = 1:nFiles
    % باز کردن فایل
    hFig = openfig(filePaths{i});
    
    % پیدا کردن تمام axes (بدون استفاده از contains)
    allAxes = findall(hFig, 'Type', 'axes');
    
    % حذف axesهایی که افسانه یا نوار رنگ هستند (بر اساس Tag)
    tags = get(allAxes, 'Tag');
    if iscell(tags)
        keep = ~strcmp(tags, 'legend') & ~strcmp(tags, 'Colorbar');
    else
        keep = ~strcmp(tags, 'legend') && ~strcmp(tags, 'Colorbar');
    end
    allAxes = allAxes(keep);
    
    % مرتب‌سازی بر اساس موقعیت (بالا به پایین، چپ به راست)
    pos = get(allAxes, 'Position');
    if iscell(pos)
        pos = cell2mat(pos);
    end
    [~, idx] = sortrows(pos, [2, 1]);  % اول ردیف (y بالا) بعد x
    allAxes = allAxes(idx);
    
    % بررسی تعداد کافی
    if length(allAxes) < 7
        warning('در %s تعداد زیرپلات‌ها کمتر از ۷ است. اسکیپ می‌شود.', filePaths{i});
        close(hFig);
        continue;
    end
    
    % انتخاب زیرپلات هفتم (اندیس ۷) که همان Derivative Zero است
    targetAx = allAxes(7);
    
    % مخفی کردن سایر محورها
    set(allAxes, 'Visible', 'off');
    set(targetAx, 'Visible', 'on');
    
    % گرفتن عکس از محور مورد نظر
    drawnow;
    frame = getframe(targetAx);
    snapshots{i} = frame.cdata;
    
    close(hFig);
end

% ایجاد شکل جدید برای نمایش ترکیبی
hCombined = figure('Name', 'Derivative Zero - Depth Fitting', ...
                   'Position', [100 100 1400 1000], 'Color', 'w');

for i = 1:nFiles
    subplot(2, 2, i);
    imshow(snapshots{i});
    
    % عنوان شامل عمق تخمینی
    titleStr = sprintf('%s (Derivative Zero)\nDeep: %.1f m, Shallow: %.1f m', ...
                       modelNames{i}, depths(i,1), depths(i,2));
    title(titleStr, 'FontSize', 12, 'FontWeight', 'bold');
    
    % برچسب A, B, C, D در گوشه
    text(0.05, 0.95, char('A'+i-1), 'Units', 'normalized', ...
         'FontSize', 18, 'FontWeight', 'bold', 'Color', 'k', ...
         'BackgroundColor', 'w', 'EdgeColor', 'none');
end

sgtitle('Spectral Slope Fitting - Derivative Zero Method', 'FontSize', 14, 'FontWeight', 'bold');

% ذخیره خروجی
[firstPath, ~, ~] = fileparts(filePaths{1});
saveas(hCombined, fullfile(firstPath, 'Combined_DerivativeZero_DepthFitting.png'));
savefig(hCombined, fullfile(firstPath, 'Combined_DerivativeZero_DepthFitting.fig'));

disp('ترکیب با موفقیت انجام شد. فایل ذخیره گردید.');