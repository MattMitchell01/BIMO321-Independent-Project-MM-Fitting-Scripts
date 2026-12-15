%% MM_overlay_figure.m
% Overlaid Michaelis-Menten plot for beta-gal + ONPG at 5 temperatures.
%
% WHAT IS PLOTTED
%   y-axis: v0/[E]T (s^-1), turnover per enzyme. Each temperature used a
%   different enzyme concentration, so dividing by [E]T makes the curves
%   directly comparable. Since kcat = Vmax/[E]T, this is done by multiplying
%   v0 by kcat/Vmax, so each curve's asymptote equals kcat for that temperature.
%   Raw (un-normalized) Vmax and KM are printed to the Command Window.
%
% Fits are nonlinear least-squares fits of v = Vmax*[S]/(KM + [S]) to every
% replicate at each temperature. Uses only base MATLAB (fminsearch), so no
% toolboxes are needed.

clear; clc; close all;

%% ---------------- DATA ----------------
S = [50 50 50 100 100 100 150 150 150 200 200 200 250 250 250 ...
     300 300 300 500 500 500 1000 1000 1000]';          % [ONPG], uM

% Columns: 4, 15, 25, 30, 40 C   (raw v0, same units as your data sheet)
V = [0.00666667 0.008       0.007111111 0.012666667 0.007777778
     0.00577778 0.009       0.006666667 0.011333333 0.012222222
     0.00755556 0.008444444 0.007777778 0.012888889 0.012
     0.014      0.014444444 0.016222222 0.018       0.013555556
     0.01222222 0.014666667 0.014444444 0.016888889 0.012888889
     0.01333333 0.015333333 0.013777778 0.017777778 0.013555556
     0.01777778 0.017333333 0.023111111 0.018888889 0.017777778
     0.01488889 0.018       0.021555556 0.019333333 0.018444444
     0.01644444 0.017333333 0.022       0.021111111 0.018222222
     0.01755556 0.020444444 0.022888889 0.023555556 0.019777778
     0.02155556 0.021111111 0.024222222 0.022444444 0.019555556
     0.02466667 0.020       0.023777778 0.022888889 0.018888889
     0.02066667 0.021555556 0.026222222 0.019333333 0.021555556
     0.024      0.021777778 0.026666667 0.019333333 0.021111111
     0.02044444 0.021777778 0.026888889 0.018666667 0.021555556
     0.02222222 0.022666667 0.031333333 0.020222222 0.024
     0.02733333 0.022222222 0.030888889 0.020222222 0.024222222
     0.02355556 0.022       0.03        0.022888889 0.023555556
     0.02977778 0.022444444 0.030222222 0.023111111 0.027111111
     0.02911111 0.022       0.030666667 0.020444444 0.026666667
     0.02777778 0.022444444 0.030888889 0.024       0.026666667
     0.03066667 0.023777778 0.032444444 0.025555556 0.030222222
     0.03155556 0.026       0.031111111 0.025555556 0.030888889
     0.032      0.027       0.031555556 0.026888889 0.032222222];

T  = [4 15 25 30 40];          % deg C

% *** ENTER YOUR kcat VALUES (s^-1) for 4, 15, 25, 30, 40 C ***
% (values calculated from the raw Vmax fits, 0.475 mg/mL stock, 116,248 Da monomer; swap in your own if they differ)
kcat = [78.7 172.3 317.1 422.4 858.2];


%% ---------------- PLOT OPTIONS ----------------
showReplicates = false;   % true = plot every replicate; false = mean +/- SD
colors = [0.145 0.490 0.878    % 4 C   blue
          0.957 0.447 0.188    % 15 C  orange
          0.000 0.722 0.580    % 25 C  aqua
          0.949 0.651 0.000    % 30 C  yellow
          0.933 0.498 0.675];  % 40 C  pink
markers = {'o','s','^','d','v'};

%% ---------------- FIT + PLOT ----------------
mm  = @(p, s) p(1) .* s ./ (p(2) + s);           % p = [Vmax, KM]
Sfit = linspace(0, 1050, 500)';
Su   = unique(S);

results = zeros(numel(T), 5);   % [T, Vmax (raw), SE Vmax, KM, SE KM]
hData   = gobjects(numel(T), 1);

figure('Color', 'w', 'Position', [100 100 900 560]);
axes('Position', [0.1766 0.1537 0.6131 0.7713]); hold on;

for k = 1:numel(T)
    v = V(:, k);

    % Fit raw v0 (log-parameters keep Vmax and KM positive)
    sse  = @(lp) sum((v - mm(exp(lp), S)).^2);
    lp0  = log([max(v), 150]);
    lp   = fminsearch(sse, lp0, optimset('TolX', 1e-10, 'TolFun', 1e-14, 'MaxFunEvals', 1e5, 'MaxIter', 1e5));
    p    = exp(lp);
    % Standard errors of the fit parameters (from the Jacobian at the best fit)
    J    = [S ./ (p(2) + S), -p(1) .* S ./ (p(2) + S).^2];
    s2   = sum((v - mm(p, S)).^2) / (numel(v) - 2);   % residual variance
    se   = sqrt(diag(s2 * inv(J' * J)));
    results(k, :) = [T(k), p(1), se(1), p(2), se(2)];

    % Convert to turnover per enzyme: v0/[E]T = v0 * kcat/Vmax  (units s^-1)
    scale = kcat(k) / p(1);
    vN = v * scale;
    plot(Sfit, mm(p, Sfit) * scale, '-', 'Color', colors(k, :), 'LineWidth', 2, ...
         'HandleVisibility', 'off');

    if showReplicates
        hData(k) = plot(S, vN, markers{k}, 'MarkerSize', 8, ...
            'MarkerFaceColor', colors(k, :), 'MarkerEdgeColor', 'w', ...
            'DisplayName', sprintf('%d %cC', T(k), char(176)));
    else
        m  = arrayfun(@(s) mean(vN(S == s)), Su);
        sd = arrayfun(@(s) std(vN(S == s)),  Su);
        hData(k) = errorbar(Su, m, sd, markers{k}, 'MarkerSize', 8, ...
            'Color', colors(k, :), 'MarkerFaceColor', colors(k, :), ...
            'MarkerEdgeColor', 'w', 'LineStyle', 'none', 'LineWidth', 1, 'CapSize', 5, ...
            'DisplayName', sprintf('%d %cC', T(k), char(176)));
    end
end

%% ---------------- AXES & LABELS (from your edited figure's generated code) ----------------
ax = gca;
xlabel('[ONPG] (\muM)', 'FontName', 'Arial');
ylabel('v_0/[E]_T (s^{-1})');
xlim([0 1050]); ylim([0 inf]);
box(ax, 'on');
set(ax, 'FontName', 'Arial', 'FontSize', 18, 'GridAlpha', 0.12, 'LineWidth', 1.5, ...
        'TickDir', 'out', 'YGrid', 'on');
hold off;

lgd = legend(hData, 'Location', 'eastoutside', 'FontSize', 16);
title(lgd, 'Temperature');
legend boxoff;

%% ---------------- RESULTS TABLE ----------------
% Raw, UNADJUSTED fit parameters (NOT multiplied by the enzyme dilution factor).
% SD = standard error of each fitted parameter, same method as the ic50.org Km/Vmax tool.
% Vmax is in the same units as your raw v0 data; KM is in uM.
fprintf('\nRAW Michaelis-Menten fit parameters (not multiplied by dilution factor)\n');
fprintf('%-6s %-12s %-12s %-10s %-10s\n', 'T (C)', 'Vmax', 'Vmax SD', 'KM (uM)', 'KM SD');
for k = 1:numel(T)
    fprintf('%-6d %-12.5g %-12.5g %-10.5g %-10.5g\n', results(k, :));
end
fprintf(['\nNote: the plotted asymptotes equal kcat (s^-1). Raw Vmax above is in your ' ...
         'original v0 units.\n']);

% Also save the raw values to a spreadsheet-friendly file
resTable = array2table(results, 'VariableNames', ...
    {'T_C', 'Vmax_raw', 'SE_Vmax', 'KM_uM', 'SE_KM'});
writetable(resTable, 'MM_fit_parameters_raw.csv');

% exportgraphics(gcf, 'Figure2_MM_overlay.png', 'Resolution', 300);