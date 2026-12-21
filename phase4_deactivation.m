function R = phase4_deactivation(P)
%PHASE4_DEACTIVATION  Phase 4: 30 days of enzyme deactivation at constant flow.
%
%   R = PHASE4_DEACTIVATION() lets the enzyme in the selected bead
%   (P.Rp_design) lose activity at first order, Vmax(t) = Vmax0*exp(-kd*t)
%   with the half-life P.t_half_days. Deactivation takes days and the
%   liquid passes through in minutes, so each day is solved as a steady
%   state (quasi-steady). It finds when conversion at the nominal flow
%   falls below P.X_spec and draws Figure 4.
%
%   R = PHASE4_DEACTIVATION(P) uses the parameters in P (see project_params).

if nargin < 1 || isempty(P), P = project_params(); end
addpath(fullfile(fileparts(mfilename('fullpath')), 'src'));

t  = P.t_days;
nt = numel(t);
Vm = P.Vmax0*exp(-P.kd*t);
X      = zeros(1, nt);
eta_in = zeros(1, nt);
tabs   = zeros(nt, numel(P.S_grid));
for n = 1:nt
    tabs(n, :) = eta_table(P.Rp_design, Vm(n), P);
    eta_in(n)  = interp1(P.S_grid, tabs(n, :), P.S_in, 'pchip');   % at the inlet concentration
    X(n)       = outlet_conversion(tabs(n, :), Vm(n), P.Q_nom, P);
end
t_below = crossing_time(t, X, P.X_spec);

R.t_days = t;
R.Vmax = Vm;
R.activity_pct = 100*Vm/P.Vmax0;
R.X = X;
R.eta_in = eta_in;
R.t_below = t_below;
R.eta_tabs = tabs;                       % reused by Phase 5
R.key = table_key(P);

if P.verbose
    fprintf('\nPhase 4: enzyme deactivation at constant flow (R_p = %.2f mm, half-life %g days)\n', ...
            P.Rp_design*1e3, P.t_half_days);
    for d = [0, 15, 30]
        n = find(abs(t - d) < 1e-9, 1);
        if ~isempty(n)
            fprintf('  Day %2d: activity %5.1f%% | inlet eta %.3f | outlet conversion %5.1f%%\n', ...
                    d, R.activity_pct(n), eta_in(n), X(n));
        end
    end
    if isnan(t_below)
        fprintf('  Conversion stays above the %g%% specification for all %g days\n', P.X_spec, t(end));
    else
        fprintf('  Conversion falls below the %g%% specification after %.1f days\n', P.X_spec, t_below);
    end
end

% ---- Figure 4 -----------------------------------------------------------
C  = palette();
fs = [10 9 8];
fig = new_figure(7.2, 3.0);

ax1 = axes('Parent', fig, 'Position', [0.075 0.17 0.40 0.66]);
ylo = max(0, 10*floor(min(X)/10) - 5);
hold(ax1, 'on');
plot(ax1, [t(1), t(end)], P.X_spec*[1 1], '--', 'Color', C.ref, 'LineWidth', 1);
line_with_markers(ax1, t, X, C.constant, '-', 'w');
text(t(end), P.X_spec + 1, sprintf('specification, %g%%', P.X_spec), 'Parent', ax1, ...
     'FontSize', fs(2), 'Color', C.note, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
if ~isnan(t_below)
    plot(ax1, t_below*[1 1], [ylo, P.X_spec], ':', 'Color', C.ref, 'LineWidth', 1);
    text(t_below - 0.6, ylo + 0.06*(102 - ylo), sprintf('%.1f days', t_below), 'Parent', ax1, ...
         'FontSize', fs(2), 'Color', C.note, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
    ttl1 = sprintf('Constant flow: below %g%% after %.1f days', P.X_spec, t_below);
else
    ttl1 = sprintf('Constant flow stays above %g%%', P.X_spec);
end
hold(ax1, 'off');
xlim(ax1, [t(1), t(end)]);
ylim(ax1, [ylo, 102]);
style_axes(ax1, 'Time on stream (days)', ...
           sprintf('Outlet conversion at %.0f mL/min (%%)', P.Q_nom*6e7), ttl1, 'a', fs);

ax2 = axes('Parent', fig, 'Position', [0.585 0.17 0.40 0.66]);
hold(ax2, 'on');
plot(ax2, t, R.activity_pct, '-', 'Color', C.sweep, 'LineWidth', 1.5);
line_with_markers(ax2, t, 100*eta_in, C.design, '-', 'w');
hold(ax2, 'off');
xlim(ax2, [t(1), t(end)]);
ylim(ax2, [0, 105]);
if eta_in(end) > eta_in(1)
    ttl2 = 'Enzyme decays; effectiveness rises';
else
    ttl2 = 'Enzyme activity and effectiveness';
end
style_axes(ax2, 'Time on stream (days)', 'Activity or effectiveness (%)', ttl2, 'b', fs);
% Label the two lines directly, clear of the data
mid = ceil(nt/2);
i0 = find(t >= t(1) + 0.3*(t(end) - t(1)), 1);
text(t(end), max(R.activity_pct(i0:end)) + 5, ...
     sprintf('enzyme activity: %.0f%% on day %g', R.activity_pct(end), t(end)), ...
     'Parent', ax2, 'FontSize', fs(2), 'Color', C.sweep, ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
text(t(end), 100*min(eta_in(mid:end)) - 3, ...
     sprintf('inlet effectiveness, \\eta_{ovr}: %.2f \\rightarrow %.2f', eta_in(1), eta_in(end)), ...
     'Parent', ax2, 'FontSize', fs(2), 'Color', C.design, ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
save_figure(fig, 'fig4_deactivation', P);
R.fig = fig;
end
