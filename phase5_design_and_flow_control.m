function R = phase5_design_and_flow_control(P, R4)
%PHASE5_DESIGN_AND_FLOW_CONTROL  Phase 5: bead size trade-off and flow schedule.
%
%   R = PHASE5_DESIGN_AND_FLOW_CONTROL() has two parts.
%   Part A: for the radii in P.Rp_sweep5, outlet conversion on day 0 at
%   the nominal flow, and the Ergun pressure drop. The selected bead
%   (P.Rp_design) and the bead from the Pellet Size Designer rule are
%   marked.
%   Part B: as the enzyme in the selected bead deactivates, the feed flow
%   is lowered each day so that outlet conversion stays at P.X_setpoint.
%   This is the largest flow that meets the target, so it gives the most
%   product. It is compared with running at constant nominal flow.
%   Draws Figure 5.
%
%   R = PHASE5_DESIGN_AND_FLOW_CONTROL(P, R4) uses the parameters in P and
%   reuses the daily effectiveness tables from Phase 4 (R4) when they were
%   computed with the same inputs.

if nargin < 1 || isempty(P), P = project_params(); end
addpath(fullfile(fileparts(mfilename('fullpath')), 'src'));

% ---- Part A: bead size, day 0, nominal flow -----------------------------
Rps = P.Rp_sweep5;
nR  = numel(Rps);
X0  = zeros(1, nR);
for i = 1:nR
    X0(i) = outlet_conversion(eta_table(Rps(i), P.Vmax0, P), P.Vmax0, P.Q_nom, P);
end
dP0 = ergun_dp(Rps, P.Q_nom, P)/1e5;                        % bar

Rp_star   = design_radius(P);                              % Pellet Size Designer rule
mark_Rp   = [Rp_star, P.Rp_design];
mark_X0   = zeros(1, 2);
for m = 1:2
    mark_X0(m) = outlet_conversion(eta_table(mark_Rp(m), P.Vmax0, P), P.Vmax0, P.Q_nom, P);
end
mark_dP = ergun_dp(mark_Rp, P.Q_nom, P)/1e5;              % exact, not interpolated

% ---- Part B: flow schedule over the campaign ----------------------------
t  = P.t_days;
nt = numel(t);
Vm = P.Vmax0*exp(-P.kd*t);
reuse = nargin > 1 && ~isempty(R4) && isfield(R4, 'key') && isequal(R4.key, table_key(P));
Q       = zeros(1, nt);
X_const = zeros(1, nt);
for n = 1:nt
    if reuse
        tab = R4.eta_tabs(n, :);
    else
        tab = eta_table(P.Rp_design, Vm(n), P);
    end
    X_const(n) = outlet_conversion(tab, Vm(n), P.Q_nom, P);
    f  = @(q) outlet_conversion(tab, Vm(n), q, P) - P.X_setpoint;
    fa = f(P.Q_bracket(1));
    fb = f(P.Q_bracket(2));
    if fa*fb > 0
        error('phase5:bracket', ['Day %g: %g%% conversion is not reached for flows between ' ...
              '%.3g and %.3g m^3/s (outlet conversion %.1f%% and %.1f%%). ' ...
              'Widen P.Q_bracket in project_params.'], t(n), P.X_setpoint, ...
              P.Q_bracket(1), P.Q_bracket(2), fa + P.X_setpoint, fb + P.X_setpoint);
    end
    Q(n) = fzero(f, P.Q_bracket);
end

% Product and productivity
prod_adj = trapz(t*86400, Q*P.S_in*P.X_setpoint/100);      % mol, adjusted flow
t_below  = crossing_time(t, X_const, P.X_spec);
if isnan(t_below), t_on = t(end); else, t_on = t_below; end
tt  = linspace(t(1), t_on, 400);
Xtt = interp1(t, X_const, tt, 'pchip');
prod_const = trapz(tt*86400, P.Q_nom*P.S_in*Xtt/100);      % mol made on spec at constant flow
V_bed_L  = P.A_bed*P.L_bed*1e3;
STY      = prod_adj/V_bed_L/((t(end) - t(1))*24);          % mol per litre of bed per hour
dP_sched = ergun_dp(P.Rp_design, Q, P)/1e5;                % bar, along the schedule

R.Rp = Rps;  R.X0 = X0;  R.dP0_bar = dP0;
R.Rp_star = Rp_star;
R.X0_star = mark_X0(1);   R.dP_star_bar = mark_dP(1);
R.X0_design = mark_X0(2); R.dP_design_bar = mark_dP(2);
R.t_days = t;  R.Q = Q;  R.Q_mLmin = Q*6e7;  R.X_const = X_const;
R.t_below = t_below;
R.product_adjusted_mol = prod_adj;
R.product_constant_onspec_mol = prod_const;
R.STY = STY;
R.dP_peak_bar = max(dP_sched);

if P.verbose
    fprintf('\nPhase 5: bead size and flow schedule\n');
    fprintf('  Part A: day 0, nominal flow %.0f mL/min\n', P.Q_nom*6e7);
    fprintf('     R_p (mm)   conversion (%%)   pressure drop (bar)\n');
    for i = 1:nR
        fprintf('     %7.3f      %8.3f          %8.4f\n', Rps(i)*1e3, X0(i), dP0(i));
    end
    fprintf('  Selected bead, R_p = %.3f mm: conversion %.2f%%, pressure drop %.4f bar\n', ...
            P.Rp_design*1e3, mark_X0(2), mark_dP(2));
    fprintf('  Bead from the eta_int >= %.2f rule, R_p = %.3f mm: conversion %.2f%%, pressure drop %.4f bar\n', ...
            P.eta_target, Rp_star*1e3, mark_X0(1), mark_dP(1));
    fprintf('  Part B: flow adjusted to hold %g%% conversion (R_p = %.2f mm)\n', ...
            P.X_setpoint, P.Rp_design*1e3);
    fprintf('     Flow: %.1f mL/min on day %g, %.1f mL/min on day %g\n', ...
            Q(1)*6e7, t(1), Q(end)*6e7, t(end));
    fprintf('     Peak pressure drop during the schedule: %.4f bar\n', R.dP_peak_bar);
    fprintf('     Product in %g days: %.1f mol at %g%% conversion\n', t(end) - t(1), prod_adj, P.X_setpoint);
    if isnan(t_below)
        fprintf('     Constant flow: %.1f mol, on spec throughout\n', prod_const);
    else
        fprintf('     Constant flow: %.1f mol made before conversion fell below %g%% (day %.1f)\n', ...
                prod_const, P.X_spec, t_below);
    end
    fprintf('     Mean space-time yield: %.4f mol per litre of bed per hour\n', STY);
end

% ---- Figure 5 -----------------------------------------------------------
C  = palette();
fs = [10 9 8];
fig = new_figure(7.2, 5.6);
pos = {[0.085 0.595 0.39 0.32], [0.59 0.595 0.39 0.32], ...
       [0.085 0.095 0.39 0.32], [0.59 0.095 0.39 0.32]};
mk  = {'d', 'o'};
mkc = {C.designer, C.design};
mks = [8, 7];

% (a) conversion against bead size
ax = axes('Parent', fig, 'Position', pos{1});
hold(ax, 'on');
line_with_markers(ax, Rps*1e3, X0, C.sweep, '-', C.sweep);
for m = 1:2
    hm(m) = plot(ax, mark_Rp(m)*1e3, mark_X0(m), mk{m}, 'MarkerSize', mks(m), ...
                 'MarkerFaceColor', mkc{m}, 'MarkerEdgeColor', 'k');
end
hold(ax, 'off');
xlim(ax, [0, 1.05*max(Rps)*1e3]);
ylim(ax, [5*floor(min(X0)/5) - 5, 101]);
if all(diff(X0) < 0), ttl = 'Bigger beads convert less'; else, ttl = 'Conversion against bead size'; end
style_axes(ax, 'Bead radius, R_p (mm)', 'Outlet conversion, day 0 (%)', ttl, 'a', fs);
add_legend(ax, hm, {sprintf('\\eta_{int} \\geq %.2f rule: %.2f mm', P.eta_target, Rp_star*1e3), ...
                    sprintf('selected bead: %.2f mm', P.Rp_design*1e3)}, 'southwest', fs);

% (b) pressure drop against bead size
ax = axes('Parent', fig, 'Position', pos{2});
hold(ax, 'on');
line_with_markers(ax, Rps*1e3, dP0, C.sweep, '-', C.sweep);
for m = 1:2
    plot(ax, mark_Rp(m)*1e3, mark_dP(m), mk{m}, 'MarkerSize', mks(m), ...
         'MarkerFaceColor', mkc{m}, 'MarkerEdgeColor', 'k');
end
text(mark_Rp(2)*1e3*1.15, mark_dP(2)*1.25, sprintf('%.3f bar', mark_dP(2)), 'Parent', ax, ...
     'FontSize', fs(2), 'Color', C.design, 'VerticalAlignment', 'bottom');
hold(ax, 'off');
set(ax, 'YScale', 'log', 'YTick', [0.001 0.003 0.01 0.03 0.1 0.3 1], ...
        'YTickLabel', {'0.001', '0.003', '0.01', '0.03', '0.1', '0.3', '1'});
xlim(ax, [0, 1.05*max(Rps)*1e3]);
ylim(ax, [10^floor(log10(min(dP0))), 10^ceil(log10(max(dP0)))]);
style_axes(ax, 'Bead radius, R_p (mm)', 'Pressure drop, nominal flow (bar)', ...
           'Bigger beads cut pressure drop', 'b', fs);

% (c) flow schedule
ax = axes('Parent', fig, 'Position', pos{3});
hold(ax, 'on');
plot(ax, [t(1), t(end)], P.Q_nom*6e7*[1 1], '--', 'Color', C.ref, 'LineWidth', 1);
line_with_markers(ax, t, Q*6e7, C.design, '-', 'w');
text(t(end), P.Q_nom*6e7, sprintf('nominal flow, %.0f mL/min', P.Q_nom*6e7), 'Parent', ax, ...
     'FontSize', fs(2), 'Color', C.note, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
hold(ax, 'off');
xlim(ax, [t(1), t(end)]);
ylim(ax, [0, 1.12*max(max(Q), P.Q_nom)*6e7]);
style_axes(ax, 'Time on stream (days)', 'Feed flow, Q (mL/min)', ...
           sprintf('Flow that holds %g%% conversion', P.X_setpoint), 'c', fs);

% (d) conversion with and without the schedule
ax = axes('Parent', fig, 'Position', pos{4});
ylo = max(0, 10*floor(min(X_const)/10) - 5);
hold(ax, 'on');
plot(ax, [t(1), t(end)], P.X_spec*[1 1], ':', 'Color', C.ref, 'LineWidth', 1.2);
g(1) = plot(ax, t, P.X_setpoint*ones(1, nt), '-', 'Color', C.design, 'LineWidth', 1.8);
g(2) = line_with_markers(ax, t, X_const, C.constant, '--', 'w');
text(t(end), P.X_spec - 1, sprintf('specification, %g%%', P.X_spec), 'Parent', ax, ...
     'FontSize', fs(2), 'Color', C.note, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
hold(ax, 'off');
xlim(ax, [t(1), t(end)]);
ylim(ax, [ylo, 102]);
style_axes(ax, 'Time on stream (days)', 'Outlet conversion (%)', ...
           'Adjusted flow stays on spec', 'd', fs);
add_legend(ax, g, {sprintf('flow adjusted (panel c): %g%%', P.X_setpoint), ...
                   sprintf('constant flow, %.0f mL/min', P.Q_nom*6e7)}, 'southwest', fs);
save_figure(fig, 'fig5_design_and_flow_control', P);
R.fig = fig;
end
