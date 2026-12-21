function R = phase3_packed_bed(P)
%PHASE3_PACKED_BED  Phase 3: conversion along the packed-bed reactor.
%
%   R = PHASE3_PACKED_BED() builds an effectiveness table for each bead in
%   [P.Rp_large, P.Rp_design] from the bead model, then solves the
%   plug-flow balance along the bed with ode15s at the nominal flow. It
%   compares both beads with beads that have no diffusion limit and draws
%   Figure 3.
%
%   R = PHASE3_PACKED_BED(P) uses the parameters in P (see project_params).

if nargin < 1 || isempty(P), P = project_params(); end
addpath(fullfile(fileparts(mfilename('fullpath')), 'src'));

beads = [P.Rp_large, P.Rp_design];
bed   = cell(1, 2);
for c = 1:2
    tab = eta_table(beads(c), P.Vmax0, P);
    bed{c} = packed_bed(tab, P.Vmax0, P.Q_nom, P);
end
ideal = packed_bed(1, P.Vmax0, P.Q_nom, P);
tau   = P.L_bed*P.eps/P.u_nom;     % time the liquid spends in the bed (s)

R.Rp = beads;
R.bed = bed;
R.ideal = ideal;
R.tau_s = tau;
R.X_out = [bed{1}.X_out, bed{2}.X_out];
R.X_out_ideal = ideal.X_out;
R.eta_in  = [bed{1}.eta(1),   bed{2}.eta(1)];
R.eta_out = [bed{1}.eta(end), bed{2}.eta(end)];
R.eta_mean = [bed{1}.eta_mean, bed{2}.eta_mean];

if P.verbose
    fprintf('\nPhase 3: packed-bed reactor at nominal flow\n');
    fprintf('  Flow %.0f mL/min | superficial velocity %.3f mm/s | liquid residence time %.2f min\n', ...
            P.Q_nom*6e7, P.u_nom*1e3, tau/60);
    for c = 1:2
        fprintf(['  R_p = %.2f mm: outlet conversion %6.2f%% | effectiveness ' ...
                 'inlet %.3f, outlet %.3f, bed average %.3f\n'], ...
                beads(c)*1e3, bed{c}.X_out, bed{c}.eta(1), bed{c}.eta(end), bed{c}.eta_mean);
    end
    fprintf('  No diffusion limit (eta = 1): outlet conversion %6.2f%%\n', ideal.X_out);
end

% ---- Figure 3 -----------------------------------------------------------
C    = palette();
fs   = [10 9 8];
cols = {C.large, C.design};
fig  = new_figure(7.2, 3.3);

ax1 = axes('Parent', fig, 'Position', [0.075 0.16 0.40 0.68]);
hold(ax1, 'on');
for c = 1:2
    h(c) = plot(ax1, bed{c}.z, bed{c}.X, '-', 'Color', cols{c}, 'LineWidth', 1.6);
end
h(3) = plot(ax1, ideal.z, ideal.X, '--', 'Color', C.ideal, 'LineWidth', 1.2);
hold(ax1, 'off');
xlim(ax1, [0, P.L_bed]);
ylim(ax1, [0, 105]);
if bed{2}.X_out > bed{1}.X_out
    ttl1 = 'Smaller beads come closer to ideal';
else
    ttl1 = 'Conversion along the bed';
end
style_axes(ax1, 'Position along the bed, z (m)', 'Conversion, X (%)', ttl1, 'a', fs);
labs1 = cell(1, 3);
for c = 1:2
    labs1{c} = sprintf('R_p = %.2g mm: %.1f%%', beads(c)*1e3, bed{c}.X_out);
end
labs1{3} = sprintf('ideal (\\eta = 1): %.1f%%', ideal.X_out);
add_legend(ax1, h, labs1, 'southeast', fs);

ax2 = axes('Parent', fig, 'Position', [0.585 0.16 0.40 0.68]);
hold(ax2, 'on');
for c = 1:2
    g(c) = plot(ax2, bed{c}.z, bed{c}.eta, '-', 'Color', cols{c}, 'LineWidth', 1.6);
end
hold(ax2, 'off');
xlim(ax2, [0, P.L_bed]);
ylim(ax2, [0, 1.05]);
if all(diff(bed{1}.eta) <= 1e-12) && all(diff(bed{2}.eta) <= 1e-12)
    ttl2 = 'Effectiveness falls along the bed';
else
    ttl2 = 'Effectiveness along the bed';
end
style_axes(ax2, 'Position along the bed, z (m)', 'Overall effectiveness, \eta_{ovr}', ttl2, 'b', fs);
labs2 = cell(1, 2);
for c = 1:2
    labs2{c} = sprintf('R_p = %.2g mm: %.2f \\rightarrow %.2f', beads(c)*1e3, bed{c}.eta(1), bed{c}.eta(end));
end
add_legend(ax2, g, labs2, 'northeast', fs);
save_figure(fig, 'fig3_packed_bed', P);
R.fig = fig;
end
