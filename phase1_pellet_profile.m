function R = phase1_pellet_profile(P)
%PHASE1_PELLET_PROFILE  Phase 1: substrate profile inside one bead.
%
%   R = PHASE1_PELLET_PROFILE() solves steady diffusion with
%   Michaelis-Menten reaction inside one bead of radius P.Rp_large, with
%   the liquid film at its surface, at the inlet concentration. It prints
%   the Thiele modulus and effectiveness factors and draws Figure 1.
%
%   R = PHASE1_PELLET_PROFILE(P) uses the parameters in P (see project_params).

if nargin < 1 || isempty(P), P = project_params(); end
addpath(fullfile(fileparts(mfilename('fullpath')), 'src'));

Rp  = P.Rp_large;
Sb  = P.S_in;
out = pellet_solve(Rp, Sb, P.Vmax0, P);
[phi, phi_gen] = thiele_moduli(Rp, out.Ss, P.Vmax0, P);

% Thickness of the outer shell in which S stays above 1% of its surface value
k = find(out.S >= 0.01*out.Ss, 1, 'first');
if k > 1
    shell = Rp - interp1(out.S(k-1:k), out.r(k-1:k), 0.01*out.Ss);
else
    shell = Rp;   % substrate reaches the centre at more than 1%
end

R.Rp = Rp;          R.Sb = Sb;
R.Ss = out.Ss;      R.Sc = out.Sc;
R.phi = phi;        R.phi_gen = phi_gen;
R.eta_int = out.eta_int;
R.eta_ovr = out.eta_ovr;
R.shell = shell;
R.balance_err = out.balance_err;
R.r = out.r;        R.S = out.S;

if P.verbose
    fprintf('\nPhase 1: substrate inside one bead\n');
    fprintf('  Bead radius, R_p                          %9.3f mm\n', Rp*1e3);
    fprintf('  Thiele modulus, phi                       %9.3f\n', phi);
    fprintf('  Generalised modulus at surface, phi_gen   %9.3f\n', phi_gen);
    fprintf('  Bulk concentration, S_b                   %9.4f mol/m3\n', Sb);
    fprintf('  Surface concentration, S_s                %9.4f mol/m3\n', out.Ss);
    fprintf('  Centre concentration, S_c                 %9.2e mol/m3\n', out.Sc);
    fprintf('  Shell with S above 1%% of S_s              %9.3f mm\n', shell*1e3);
    fprintf('  Internal effectiveness factor, eta_int    %9.4f\n', out.eta_int);
    fprintf('  Overall effectiveness factor, eta_ovr     %9.4f\n', out.eta_ovr);
end

% ---- Figure 1 -----------------------------------------------------------
C  = palette();
fs = [10 9 8];
fig = new_figure(5.0, 3.4);
ax  = axes('Parent', fig, 'Position', [0.13 0.16 0.82 0.68]);
hold(ax, 'on');
ytop = 1.12*Sb;
if shell < Rp
    xs = (Rp - shell)*1e3;
    patch('Parent', ax, 'XData', [xs, Rp*1e3, Rp*1e3, xs], 'YData', [0, 0, ytop, ytop], ...
          'FaceColor', C.shade, 'EdgeColor', 'none');
    text(xs + 0.015*Rp*1e3, 0.55*Sb, 'S > 1% of S_s', 'Parent', ax, ...
         'FontSize', fs(2), 'Color', C.note, 'VerticalAlignment', 'middle');
end
h(1) = plot(ax, out.r*1e3, out.S, '-', 'Color', C.large, 'LineWidth', 1.6);
h(2) = plot(ax, [0, Rp*1e3], out.Ss*[1 1], '--', 'Color', C.ref, 'LineWidth', 1);
h(3) = plot(ax, [0, Rp*1e3], Sb*[1 1], ':', 'Color', C.ideal, 'LineWidth', 1.2);
hold(ax, 'off');
xlim(ax, [0, Rp*1e3]);
ylim(ax, [0, ytop]);
if shell < Rp
    ttl = sprintf('Only the outer %.2f mm of the bead sees substrate', shell*1e3);
else
    ttl = sprintf('Substrate reaches the centre at %.0f%% of S_s', 100*out.Sc/out.Ss);
end
style_axes(ax, 'Radial position, r (mm)', 'Substrate, S (mol m^{-3})', ttl, '', fs);
add_legend(ax, h, {sprintf('inside the bead, R_p = %.2g mm', Rp*1e3), ...
                   sprintf('bead surface, S_s = %.3f', out.Ss), ...
                   sprintf('bulk liquid, S_b = %.2f', Sb)}, 'west', fs);
text(0.02, 0.20, sprintf('\\eta_{int} = %.3f,  \\eta_{ovr} = %.3f', out.eta_int, out.eta_ovr), ...
     'Parent', ax, 'Units', 'normalized', 'FontSize', fs(2), 'Color', C.note);
save_figure(fig, 'fig1_pellet_profile', P);
R.fig = fig;
end
