function R = phase2_thiele_sweep(P)
%PHASE2_THIELE_SWEEP  Phase 2: effectiveness factor against bead size.
%
%   R = PHASE2_THIELE_SWEEP() solves the bead model for every radius in
%   P.Rp_sweep2, each solve starting from the last. It compares the result
%   with first-order kinetics and with the large-modulus limit, finds the
%   largest bead whose internal effectiveness meets P.eta_target (the rule
%   used by Pellet Size Designer) and draws Figure 2.
%
%   R = PHASE2_THIELE_SWEEP(P) uses the parameters in P (see project_params).

if nargin < 1 || isempty(P), P = project_params(); end
addpath(fullfile(fileparts(mfilename('fullpath')), 'src'));

Rps = P.Rp_sweep2;
n   = numel(Rps);
[eta_int, eta_ovr, Ss, phi, phi_gen, bal] = deal(zeros(1, n));
if P.verbose
    fprintf('\nPhase 2: effectiveness factor against bead size\n');
end
prev = [];
for i = 1:n
    out  = pellet_solve(Rps(i), P.S_in, P.Vmax0, P, prev);
    prev = out;
    eta_int(i) = out.eta_int;
    eta_ovr(i) = out.eta_ovr;
    Ss(i)      = out.Ss;
    bal(i)     = out.balance_err;
    [phi(i), phi_gen(i)] = thiele_moduli(Rps(i), out.Ss, P.Vmax0, P);
    if P.verbose
        fprintf('  [%02d/%02d] R_p = %6.3f mm | phi = %6.3f | eta_int = %6.4f | eta_ovr = %6.4f\n', ...
                i, n, Rps(i)*1e3, phi(i), eta_int(i), eta_ovr(i));
    end
end

% Largest bead that meets the effectiveness target (Pellet Size Designer rule)
[Rp_star, o_star] = design_radius(P);
o_design = pellet_solve(P.Rp_design, P.S_in, P.Vmax0, P);
o_large  = pellet_solve(P.Rp_large,  P.S_in, P.Vmax0, P);
phi_star   = thiele_moduli(Rp_star,     o_star.Ss,   P.Vmax0, P);
phi_design = thiele_moduli(P.Rp_design, o_design.Ss, P.Vmax0, P);
phi_large  = thiele_moduli(P.Rp_large,  o_large.Ss,  P.Vmax0, P);
film_pct   = 100*max(abs(eta_ovr - eta_int)./eta_int);

R.Rp = Rps;  R.phi = phi;  R.phi_gen = phi_gen;
R.eta_int = eta_int;  R.eta_ovr = eta_ovr;  R.Ss = Ss;  R.balance_err = bal;
R.Rp_star = Rp_star;
R.D_star  = 2*Rp_star;
R.centre_pct_star = 100*o_star.Sc/o_star.Ss;
R.eta_int_design  = o_design.eta_int;
R.eta_int_large   = o_large.eta_int;
R.film_pct = film_pct;

if P.verbose
    fprintf('  Largest bead with eta_int >= %.2f: R_p = %.4f mm (diameter %.4f mm)\n', ...
            P.eta_target, Rp_star*1e3, 2*Rp_star*1e3);
    fprintf('    centre concentration there: %.1f%% of the surface value\n', R.centre_pct_star);
    fprintf('  Selected bead R_p = %.2f mm: eta_int = %.4f\n', P.Rp_design*1e3, o_design.eta_int);
    fprintf('  The liquid film lowers eta by at most %.2f%% over this range\n', film_pct);
end

% ---- Figure 2 -----------------------------------------------------------
% Reference curves: first-order kinetics (exact) and the large-modulus limit
phi_line  = logspace(log10(0.8*min(phi)), log10(1.25*max(phi)), 200);
eta_first = (1./phi_line).*(1./tanh(3*phi_line) - 1./(3*phi_line));
show_lim  = 1./phi_gen <= 1;

C  = palette();
fs = [10 9 8];
fig = new_figure(5.0, 3.7);
ax  = axes('Parent', fig, 'Position', [0.13 0.15 0.82 0.71]);
hold(ax, 'on');
h(1) = line_with_markers(ax, phi, eta_int, C.sweep, '-', C.sweep);
h(2) = plot(ax, phi_line, eta_first, ':', 'Color', C.ref, 'LineWidth', 1.3);
h(3) = plot(ax, phi(show_lim), 1./phi_gen(show_lim), '-.', 'Color', C.ideal, 'LineWidth', 1);
plot(ax, phi_star, o_star.eta_int, 'd', 'MarkerSize', 8, ...
     'MarkerFaceColor', C.designer, 'MarkerEdgeColor', 'k');
plot(ax, phi_design, o_design.eta_int, 'o', 'MarkerSize', 7, ...
     'MarkerFaceColor', C.design, 'MarkerEdgeColor', 'k');
plot(ax, phi_large, o_large.eta_int, 's', 'MarkerSize', 7, ...
     'MarkerFaceColor', C.large, 'MarkerEdgeColor', 'k');
text(phi_star/1.12, o_star.eta_int*1.12, ...
     sprintf('R_p = %.2f mm (D = %.2f mm)', Rp_star*1e3, 2*Rp_star*1e3), 'Parent', ax, ...
     'FontSize', fs(2), 'Color', C.designer*0.8, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
text(0.05, 0.31, sprintf('The liquid film lowers \\eta by less than %.1f%%.', ceil(10*film_pct)/10), ...
     'Parent', ax, 'Units', 'normalized', 'FontSize', fs(2), 'Color', C.note, ...
     'HorizontalAlignment', 'left');
text(phi_design*1.15, o_design.eta_int*1.03, sprintf('R_p = %.2f mm', P.Rp_design*1e3), ...
     'Parent', ax, 'FontSize', fs(2), 'Color', C.design, 'VerticalAlignment', 'bottom');
text(phi_large*1.15, o_large.eta_int*1.03, sprintf('R_p = %.1f mm', P.Rp_large*1e3), ...
     'Parent', ax, 'FontSize', fs(2), 'Color', C.large, 'VerticalAlignment', 'bottom');
hold(ax, 'off');
set(ax, 'XScale', 'log', 'YScale', 'log', ...
        'XTick', [0.1 0.2 0.5 1 2 5 10], 'XTickLabel', {'0.1', '0.2', '0.5', '1', '2', '5', '10'}, ...
        'YTick', [0.05 0.1 0.2 0.5 1], 'YTickLabel', {'0.05', '0.1', '0.2', '0.5', '1'});
xlim(ax, [phi_line(1), phi_line(end)]);
ylim(ax, [0.05, 1.4]);
ttl = sprintf('\\eta_{int} \\geq %.2f needs R_p \\leq %.2f mm', P.eta_target, Rp_star*1e3);
style_axes(ax, 'Thiele modulus, \phi = (R_p/3)(V_{max}/D_{eff}K_m)^{1/2}', ...
           'Effectiveness factor, \eta', ttl, '', fs);
add_legend(ax, h, {'Michaelis-Menten, \eta_{int}', 'first-order kinetics (exact)', ...
                   'large-\phi limit, 1/\phi_{gen}'}, 'southwest', fs);
save_figure(fig, 'fig2_thiele_sweep', P);
R.fig = fig;
end
