function R = run_all()
%RUN_ALL  Runs Phases 1 to 5, saves the figures and the key numbers.
%
%   R = RUN_ALL() runs every phase with the parameters in project_params,
%   saves Figures 0 to 5 as PNG files in figures/, writes the key numbers
%   to results/key_results.csv and returns every phase's results in R.
%   Phases 4 and 5 solve the bead model about 2,000 times, so the whole
%   run takes a few minutes.

here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here, 'src'));
P = project_params();
P.save_figures = true;
t0 = tic;

R.params = P;
R.phase1 = phase1_pellet_profile(P);
R.phase2 = phase2_thiele_sweep(P);
R.phase3 = phase3_packed_bed(P);
R.phase4 = phase4_deactivation(P);
R.phase5 = phase5_design_and_flow_control(P, R.phase4);
overview_figure(R, P);
write_key_results(R, fullfile(here, 'results', 'key_results.csv'));

fprintf('\nDone in %.0f s. Figures are in figures/, key numbers in results/key_results.csv\n', toc(t0));
end

function write_key_results(R, file)
% One row per number: name, value, unit, description.
p1 = R.phase1;  p2 = R.phase2;  p3 = R.phase3;  p4 = R.phase4;  p5 = R.phase5;
day = @(d) find(abs(p4.t_days - d) < 1e-9, 1);
rows = {
    'phase1_phi',                  p1.phi,           '-',        'Thiele modulus of the large bead'
    'phase1_Ss',                   p1.Ss,            'mol/m3',   'Surface concentration of the large bead'
    'phase1_eta_int',              p1.eta_int,       '-',        'Internal effectiveness factor of the large bead'
    'phase1_eta_ovr',              p1.eta_ovr,       '-',        'Overall effectiveness factor of the large bead'
    'phase1_shell_mm',             p1.shell*1e3,     'mm',       'Outer shell with S above 1% of S_s'
    'phase2_Rp_rule_mm',           p2.Rp_star*1e3,   'mm',       'Largest bead radius with eta_int >= target'
    'phase2_D_rule_mm',            p2.D_star*1e3,    'mm',       'Same, as a diameter (Pellet Size Designer output)'
    'phase2_centre_pct_rule',      p2.centre_pct_star, '%',      'Centre concentration of that bead, % of surface'
    'phase2_eta_int_design',       p2.eta_int_design, '-',       'Internal effectiveness of the selected bead at the inlet'
    'phase2_film_effect_pct',      p2.film_pct,      '%',        'Largest drop of eta caused by the liquid film'
    'phase3_Xout_large',           p3.X_out(1),      '%',        'Outlet conversion, large bead'
    'phase3_Xout_design',          p3.X_out(2),      '%',        'Outlet conversion, selected bead'
    'phase3_Xout_ideal',           p3.X_out_ideal,   '%',        'Outlet conversion without diffusion limits'
    'phase3_eta_in_design',        p3.eta_in(2),     '-',        'Effectiveness of the selected bead at the bed inlet'
    'phase3_eta_out_design',       p3.eta_out(2),    '-',        'Effectiveness of the selected bead at the bed outlet'
    'phase3_eta_mean_design',      p3.eta_mean(2),   '-',        'Bed-average effectiveness, selected bead'
    'phase3_eta_mean_large',       p3.eta_mean(1),   '-',        'Bed-average effectiveness, large bead'
    'phase4_X_day0',               p4.X(day(0)),     '%',        'Outlet conversion on day 0 at constant flow'
    'phase4_X_day15',              p4.X(day(15)),    '%',        'Outlet conversion on day 15 at constant flow'
    'phase4_X_day30',              p4.X(day(30)),    '%',        'Outlet conversion on day 30 at constant flow'
    'phase4_days_to_spec',         p4.t_below,       'days',     'Time until conversion falls below the specification'
    'phase4_eta_in_day0',          p4.eta_in(day(0)), '-',       'Inlet effectiveness on day 0'
    'phase4_eta_in_day30',         p4.eta_in(day(30)), '-',      'Inlet effectiveness on day 30'
    'phase5_X0_design',            p5.X0_design,     '%',        'Day-0 conversion, selected bead'
    'phase5_X0_rule',              p5.X0_star,       '%',        'Day-0 conversion, bead from the eta_int rule'
    'phase5_dP_design_bar',        p5.dP_design_bar, 'bar',      'Pressure drop at nominal flow, selected bead'
    'phase5_dP_rule_bar',          p5.dP_star_bar,   'bar',      'Pressure drop at nominal flow, bead from the rule'
    'phase5_Q_day0_mLmin',         p5.Q_mLmin(1),    'mL/min',   'Flow that holds the setpoint on day 0'
    'phase5_Q_day30_mLmin',        p5.Q_mLmin(end),  'mL/min',   'Flow that holds the setpoint on day 30'
    'phase5_dP_peak_bar',          p5.dP_peak_bar,   'bar',      'Highest pressure drop during the flow schedule'
    'phase5_product_adjusted_mol', p5.product_adjusted_mol, 'mol', 'Product in 30 days with the flow schedule'
    'phase5_product_constant_mol', p5.product_constant_onspec_mol, 'mol', 'On-spec product at constant flow'
    'phase5_STY',                  p5.STY,           'mol/(L h)', 'Mean space-time yield with the flow schedule'
    };
folder = fileparts(file);
if ~exist(folder, 'dir'), mkdir(folder); end
fid = fopen(file, 'w');
fprintf(fid, 'name,value,unit,description\n');
for k = 1:size(rows, 1)
    fprintf(fid, '%s,%.8g,%s,"%s"\n', rows{k, 1}, rows{k, 2}, rows{k, 3}, rows{k, 4});
end
fclose(fid);
end
