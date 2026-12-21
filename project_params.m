function P = project_params()
%PROJECT_PARAMS  Every model parameter in one place (SI units).
%
%   P = PROJECT_PARAMS() returns the struct used by all five phases.
%   Change a value here and every phase picks it up.
%
%   The values are illustrative: they are typical in size for an
%   immobilised enzyme in porous beads, but not fitted to one enzyme.

% ---- Bead (pellet) scale -----------------------------------------------
P.Deff  = 2.5e-10;   % effective diffusivity of substrate in the bead (m^2/s)
P.Vmax0 = 0.05;      % initial maximum rate per bead volume (mol/(m^3 bead s))
P.Km    = 0.5;       % Michaelis constant (mol/m^3)
P.kc    = 1.2e-4;    % liquid-film mass-transfer coefficient (m/s)

% ---- Liquid (aqueous buffer at 30 C) -----------------------------------
P.rho = 996;         % density (kg/m^3)
P.mu  = 8.0e-4;      % viscosity (Pa s)

% ---- Packed-bed column -------------------------------------------------
P.L_bed = 0.5;       % bed length (m)
P.D_bed = 0.05;      % column inner diameter (m)
P.eps   = 0.40;      % bed void fraction
P.Q_nom = 4.0e-6;    % nominal feed flow (m^3/s) = 4.0 mL/s = 240 mL/min
P.S_in  = 2.0;       % inlet substrate concentration (mol/m^3)

% ---- Bead radii studied (m) --------------------------------------------
P.Rp_large  = 1.0e-3;    % large bead: Phase 1 profile and Phase 3 comparison
P.Rp_design = 0.25e-3;   % selected bead for Phases 3 to 5
P.Rp_sweep2 = logspace(log10(0.02e-3), log10(2.0e-3), 25);   % Phase 2 sweep
P.Rp_sweep5 = linspace(0.08e-3, 1.0e-3, 18);                 % Phase 5 sweep

% ---- Design rule shared with Pellet Size Designer ----------------------
P.eta_target = 0.95;     % minimum internal effectiveness factor at the inlet

% ---- Enzyme deactivation and operation ---------------------------------
P.t_half_days = 12;      % assumed half-life of the immobilised enzyme (days)
P.t_days      = 0:30;    % operating days simulated
P.X_spec      = 90;      % minimum acceptable outlet conversion (%)
P.X_setpoint  = 92;      % conversion held by the flow schedule (%):
                         % a 2-point margin above the specification
P.Q_bracket   = [0.1e-6, 15e-6];   % search range for the flow schedule (m^3/s)

% ---- Numerics ----------------------------------------------------------
P.S_grid     = linspace(1e-4, 1.05*P.S_in, 25);   % bulk concentrations for
                                                  % the effectiveness table
P.bvp_RelTol = 1e-6;     % bvp4c tolerances (bead model)
P.bvp_AbsTol = 1e-8;
P.bvp_NMax   = 20000;
P.ode_RelTol = 1e-6;     % ode15s tolerances (packed bed)
P.ode_AbsTol = 1e-8;
P.nz         = 201;      % points along the bed in the profiles

% ---- Derived quantities ------------------------------------------------
P.A_bed = pi*(P.D_bed/2)^2;          % column cross-section (m^2)
P.u_nom = P.Q_nom/P.A_bed;           % superficial velocity at nominal flow (m/s)
P.kd    = log(2)/P.t_half_days;      % first-order deactivation constant (1/day)

% ---- Output ------------------------------------------------------------
P.save_figures = false;              % run_all switches this on
P.fig_dir      = fullfile(fileparts(mfilename('fullpath')), 'figures');
P.verbose      = true;               % print results to the Command Window
end
