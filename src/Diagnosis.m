%% =========================================================================
%  MOSTR RESIDENCE TIME DISTRIBUTION (RTD) & CRN DIAGNOSIS PIPELINE
% =========================================================================

if ~exist('data', 'var')
    error('Please load your "data" struct into the MATLAB Workspace before running Diagnosis.m.');
end

% 1. Define file keys and physical operating parameters (V in mL, Q in L/min)
files = {'f1', 'f2', 'f3'};

V_map.f1 = horzcat(972.9, 486.5, 486.5, 972.9);
Q_map.f1 = horzcat(0.22,  0.22,  0.60,  0.60);

V_map.f2 = horzcat(972.9, 972.9, 972.9, 972.9);
Q_map.f2 = horzcat(0.60,  0.60,  0.22,  0.22);

V_map.f3 = horzcat(972.9, 972.9, 583.7, 583.7);
Q_map.f3 = horzcat(0.20,  0.60,  0.20,  0.60);

% Pre-allocate struct array for all 12 runs
runs = struct();

%% =========================================================================
%  STAGE 1: RTD EXTRACTION, NORMALIZATION & MOMENT ANALYSIS
% =========================================================================
for i = 1:numel(files)
    fName = files{i};
    
    for j = 1:4
        idx   = (i - 1) * 4 + j;
        tName = sprintf('t%d', j);
        
        % Grab table and operating constants
        tbl    = data.(fName).(tName);
        V_ml   = V_map.(fName)(j);
        Q_Lmin = Q_map.(fName)(j);
        
        % Extract raw columns
        t_raw  = tbl.ttimes;                                      % Time (s)
        C_raw  = tbl.ctnaclequivconcgml;                          % Concentration (g/mL)
        et_raw = tbl.eq7etresidencetimedistributionfunction1sec;  % E(t) (1/s)
        
        % Clean NaN padding rows and clip any negative noise
        valid = ~isnan(t_raw) & ~isnan(et_raw) & (t_raw >= 0);
        t     = t_raw(valid);
        C     = max(C_raw(valid), 0);
        et    = max(et_raw(valid), 0);
        
        % Normalize E(t) so area under curve equals 1.0
        area_et = trapz(t, et);
        if area_et > 0
            et = et / area_et;
        end
        
        % Compute theoretical space time tau (in seconds)
        Q_mls = (Q_Lmin * 1000) / 60;
        tau   = V_ml / Q_mls;
        
        % Compute dimensionless RTD: theta and E(theta)
        theta   = t ./ tau;
        E_theta = tau .* et;
        
        % Compute experimental moments
        t_mean       = trapz(t, t .* et);
        theta_mean   = t_mean / tau;
        sigma2       = trapz(t, ((t - t_mean).^2) .* et);
        sigma2_theta = sigma2 / (t_mean^2);
        N_TIS        = 1 / sigma2_theta;
        
        % Store everything cleanly in runs struct array
        runs(idx).id           = sprintf('%s_%s', fName, tName);
        runs(idx).file         = fName;
        runs(idx).test         = tName;
        runs(idx).V_ml         = V_ml;
        runs(idx).Q_Lmin       = Q_Lmin;
        runs(idx).tau          = tau;
        runs(idx).t            = t;
        runs(idx).C            = C;
        runs(idx).E_t          = et;
        runs(idx).theta        = theta;
        runs(idx).E_theta      = E_theta;
        runs(idx).t_mean       = t_mean;
        runs(idx).theta_mean   = theta_mean;
        runs(idx).sigma2       = sigma2;
        runs(idx).sigma2_theta = sigma2_theta;
        runs(idx).N_TIS        = N_TIS;
    end
end

%% =========================================================================
%  STAGE 2 & 3: MULTI-TOPOLOGY CRN PARAMETER FITTING & MODEL COMPARISON
% =========================================================================
opts = optimset('Display', 'off', 'TolX', 1e-4, 'TolFun', 1e-6, 'MaxIter', 800, 'MaxFunEvals', 1500);
model_names = {'Fogler_Bypass_CSTR', 'Compartmental_DZ', 'Multistage_TIS', 'Recirculation'};
fit_results = struct();

fprintf('\nStarting CRN parameter fitting across 12 runs and 4 topologies...\n');

for k = 1:numel(runs)
    tau   = runs(k).tau;
    t     = runs(k).t;
    E_exp = runs(k).E_t;
    
    alpha_init = min(max(runs(k).theta_mean, 0.20), 0.85);
    beta_init  = 0.35;
    byp_init   = min(2.0, 0.05 * tau);
    
    p0_list = {
        horzcat(alpha_init, beta_init, byp_init);                  % 1: crn_fogler (3 params)
        horzcat(alpha_init, beta_init, 0.15, 0.05, byp_init);      % 2: crn_comp   (5 params)
        horzcat(alpha_init, beta_init, 0.15, byp_init);            % 3: crn_tis    (4 params)
        horzcat(alpha_init, 0.50, 0.15, 0.10 * tau)                % 4: crn_rec    (4 params)
    };
    
    ss_tot = sum((E_exp - mean(E_exp)).^2);
    best_rmse = inf;
    best_idx  = 1;
    
    for m = 1:4
        obj_fn = @(p) crn_loss(m, p, tau, t, E_exp);
        [p_opt, rmse_opt] = fminsearch(obj_fn, p0_list{m}, opts);
        
        [~, E_pred] = crn_loss(m, p_opt, tau, t, E_exp);
        R2 = 1 - (sum((E_exp - E_pred).^2) / ss_tot);
        
        runs(k).models(m).name    = model_names{m};
        runs(k).models(m).p_opt   = p_opt;
        runs(k).models(m).rmse    = rmse_opt;
        runs(k).models(m).R2      = R2;
        runs(k).models(m).E_t     = E_pred;
        runs(k).models(m).E_theta = tau .* E_pred;
        
        if rmse_opt < best_rmse
            best_rmse = rmse_opt;
            best_idx  = m;
        end
    end
    
    runs(k).best_model = model_names{best_idx};
    runs(k).best_rmse  = best_rmse;
    runs(k).best_R2    = runs(k).models(best_idx).R2;
    
    fit_results(k).Run         = runs(k).id;
    fit_results(k).Tau_s       = round(tau, 1);
    fit_results(k).R2_Fogler   = round(runs(k).models(1).R2, 4);
    fit_results(k).R2_CompDZ   = round(runs(k).models(2).R2, 4);
    fit_results(k).R2_TIS      = round(runs(k).models(3).R2, 4);
    fit_results(k).R2_Recirc   = round(runs(k).models(4).R2, 4);
    fit_results(k).Best_Model  = runs(k).best_model;
    
    p_comp = runs(k).models(2).p_opt;
    fit_results(k).Alpha_Active = round(min(max(p_comp(1), 0.05), 0.99), 3);
    fit_results(k).Dead_Vol_Pct = round((1 - fit_results(k).Alpha_Active) * 100, 1);
    fit_results(k).Beta_Bypass  = round(min(max(p_comp(2), 0.00), 0.90), 3);
    fit_results(k).Phi_PFR      = round(min(max(p_comp(3), 0.00), 0.80), 3);
    fit_results(k).Exch_Ratio   = round(min(max(p_comp(4), 0.00), 0.50), 4);
    
    fprintf('Done %-6s | Best: %-18s | R2 = %.4f | RMSE = %.5f\n', ...
        runs(k).id, runs(k).best_model, runs(k).best_R2, runs(k).best_rmse);
end

compTable = struct2table(fit_results);
disp(compTable);
writetable(compTable, 'mostr_crn_results.csv');

%% =========================================================================
%  STAGE 4: DIAGNOSTIC OVERLAY PLOTS & PHYSICAL PARAMETER TRENDS
% =========================================================================
run_labels = {
    'f1\_t1: Rushton 100rpm, H=20cm, Q=0.22';
    'f1\_t2: Rushton 100rpm, H=10cm, Q=0.22';
    'f1\_t3: Rushton 100rpm, H=10cm, Q=0.60';
    'f1\_t4: Rushton 100rpm, H=20cm, Q=0.60';
    'f2\_t1: Smith 100rpm, H=20cm, Q=0.60';
    'f2\_t2: Rushton 100rpm, H=20cm, Q=0.60';
    'f2\_t3: Smith 100rpm, H=20cm, Q=0.22';
    'f2\_t4: Rushton 100rpm, H=20cm, Q=0.22';
    'f3\_t1: Smith 229rpm, H=20cm, Q=0.20';
    'f3\_t2: Smith 226rpm, H=20cm, Q=0.60';
    'f3\_t3: Smith 278rpm, H=12cm, Q=0.20';
    'f3\_t4: Smith 259rpm, H=12cm, Q=0.60'
};

%% Figure 1: Dimensionless E(theta) Experimental vs. Fitted CRN Models
figure('Name', 'CRN Model Fits - Dimensionless RTD E(theta)', 'Position', horzcat(50, 50, 1400, 850));
tiledlayout(3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');

for k = 1:numel(runs)
    nexttile;
    plot(runs(k).theta, runs(k).E_theta, 'k.', 'MarkerSize', 7, 'DisplayName', 'Experimental');
    hold on;
    plot(runs(k).theta, runs(k).models(1).E_theta, '--', 'LineWidth', 1.2, 'Color', horzcat(0.85, 0.33, 0.10), ...
        'DisplayName', sprintf('Fogler (R^2=%.2f)', runs(k).models(1).R2));
    plot(runs(k).theta, runs(k).models(2).E_theta, '-', 'LineWidth', 1.8, 'Color', horzcat(0.00, 0.45, 0.74), ...
        'DisplayName', sprintf('Comp+DZ (R^2=%.2f)', runs(k).models(2).R2));
    plot(runs(k).theta, runs(k).models(3).E_theta, '-.', 'LineWidth', 1.3, 'Color', horzcat(0.47, 0.67, 0.19), ...
        'DisplayName', sprintf('3-TIS (R^2=%.2f)', runs(k).models(3).R2));
    hold off;
    
    xlim(horzcat(0, min(max(runs(k).theta), 4.5)));
    title(run_labels{k}, 'FontSize', 9);
    xlabel('\theta = t / \tau');
    ylabel('E(\theta)');
    legend('Location', 'northeast', 'FontSize', 7);
    grid on;
end
sgtitle('Dimensionless RTD E(\theta): Experimental vs. Candidate CRN Models', 'FontWeight', 'bold');

%% Figure 2: Physical Mixing Breakdown Across All 12 Runs
figure('Name', 'CRN Physical Parameter Trends', 'Position', horzcat(100, 100, 1250, 650));
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
alpha_vec = compTable.Alpha_Active;
phi_vec   = compTable.Phi_PFR;

vol_pfr_pct  = (alpha_vec .* phi_vec) * 100;
vol_cstr_pct = (alpha_vec .* (1 - phi_vec)) * 100;
vol_dead_pct = compTable.Dead_Vol_Pct;

b1 = bar(1:12, horzcat(vol_pfr_pct, vol_cstr_pct, vol_dead_pct), 'stacked');
b1(1).FaceColor = horzcat(0.93, 0.69, 0.13);
b1(2).FaceColor = horzcat(0.00, 0.45, 0.74);
b1(3).FaceColor = horzcat(0.80, 0.25, 0.25);

xticks(1:12);
xticklabels(compTable.Run);
ylabel('Reactor Volume Share (%)');
title('Internal Volume Partitioning: Plug-Flow vs. Active CSTR vs. Stagnant Dead Zone');
legend({'Plug-Flow Zone (\phi_p \alpha)', 'Active Mixed CSTR ((1-\phi_p)\alpha)', 'Dead Volume (1-\alpha)'}, ...
    'Location', 'northeastoutside');
ylim(horzcat(0, 105));
grid on;

nexttile;
b2 = bar(1:12, horzcat(compTable.R2_Fogler, compTable.R2_CompDZ, compTable.R2_TIS));
b2(1).FaceColor = horzcat(0.85, 0.33, 0.10);
b2(2).FaceColor = horzcat(0.00, 0.45, 0.74);
b2(3).FaceColor = horzcat(0.47, 0.67, 0.19);

xticks(1:12);
xticklabels(compTable.Run);
ylabel('Goodness of Fit (R^2)');
title('Model Selection Comparison Across Operating Conditions');
legend({'Fogler Baseline (Bypass + CSTR)', 'Compartmental (PFR + CSTR + Dead-Zone Exch)', 'Multistage (PFR + 3 CSTRs)'}, ...
'Location', 'northeastoutside');
ylim(horzcat(0, 1.05));
grid on;
%% Figure 3: Impeller Type & Speed Comparison (H = 20 cm)
figure('Name', 'Impeller & Speed Comparison', 'Position', horzcat(150, 150, 1000, 450));
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
% Low Flow (~0.20-0.22 L/min, H=20 cm): f1_t1 (1), f2_t3 (7), f3_t1 (9)
nexttile;
low_idx = horzcat(1, 7, 9);
hold on;
for idx = low_idx
plot(runs(idx).theta, runs(idx).E_theta, 'LineWidth', 1.8, 'DisplayName', run_labels{idx});
end
hold off;
xlim(horzcat(0, 4));
title('Low Flow (~0.20-0.22 L/min, H = 20 cm)');
xlabel('\theta = t / \tau');
ylabel('E(\theta)');
legend('Location', 'northeast');
grid on;
% High Flow (0.60 L/min, H=20 cm): f1_t4 (4), f2_t1 (5), f3_t2 (10)
nexttile;
high_idx = horzcat(4, 5, 10);
hold on;
for idx = high_idx
plot(runs(idx).theta, runs(idx).E_theta, 'LineWidth', 1.8, 'DisplayName', run_labels{idx});
end
hold off;
xlim(horzcat(0, 4));
title('High Flow (0.60 L/min, H = 20 cm)');
xlabel('\theta = t / \tau');
ylabel('E(\theta)');
legend('Location', 'northeast');
grid on;
sgtitle('Effect of Impeller Geometry & Speed on Dimensionless RTD E(\theta)', 'FontWeight', 'bold');
%% =========================================================================
%  LOCAL HELPER FUNCTIONS (BUILDING BLOCKS, TOPOLOGIES & LOSS)
% =========================================================================
function sys = cstr(tau_i)
if tau_i <= 1e-4
sys = ss(1);
else
sys = ss(-1 / tau_i, 1 / tau_i, 1, 0);
end
end
function sys = pfr(tau_p)
sys = ss(1, 'InputDelay', max(tau_p, 0));
end
function sys = cstr_dz(tau_a, tau_d, f_ex)
if tau_a <= 1e-4
sys = ss(1);
return;
end
if tau_d <= 1e-4 || f_ex <= 1e-6
sys = cstr(tau_a);
return;
end
A = vertcat(horzcat(-(1 + f_ex)/tau_a, f_ex/tau_a), horzcat(f_ex/tau_d, -f_ex/tau_d));
B = vertcat(1/tau_a, 0);
C = horzcat(1, 0);
D = 0;
sys = ss(A, B, C, D);
end
function sys = crn_fogler(tau, p)
alpha   = min(max(p(1), 0.05), 0.99);
beta    = min(max(p(2), 0.00), 0.90);
tau_byp = min(max(p(3), 0.50), 0.20 * tau);
tau_a = (alpha / (1 - beta)) * tau;
sys_main = cstr(tau_a);
sys_byp  = pfr(tau_byp);
sys = parallel((1 - beta) * sys_main, beta * sys_byp);
end
function sys = crn_comp(tau, p)
alpha   = min(max(p(1), 0.05), 0.99);
beta    = min(max(p(2), 0.00), 0.90);
phi_p   = min(max(p(3), 0.00), 0.80);
f_ex    = min(max(p(4), 0.00), 0.50);
tau_byp = min(max(p(5), 0.50), 0.20 * tau);
tau_p = (phi_p * alpha / (1 - beta)) * tau;
tau_a = ((1 - phi_p) * alpha / (1 - beta)) * tau;
tau_d = ((1 - alpha) / (1 - beta)) * tau;
sys_main = series(pfr(tau_p), cstr_dz(tau_a, tau_d, f_ex));
sys_byp  = pfr(tau_byp);
sys = parallel((1 - beta) * sys_main, beta * sys_byp);
end
function sys = crn_tis(tau, p, N)
alpha   = min(max(p(1), 0.05), 0.99);
beta    = min(max(p(2), 0.00), 0.90);
phi_p   = min(max(p(3), 0.00), 0.80);
tau_byp = min(max(p(4), 0.50), 0.20 * tau);
tau_p     = (phi_p * alpha / (1 - beta)) * tau;
tau_stage = (((1 - phi_p) * alpha / N) / (1 - beta)) * tau;
sys_main = pfr(tau_p);
for k = 1:N
sys_main = series(sys_main, cstr(tau_stage));
end
sys_byp = pfr(tau_byp);
sys = parallel((1 - beta) * sys_main, beta * sys_byp);
end
function sys = crn_rec(tau, p)
alpha   = min(max(p(1), 0.10), 0.99);
R       = min(max(p(2), 0.00), 5.00);
phi_p   = min(max(p(3), 0.00), 0.70);
tau_rec = min(max(p(4), 1.00), 0.50 * tau);
tau_p_fwd = (phi_p * alpha / (1 + R)) * tau;
tau_c_fwd = ((1 - phi_p) * alpha / (1 + R)) * tau;
sys_fwd = series(pfr(tau_p_fwd), cstr(tau_c_fwd));
sys_rec = pfr(tau_rec);
loop_gain = R / (1 + R);
sys = (1 / (1 + R)) * feedback(sys_fwd, loop_gain * sys_rec, +1);
end
function [rmse, E_model] = crn_loss(model_id, p, tau, t, E_exp)
switch model_id
case 1
sys = crn_fogler(tau, p);
case 2
sys = crn_comp(tau, p);
case 3
sys = crn_tis(tau, p, 3);
case 4
sys = crn_rec(tau, p);
otherwise
error('Invalid model_id. Choose 1, 2, 3, or 4.');
end
try
dt = min(diff(t));
if isempty(dt) || dt <= 0
dt = 0.5;
end
dt = min(dt, 0.5);
t_uni = (0:dt:(max(t) + dt))';
E_uni = impulse(sys, t_uni);
E_uni = max(E_uni(:), 0);
E_model = interp1(t_uni, E_uni, t, 'linear', 0);
E_model = max(E_model(:), 0);
if any(~isfinite(E_model)) || numel(E_model) ~= numel(E_exp)
rmse = 1e6;
return;
end
rmse = sqrt(mean((E_exp - E_model).^2));
catch
E_model = zeros(size(E_exp));
rmse = 1e6;
end
end