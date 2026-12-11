%% =========================================================================
%  GLOBAL OPTIMIZATION TOOLBOX: MIXED-INTEGER HYBRID GA FOR CRN DISCOVERY
% =========================================================================

if ~exist('runs', 'var')
    if exist('mostr_runs.mat', 'file')
        load('mostr_runs.mat');
    else
        error('Please run Diagnosis.m or load mostr_runs.mat first.');
    end
end

if isempty(ver('globaloptim'))
    error('Global Optimization Toolbox is not installed.');
end

nvars          = 13;
intcon         = horzcat(1, 2, 3, 4, 9); % Discrete genes: 4 reactor slots + macro-connection mode
complexity_pen = 1e-5;

ga_summary = struct();

fprintf('\nRunning Enhanced Hybrid Mixed-Integer GA (13 Genes) across %d runs...\n', numel(runs));

for k = 1:numel(runs)
    tau    = runs(k).tau;
    t      = runs(k).t;
    E_exp  = runs(k).E_t;
    ss_tot = sum((E_exp - mean(E_exp)).^2);
    
    % 13-Gene Hybrid Chromosome Bounds:
    % [g1..g4 (0..3), w1..w4 (0.05..1), mode (0..2), split (0..1), f_ex (0..0.5), tau_aux (0.05..0.25*tau), alpha_dz (0.15..0.95)]
    lb = horzcat(0, 0, 0, 0,  0.05, 0.05, 0.05, 0.05,  0,  0.00,  0.00,  0.05,        0.15);
    ub = horzcat(3, 3, 3, 3,  1.00, 1.00, 1.00, 1.00,  2,  1.00,  0.50,  0.25 * tau,  0.95);
    
    options = optimoptions('ga', ...
        'PopulationSize', 80, ...
        'MaxGenerations', 90, ...
        'EliteCount', 5, ...
        'FunctionTolerance', 1e-6, ...
        'UseParallel', true, ...
        'Display', 'off');
    
    % Step 1: Global Mixed-Integer GA Search (with early-peak emphasis)
    fitness_fn = @(chrom) ga_fitness_wrapper(chrom, tau, t, E_exp, complexity_pen);
    [best_chrom, ~] = ga(fitness_fn, nvars, [], [], [], [], lb, ub, [], intcon, options);
    
    % Lock integer genes from GA
    best_chrom(intcon) = round(best_chrom(intcon));
    
    % Step 2: Hybrid Local Polishing of Continuous Parameters via fminsearch
    cont_idx  = horzcat(5, 6, 7, 8, 10, 11, 12, 13);
    cont_init = best_chrom(cont_idx);
    cont_lb   = lb(cont_idx);
    cont_ub   = ub(cont_idx);
    
    polish_fn = @(c_vars) polish_objective(c_vars, best_chrom, cont_idx, cont_lb, cont_ub, tau, t, E_exp);
    fmin_opts = optimset('MaxIter', 250, 'MaxFunEvals', 600, 'TolX', 1e-5, 'TolFun', 1e-6, 'Display', 'off');
    [cont_opt, ~] = fminsearch(polish_fn, cont_init, fmin_opts);
    
    % Clamp polished continuous parameters strictly within bounds
    best_chrom(cont_idx) = min(max(cont_opt, cont_lb), cont_ub);
    
    % Step 3: Evaluate Final Discovered Network (Unweighted True RMSE & R2)
    [final_rmse, ~, E_pred] = eval_chromosome(best_chrom, tau, t, E_exp);
    R2 = 1 - (sum((E_exp - E_pred).^2) / ss_tot);
    [topo_str, dead_pct] = decode_topology(best_chrom);
    
    % Store in runs struct
    runs(k).ga_chrom    = best_chrom;
    runs(k).ga_topo     = topo_str;
    runs(k).ga_dead_pct = dead_pct;
    runs(k).ga_rmse     = final_rmse;
    runs(k).ga_R2       = R2;
    runs(k).ga_E_t      = E_pred;
    runs(k).ga_E_theta  = tau .* E_pred;
    
    ga_summary(k).Run            = runs(k).id;
    ga_summary(k).Tau_s          = round(tau, 1);
    ga_summary(k).Discovered_CRN = topo_str;
    ga_summary(k).Dead_Vol_Pct   = round(dead_pct, 1);
    ga_summary(k).Exch_Ratio     = round(best_chrom(11), 4);
    ga_summary(k).GA_R2          = round(R2, 4);
    ga_summary(k).GA_RMSE        = round(final_rmse, 5);
    
    fprintf('Run %-6s | R2 = %.4f | RMSE = %.5f | DeadVol = %4.1f%% | Structure: %s\n', ...
        runs(k).id, R2, final_rmse, dead_pct, topo_str);
end

gaTable = struct2table(ga_summary);
disp(gaTable);
writetable(gaTable, 'mostr_builtin_ga_results.csv');
save('mostr_runs.mat', 'runs');

%% =========================================================================
%  PLOT GA AUTO-DISCOVERED CRN FITS ACROSS ALL 12 RUNS
% =========================================================================
figure('Name', 'GA Auto-Discovered CRN Fits', 'Position', horzcat(60, 60, 1400, 850));
tiledlayout(3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');

for k = 1:numel(runs)
    nexttile;
    plot(runs(k).theta, runs(k).E_theta, 'k.', 'MarkerSize', 7, 'DisplayName', 'Experimental');
    hold on;
    plot(runs(k).theta, runs(k).ga_E_theta, '-', 'LineWidth', 1.8, 'Color', horzcat(0.49, 0.18, 0.56), ...
        'DisplayName', sprintf('GA CRN (R^2=%.3f)', runs(k).ga_R2));
    hold off;
    
    xlim(horzcat(0, min(max(runs(k).theta), 4.5)));
    title(sprintf('%s: %s', runs(k).id, runs(k).ga_topo), 'FontSize', 8, 'Interpreter', 'none');
    xlabel('\theta = t / \tau');
    ylabel('E(\theta)');
    legend('Location', 'northeast', 'FontSize', 7);
    grid on;
end
sgtitle('Hybrid Genetic Algorithm Auto-Discovered CRN Fits (All 12 Runs)', 'FontWeight', 'bold');

%% =========================================================================
%  LOCAL HELPER FUNCTIONS
% =========================================================================
function fit_val = ga_fitness_wrapper(chrom, tau, t, E_exp, pen)
    [~, weighted_rmse, ~] = eval_chromosome(chrom, tau, t, E_exp);
    g    = round(chrom(1:4));
    mode = round(chrom(9));
    
    % Count active blocks + active macro-branch (bypass or recycle)
    n_blocks = sum(g > 0) + (mode > 0 && chrom(10) > 0.02);
    fit_val  = weighted_rmse + pen * n_blocks;
end

function obj = polish_objective(c_vars, base_chrom, cont_idx, cont_lb, cont_ub, tau, t, E_exp)
    % Soft bound barrier for fminsearch
    if any(c_vars < cont_lb) || any(c_vars > cont_ub)
        bound_viol = sum(max(0, cont_lb - c_vars).^2 + max(0, c_vars - cont_ub).^2);
        obj = 1e4 + 1e6 * bound_viol;
        return;
    end
    chrom = base_chrom;
    chrom(cont_idx) = c_vars;
    [~, weighted_rmse, ~] = eval_chromosome(chrom, tau, t, E_exp);
    obj = weighted_rmse;
end

function [rmse, weighted_rmse, E_model] = eval_chromosome(chrom, tau, t, E_exp)
    g        = round(chrom(1:4));
    w        = chrom(5:8);
    mode     = round(chrom(9));
    split_v  = chrom(10);
    f_ex     = chrom(11);
    tau_aux  = chrom(12);
    alpha_dz = chrom(13);
    
    active = find(g > 0);
    if isempty(active)
        rmse = 1e6;
        weighted_rmse = 1e6;
        E_model = zeros(size(E_exp));
        return;
    end
    
    w_act  = w(active);
    w_norm = w_act / sum(w_act);
    
    if mode == 1
        beta      = 0.75 * split_v; % Maps [0, 1] -> [0%, 75%] bypass
        flow_mult = 1 - beta;
    elseif mode == 2
        R         = 4.0 * split_v;  % Maps [0, 1] -> [0, 4.0] recycle ratio
        flow_mult = 1 + R;
    else
        beta      = 0;
        R         = 0;
        flow_mult = 1.0;
    end
    
    sys_main = [];
    for idx = 1:numel(active)
        slot     = active(idx);
        rtype    = g(slot);
        tau_slot = (w_norm(idx) / flow_mult) * tau;
        
        switch rtype
            case 1
                blk = cstr(tau_slot);
            case 2
                blk = pfr(tau_slot);
            case 3
                blk = cstr_dz(alpha_dz * tau_slot, (1 - alpha_dz) * tau_slot, f_ex);
        end
        
        if isempty(sys_main)
            sys_main = blk;
        else
            sys_main = series(sys_main, blk);
        end
    end
    
    if mode == 1 && beta > 1e-3
        % Delayed dispersed bypass: finite peak height for impulse() + tunable arrival delay
        sys_byp = series(pfr(0.5 * tau_aux), cstr(0.5 * tau_aux));
        sys     = parallel((1 - beta) * sys_main, beta * sys_byp);
    elseif mode == 2 && R > 1e-3
        loop_gain = R / (1 + R);
        sys_rec   = cstr(tau_aux);
        sys       = (1 / (1 + R)) * feedback(sys_main, loop_gain * sys_rec, +1);
    else
        sys = sys_main;
    end
    
    try
        dt = min(diff(t));
        if isempty(dt) || dt <= 0
            dt = 0.25;
        end
        dt    = min(dt, 0.25);
        t_uni = (0:dt:(max(t) + dt))';
        
        E_uni   = impulse(sys, t_uni);
        E_uni   = max(E_uni(:), 0);
        E_model = interp1(t_uni, E_uni, t, 'linear', 0);
        E_model = max(E_model(:), 0);
        
        if any(~isfinite(E_model)) || numel(E_model) ~= numel(E_exp)
            rmse = 1e6;
            weighted_rmse = 1e6;
            return;
        end
        
        err = E_exp - E_model;
        rmse = sqrt(mean(err.^2));
        
        % 2.5x weight on early peak region (theta < 0.8) so double peaks are captured
        theta_vec = t / tau;
        weights   = ones(size(theta_vec));
        weights(theta_vec < 0.8) = 2.5;
        weighted_rmse = sqrt(sum(weights .* (err.^2)) / sum(weights));
    catch
        E_model       = zeros(size(E_exp));
        rmse          = 1e6;
        weighted_rmse = 1e6;
    end
end

function [desc, total_dead_pct] = decode_topology(chrom)
    g        = round(chrom(1:4));
    w        = chrom(5:8);
    mode     = round(chrom(9));
    split_v  = chrom(10);
    alpha_dz = chrom(13);
    
    active = find(g > 0);
    if isempty(active)
        desc = '[Empty]';
        total_dead_pct = 0;
        return;
    end
    
    w_norm = w(active) / sum(w(active));
    
    % Compute total reactor dead volume %
    dz_share       = sum(w_norm(g(active) == 3));
    total_dead_pct = dz_share * (1 - alpha_dz) * 100;
    
    % Preserve actual active block sequence (order matters for PFR/CSTR and feedback)
    parts = cell(1, numel(active));
    for idx = 1:numel(active)
        switch g(active(idx))
            case 1
                parts{idx} = 'CSTR';
            case 2
                parts{idx} = 'PFR';
            case 3
                parts{idx} = 'CSTR+DZ';
        end
    end
    chain_str = strjoin(parts, ' -> ');
    
    beta = 0.75 * split_v;
    R    = 4.0 * split_v;
    
    if mode == 1 && beta > 0.01
        desc = sprintf('[%s] || Bypass(%.0f%%)', chain_str, beta * 100);
    elseif mode == 2 && R > 0.05
        desc = sprintf('[%s] + Recirc(R=%.2f)', chain_str, R);
    else
        desc = sprintf('[%s]', chain_str);
    end
end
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