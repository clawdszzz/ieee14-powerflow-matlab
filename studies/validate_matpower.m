function val = validate_matpower(base, opts)
%VALIDATE_MATPOWER  Compare the own NR solution with MATPOWER runpf.
%
%   val = validate_matpower(base, opts)
%
%   Purpose
%     Runs MATPOWER's Newton-Raphson power flow on the same case with the
%     same tolerance and no generator Q limits, then compares bus voltage
%     magnitude and angle, total losses and slack-bus output with the own
%     solver. Writes results/tables/validation.csv (summary),
%     results/tables/validation_bus.csv (per bus) and figures fig1, fig2.
%
%   Inputs
%     base  struct from main.m (mpc, sys, Vm [pu], Va [rad], iter,
%           mis_hist [pu], flows, ybus_err)
%     opts  struct with fields tables, figures (output folders), tol
%
%   Output (struct val)
%     dVm_max [pu], dVa_max [deg], dPloss [MW], dQloss [MVAr],
%     dPslack [MW], dQslack [MVAr], mp (the runpf result), pass (logical)

% MATPOWER column indices (idx_bus, idx_gen, idx_brch).
VM = 8; VA = 9; PG = 2; QG = 3; GEN_BUS = 1; PF = 14; QF = 15; PT = 16; QT = 17;

mpc = base.mpc;
mpopt = mpoption('pf.alg', 'NR', 'pf.tol', opts.tol, ...
    'pf.enforce_q_lims', 0, 'verbose', 0, 'out.all', 0);
r = runpf(mpc, mpopt);
assert(r.success == 1, 'MATPOWER runpf did not converge');

ref = base.sys.ref;
Vm_mp = r.bus(:, VM);
Va_mp = r.bus(:, VA);                         % degrees
Va_own = base.Va * 180 / pi;

gref = find(r.gen(:, GEN_BUS) == ref);
Pslack_mp = sum(r.gen(gref, PG));
Qslack_mp = sum(r.gen(gref, QG));
Ploss_mp  = sum(r.branch(:, PF) + r.branch(:, PT));
Qloss_mp  = sum(r.branch(:, QF) + r.branch(:, QT));

f = base.flows;
val.dVm_max = max(abs(base.Vm - Vm_mp));
val.dVa_max = max(abs(Va_own - Va_mp));
val.dPloss  = abs(f.Ploss_total - Ploss_mp);
val.dQloss  = abs(f.Qloss_total - Qloss_mp);
val.dPslack = abs(f.Pg(ref) - Pslack_mp);
val.dQslack = abs(f.Qg(ref) - Qslack_mp);
val.mp = r;

nan_ = NaN;
rows = {
 'Ybus max element difference (pu)', base.ybus_err, nan_, base.ybus_err, 1e-10;
 'NR iterations from flat start',    base.iter,     nan_, nan_,          6;
 'Final max mismatch (pu)',          base.mis_hist(end), nan_, nan_,     opts.tol;
 'Max |Vm difference| (pu)',         nan_, nan_,    val.dVm_max,         1e-6;
 'Max |Va difference| (deg)',        nan_, nan_,    val.dVa_max,         1e-4;
 'Total active loss (MW)',           f.Ploss_total, Ploss_mp, val.dPloss, 0.01;
 'Total reactive loss (MVAr)',       f.Qloss_total, Qloss_mp, val.dQloss, nan_;
 'Slack P (MW)',                     f.Pg(ref), Pslack_mp, val.dPslack,  nan_;
 'Slack Q (MVAr)',                   f.Qg(ref), Qslack_mp, val.dQslack,  nan_};

% Pass rule per row: difference (or own value for iteration/mismatch rows)
% must be below the limit; rows without a limit are informational.
pass = cell(size(rows, 1), 1);
for k = 1:size(rows, 1)
    lim = rows{k, 5};
    if isnan(lim)
        pass{k} = 'info';
    else
        chk = rows{k, 4};
        if isnan(chk), chk = rows{k, 2}; end
        if k == 2, ok = chk <= lim; else, ok = chk < lim; end
        pass{k} = ternary(ok, 'PASS', 'FAIL');
    end
end
val.pass = ~any(strcmp(pass, 'FAIL'));

write_csv(fullfile(opts.tables, 'validation.csv'), ...
    {'metric', 'own', 'matpower', 'abs_diff', 'limit', 'status'}, [rows, pass]);

fprintf('%-34s %14s %14s %12s %10s %6s\n', 'Metric', 'Own', 'MATPOWER', '|diff|', 'Limit', '');
for k = 1:size(rows, 1)
    fprintf('%-34s %14s %14s %12s %10s %6s\n', rows{k, 1}, num(rows{k, 2}), ...
        num(rows{k, 3}), num(rows{k, 4}), num(rows{k, 5}), pass{k});
end

% Per-bus comparison table.
bus = mpc.bus(:, 1);
write_csv(fullfile(opts.tables, 'validation_bus.csv'), ...
    {'bus', 'Vm_own_pu', 'Vm_matpower_pu', 'dVm_pu', 'Va_own_deg', 'Va_matpower_deg', 'dVa_deg'}, ...
    [bus, base.Vm, Vm_mp, base.Vm - Vm_mp, Va_own, Va_mp, Va_own - Va_mp]);

% ---- Figure 1: convergence ----
c = plot_colors();
fig = figure('Visible', 'off');
it = 0:numel(base.mis_hist) - 1;
semilogy(it, base.mis_hist, '-o', 'Color', c.main, 'MarkerFaceColor', c.main, ...
    'LineWidth', 2, 'MarkerSize', 8);
hold on;
semilogy([it(1) - 0.3, it(end) + 0.3], opts.tol * [1 1], '--', 'Color', c.ref, 'LineWidth', 1.5);
text(it(1) - 0.2, opts.tol * 2.5, sprintf('tolerance %.0e pu', opts.tol), ...
    'Color', c.ref, 'FontSize', 12);
for k = 1:numel(it)
    text(it(k) + 0.08, base.mis_hist(k) * 2.2, sprintf('%.1e', base.mis_hist(k)), 'FontSize', 11);
end
hold off; grid on; box off;
xlim([it(1) - 0.3, it(end) + 0.5]);
ylim([10^floor(log10(min(base.mis_hist)) - 1), 10^(ceil(log10(max(base.mis_hist))) + 2)]);
set(gca, 'XTick', it, 'FontSize', 12);
xlabel('Iteration');
ylabel('Max power mismatch (pu, log scale)');
title(sprintf('Newton-Raphson reaches %.0e pu in %d iterations from flat start', ...
    opts.tol, base.iter), 'FontSize', 14);
save_figure(fig, fullfile(opts.figures, 'fig1_convergence.png'), 850);

% ---- Figure 2: voltage profile ----
fig = figure('Visible', 'off');
h1 = bar(bus, base.Vm, 0.6, 'FaceColor', c.main, 'EdgeColor', 'none');
hold on;
h2 = plot(bus, Vm_mp, 'o', 'MarkerSize', 10, 'LineWidth', 2, ...
    'Color', c.accent, 'MarkerFaceColor', 'none');
hold off; grid on; box off;
ylim([0.95 1.10]);
set(gca, 'XTick', bus, 'FontSize', 12);
xlabel('Bus number');
ylabel('Voltage magnitude |V| (pu)');
legend([h1 h2], {'Own NR solver', 'MATPOWER runpf'}, 'Location', 'northeast', 'FontSize', 12);
title(sprintf('Own solver matches MATPOWER at all %d buses (max |\\DeltaV| = %.1e pu)', ...
    numel(bus), val.dVm_max), 'FontSize', 14);
save_figure(fig, fullfile(opts.figures, 'fig2_voltage_profile.png'), 850);
end


function s = num(x)
if isnan(x), s = '-'; else, s = sprintf('%.6g', x); end
end

function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end
