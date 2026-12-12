function out = pv_integration(base, opts)
%PV_INTEGRATION  Sweep a solar PV plant at the weakest PQ bus.
%
%   out = pv_integration(base, opts)
%
%   Purpose
%     Picks the PQ bus with the lowest base-case voltage, models a solar
%     PV plant there as a pure active-power injection (unity power factor,
%     i.e. a negative load: Sbus_k += P_pv / baseMVA), and sweeps
%     P_pv = 0:5:40 MW. For each step it re-solves the power flow from flat
%     start with the own NR solver and records the PV-bus voltage, the
%     network voltage range, total active losses and convergence.
%
%   Inputs
%     base  struct from main.m (mpc, sys, Vm [pu])
%     opts  struct: tables, figures (output folders), tol, max_it
%
%   Output (struct out)
%     bus         chosen PV bus
%     P_pv        swept PV output [MW]
%     Vm_pv       voltage at PV bus [pu]
%     Vm_max, Vm_min  network voltage range [pu]
%     Ploss       total active losses [MW]
%     iter, converged
%     Ploss_min, P_at_min   minimum loss on the sweep grid [MW] and where
%
%     Pslack      slack-bus active power [MW]
%     ext_*       supplementary extended sweep 0:5:300 MW (same bus)
%
%   Writes results/tables/pv_integration.csv, pv_integration_extended.csv,
%   results/figures/fig4_pv_integration.png and fig4b_pv_extended_sweep.png.

PD = 3;
mpc0 = base.mpc;
pq   = base.sys.pq;
[~, k] = min(base.Vm(pq));
bus  = pq(k);
fprintf('Weakest PQ bus in base case: bus %d (Vm = %.4f pu)\n', bus, base.Vm(bus));

P_pv = (0:5:40)';
n = numel(P_pv);
[Vm_pv, Vm_max, Vm_min, Ploss, iter, conv, Pslack] = pv_sweep(mpc0, bus, P_pv, opts, true);

[Ploss_min, imin] = min(Ploss);
out.bus = bus;  out.P_pv = P_pv;  out.Vm_pv = Vm_pv;  out.Vm_max = Vm_max;
out.Vm_min = Vm_min;  out.Ploss = Ploss;  out.iter = iter;  out.converged = conv;
out.Ploss_min = Ploss_min;  out.P_at_min = P_pv(imin);  out.Pslack = Pslack;
out.Pd_bus = mpc0.bus(bus, PD);
fprintf('Minimum losses on the sweep grid: %.4f MW at %d MW of PV (base %.4f MW); bus %d load is %.1f MW\n', ...
    Ploss_min, out.P_at_min, Ploss(1), bus, out.Pd_bus);

write_csv(fullfile(opts.tables, 'pv_integration.csv'), ...
    {'P_pv_MW', 'bus', 'Vm_pv_bus_pu', 'Vm_max_pu', 'Vm_min_pu', 'Ploss_MW', 'Pslack_MW', 'iterations', 'converged'}, ...
    [P_pv, bus * ones(n, 1), Vm_pv, Vm_max, Vm_min, Ploss, Pslack, iter, conv]);

% ---- Figure 4: two stacked panels sharing the PV-output axis ----
c = plot_colors();
fig = figure('Visible', 'off');

ax1 = subplot(2, 1, 1);
plot(P_pv, Vm_pv, '-o', 'Color', c.main, 'MarkerFaceColor', c.main, 'LineWidth', 2, 'MarkerSize', 7);
grid on; box off;
ylabel(sprintf('|V| at bus %d (pu)', bus));
set(ax1, 'FontSize', 12, 'XTickLabel', []);
xlim([P_pv(1) - 1, P_pv(end) + 1]);
if imin == n
    ttl = sprintf('Losses fall from %.2f to %.2f MW over 0-%d MW of PV on bus %d; |V| rises to %.3f pu', ...
        Ploss(1), Ploss_min, P_pv(end), bus, Vm_pv(end));
    lbl = sprintf('lowest in sweep: %.3f MW at %d MW', Ploss_min, out.P_at_min);
else
    ttl = sprintf('Losses bottom out at %d MW of PV on bus %d; |V| rises to %.3f pu', ...
        out.P_at_min, bus, Vm_pv(end));
    lbl = sprintf('minimum %.3f MW at %d MW', Ploss_min, out.P_at_min);
end
title(ttl, 'FontSize', 14);

ax2 = subplot(2, 1, 2);
plot(P_pv, Ploss, '-o', 'Color', c.main, 'MarkerFaceColor', c.main, 'LineWidth', 2, 'MarkerSize', 7);
hold on;
plot(out.P_at_min, Ploss_min, 'o', 'MarkerSize', 13, 'LineWidth', 2.5, 'Color', c.accent);
yr = max(Ploss) - min(Ploss);
text(out.P_at_min, Ploss_min - 0.18 * yr, lbl, ...
    'HorizontalAlignment', 'right', 'FontSize', 12, 'Color', c.accent);
hold off; grid on; box off;
ylim([min(Ploss) - 0.3 * yr, max(Ploss) + 0.1 * yr]);
xlim([P_pv(1) - 1, P_pv(end) + 1]);
set(ax2, 'FontSize', 12, 'XTick', P_pv);
set(ax1, 'XTick', P_pv);
xlabel('Solar PV output (MW, unity power factor)');
ylabel('Total active losses (MW)');
save_figure(fig, fullfile(opts.figures, 'fig4_pv_integration.png'), 1000);

% ---- Supplementary: extended sweep to find where losses turn upward ----
% Beyond the local load, surplus PV power flows back toward the rest of the
% network and losses grow again. The 0-40 MW range above may not reach
% that point, so the same bus is swept further.
P_ext = (0:5:300)';
[Vm_e, Vmax_e, Vmin_e, Ploss_e, iter_e, conv_e, Pslack_e] = pv_sweep(mpc0, bus, P_ext, opts, false);
[out.ext_Ploss_min, ie] = min(Ploss_e);
out.ext_P_at_min = P_ext(ie);
out.ext_P = P_ext;  out.ext_Ploss = Ploss_e;  out.ext_Vm_pv = Vm_e;  out.ext_conv = conv_e;
out.ext_Pslack = Pslack_e;  out.ext_Vm_at_min = Vm_e(ie);  out.ext_Pslack_at_min = Pslack_e(ie);
% first sweep point where losses exceed the base case again (NaN if none)
ib = find(P_ext > out.ext_P_at_min & Ploss_e > Ploss_e(1), 1);
if isempty(ib), out.ext_P_breakeven = NaN; else, out.ext_P_breakeven = P_ext(ib); end
fprintf('Extended sweep 0-%d MW: minimum losses %.4f MW at %d MW (|V| bus %d = %.4f pu, slack P = %.1f MW); losses exceed base case from %g MW; max Vm in sweep %.4f pu; all converged = %d\n', ...
    P_ext(end), out.ext_Ploss_min, out.ext_P_at_min, bus, Vm_e(ie), Pslack_e(ie), out.ext_P_breakeven, max(Vmax_e), all(conv_e));
write_csv(fullfile(opts.tables, 'pv_integration_extended.csv'), ...
    {'P_pv_MW', 'bus', 'Vm_pv_bus_pu', 'Vm_max_pu', 'Vm_min_pu', 'Ploss_MW', 'Pslack_MW', 'iterations', 'converged'}, ...
    [P_ext, bus * ones(numel(P_ext), 1), Vm_e, Vmax_e, Vmin_e, Ploss_e, Pslack_e, iter_e, conv_e]);

fig = figure('Visible', 'off');
plot(P_ext, Ploss_e, '-o', 'Color', c.main, 'MarkerFaceColor', c.main, 'LineWidth', 2, 'MarkerSize', 6);
hold on;
yl = [min(Ploss_e) - 1.5, max(Ploss_e) + 0.8];
plot(out.Pd_bus * [1 1], yl, '--', 'Color', c.ref, 'LineWidth', 1.5);
text(out.Pd_bus + 3, yl(2) - 1.2, sprintf('bus %d load = %.1f MW', bus, out.Pd_bus), ...
    'Color', c.ref, 'FontSize', 12);
plot(out.ext_P_at_min, out.ext_Ploss_min, 'o', 'MarkerSize', 13, 'LineWidth', 2.5, 'Color', c.accent);
text(out.ext_P_at_min, out.ext_Ploss_min - 0.4, ...
    sprintf('minimum %.3f MW at %d MW', out.ext_Ploss_min, out.ext_P_at_min), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 12, 'Color', c.accent);
patch([0 40 40 0], [yl(1) yl(1) yl(2) yl(2)], c.main, 'FaceAlpha', 0.07, 'EdgeColor', 'none');
text(20, yl(1) + 0.5, {'main sweep', '0-40 MW'}, 'HorizontalAlignment', 'center', 'FontSize', 11, 'Color', c.main);
hold off; grid on; box off;
ylim(yl); xlim([P_ext(1) - 2, P_ext(end) + 2]);
set(gca, 'FontSize', 12);
xlabel(sprintf('Solar PV output at bus %d (MW, unity power factor)', bus));
ylabel('Total active losses (MW)');
title(sprintf('Extended sweep: losses fall until %d MW of PV at bus %d (slack output %.0f MW), then rise', ...
    out.ext_P_at_min, bus, out.ext_Pslack_at_min), 'FontSize', 14);
save_figure(fig, fullfile(opts.figures, 'fig4b_pv_extended_sweep.png'), 850);
end


function [Vm_pv, Vm_max, Vm_min, Ploss, iter, conv, Pslack] = pv_sweep(mpc0, bus, P_pv, opts, verbose)
%PV_SWEEP  Solve the power flow for each PV output in P_pv [MW] at one bus.
%   Returns PV-bus voltage, network voltage range [pu], total losses and
%   slack-bus active power [MW], iteration count and convergence flag.
PD = 3;
n = numel(P_pv);
[Vm_pv, Vm_max, Vm_min, Ploss, Pslack] = deal(NaN(n, 1));
iter = zeros(n, 1);
conv = false(n, 1);
for s = 1:n
    mpc = mpc0;
    % PV at unity power factor = active-power injection = reduced net load.
    mpc.bus(bus, PD) = mpc0.bus(bus, PD) - P_pv(s);
    pf = run_powerflow(mpc, opts.tol, opts.max_it);
    iter(s) = pf.iter;
    conv(s) = pf.converged;
    if pf.converged
        Vm_pv(s)  = pf.Vm(bus);
        Vm_max(s) = max(pf.Vm);
        Vm_min(s) = min(pf.Vm);
        Ploss(s)  = pf.flows.Ploss_total;
        Pslack(s) = pf.flows.Pg(pf.sys.ref);
    end
    if verbose
        fprintf('  PV = %3d MW: Vm(bus %d) = %.4f pu, losses = %.4f MW, iter = %d, converged = %d\n', ...
            P_pv(s), bus, Vm_pv(s), Ploss(s), iter(s), conv(s));
    end
end
end
