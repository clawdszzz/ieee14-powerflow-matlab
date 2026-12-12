function out = n1_contingency(base, opts)
%N1_CONTINGENCY  Screen all single-branch outages (N-1) with the own solver.
%
%   out = n1_contingency(base, opts)
%
%   Purpose
%     Removes each in-service branch in turn, checks with a BFS whether the
%     network stays connected, and if so solves the power flow from flat
%     start. Records convergence, iterations, the lowest and highest bus
%     voltage, and the largest change in branch active-power flow relative
%     to the base case. case14 has no thermal ratings, so flow changes are
%     reported in percent of base flow, not as overloads.
%
%   Inputs
%     base  struct from main.m (mpc, flows.Sf [MVA])
%     opts  struct: tables, figures (output folders), tol, max_it
%
%   Output (struct out), one entry per branch
%     from, to, status ('ok' | 'islanded' | 'diverged'), iter,
%     Vm_min [pu], bus_min, Vm_max [pu], dP_pct [%] and its branch
%     (dP_from, dP_to), dP_MW [MW]; plus n_below (cases with Vm_min < 0.95)
%
%   Flow change: for every remaining branch with base |Pf| >= MIN_BASE_MW,
%       dP% = (|Pf_outage| - |Pf_base|) / |Pf_base| * 100
%   and the branch with the largest |dP%| is reported. Branches carrying
%   less than MIN_BASE_MW in the base case are excluded from the percent
%   metric because a tiny denominator makes the percentage meaningless.
%
%   Writes results/tables/n1_contingency.csv and
%   results/figures/fig5_n1_min_voltage.png.

BR_STATUS = 11;
MIN_BASE_MW = 1;
V_LIMIT = 0.95;

mpc0 = base.mpc;
nb   = size(mpc0.bus, 1);
Pf0  = abs(real(base.flows.Sf));
cases = find(mpc0.branch(:, BR_STATUS) > 0);
nc   = numel(cases);

out.from = mpc0.branch(cases, 1);
out.to   = mpc0.branch(cases, 2);
out.status = cell(nc, 1);
[out.iter, out.Vm_min, out.bus_min, out.Vm_max, out.dP_pct, out.dP_from, ...
    out.dP_to, out.dP_MW] = deal(NaN(nc, 1));

for c = 1:nc
    br  = cases(c);
    mpc = mpc0;
    mpc.branch(br, BR_STATUS) = 0;
    tag = sprintf('%d-%d', out.from(c), out.to(c));

    [ok, reached] = is_connected(nb, mpc.branch);
    if ~ok
        out.status{c} = 'islanded';
        fprintf('  outage %-6s: islanded (bus %s cut off), skipped\n', tag, ...
            mat2str(find(~reached)'));
        continue;
    end

    pf = run_powerflow(mpc, opts.tol, opts.max_it);
    out.iter(c) = pf.iter;
    if ~pf.converged
        out.status{c} = 'diverged';
        fprintf('  outage %-6s: did not converge in %d iterations\n', tag, pf.iter);
        continue;
    end
    out.status{c} = 'ok';
    [out.Vm_min(c), out.bus_min(c)] = min(pf.Vm);
    out.Vm_max(c) = max(pf.Vm);

    Pf = abs(real(pf.flows.Sf));
    valid = (1:size(mpc.branch, 1))' ~= br & Pf0 >= MIN_BASE_MW;
    pct = NaN(size(Pf));
    pct(valid) = (Pf(valid) - Pf0(valid)) ./ Pf0(valid) * 100;
    [~, j] = max(abs(pct));            % max ignores NaN
    out.dP_pct(c)  = pct(j);
    out.dP_MW(c)   = Pf(j) - Pf0(j);
    out.dP_from(c) = mpc.branch(j, 1);
    out.dP_to(c)   = mpc.branch(j, 2);

    fprintf('  outage %-6s: %d iter, Vm min %.4f pu (bus %2d), max %.4f pu, largest flow change %+7.1f%% on %d-%d (%+.1f MW)\n', ...
        tag, out.iter(c), out.Vm_min(c), out.bus_min(c), out.Vm_max(c), ...
        out.dP_pct(c), out.dP_from(c), out.dP_to(c), out.dP_MW(c));
end

solved = strcmp(out.status, 'ok');
out.n_cases   = nc;
out.n_solved  = sum(solved);
out.n_island  = sum(strcmp(out.status, 'islanded'));
out.n_div     = sum(strcmp(out.status, 'diverged'));
out.n_below   = sum(solved & out.Vm_min < V_LIMIT);
[~, w] = min(out.Vm_min);              % worst case by minimum voltage
out.worst = w;
fprintf('Screened %d outages: %d solved, %d islanded, %d diverged; %d with a bus below %.2f pu\n', ...
    nc, out.n_solved, out.n_island, out.n_div, out.n_below, V_LIMIT);
fprintf('Lowest voltage: outage %d-%d -> %.4f pu at bus %d\n', out.from(w), out.to(w), ...
    out.Vm_min(w), out.bus_min(w));

% ---- CSV ----
rows = cell(nc, 12);
for c = 1:nc
    if isnan(out.dP_from(c)), lbl = ''; else, lbl = sprintf('%d-%d', out.dP_from(c), out.dP_to(c)); end
    rows(c, :) = {out.from(c), out.to(c), out.status{c}, out.iter(c), out.Vm_min(c), ...
        out.bus_min(c), out.Vm_max(c), out.dP_pct(c), lbl, out.dP_MW(c), ...
        double(solved(c) && out.Vm_min(c) < V_LIMIT), MIN_BASE_MW};
end
write_csv(fullfile(opts.tables, 'n1_contingency.csv'), ...
    {'from', 'to', 'status', 'iterations', 'Vm_min_pu', 'Vm_min_bus', 'Vm_max_pu', ...
     'max_flow_change_pct', 'max_flow_change_branch', 'max_flow_change_MW', ...
     'below_0p95', 'pct_min_base_MW'}, rows);

% ---- Figure 5: minimum voltage per outage, sorted lowest first ----
idx = find(solved);
[vs, o] = sort(out.Vm_min(idx), 'ascend');
idx = idx(o);
labels = cell(numel(idx), 1);
for k = 1:numel(idx)
    labels{k} = sprintf('%d-%d (bus %d)', out.from(idx(k)), out.to(idx(k)), out.bus_min(idx(k)));
end
cl = plot_colors();
fig = figure('Visible', 'off');
y = numel(idx):-1:1;                   % lowest at the top
barh(y, vs, 0.65, 'FaceColor', cl.main, 'EdgeColor', 'none');
hold on;
below = vs < V_LIMIT;
if any(below)
    barh(y(below), vs(below), 0.65, 'FaceColor', cl.warn, 'EdgeColor', 'none');
end
plot([V_LIMIT V_LIMIT], [0.3, numel(idx) + 0.7], '--', 'Color', cl.ref, 'LineWidth', 2);
text(V_LIMIT + 0.002, numel(idx) + 1.0, '0.95 pu limit', 'Color', cl.ref, 'FontSize', 12);
for k = 1:numel(idx)
    text(vs(k) + 0.002, y(k), sprintf('%.3f', vs(k)), 'FontSize', 11, 'VerticalAlignment', 'middle');
end
hold off; grid on; box off;
set(gca, 'YTick', fliplr(y), 'YTickLabel', flipud(labels), 'FontSize', 11);
xlim([0.90, max(1.0, max(vs) + 0.02)]);
ylim([0.3, numel(idx) + 1.5]);
xlabel('Lowest bus voltage in the network (pu)');
ylabel('Branch outage (bus with lowest voltage)');
if out.n_below == 0
    ttl = sprintf('No single line outage pushes any bus below 0.95 pu (worst: %d-%d, %.3f pu)', ...
        out.from(w), out.to(w), out.Vm_min(w));
else
    ttl = sprintf('%d of %d line outages push a bus below 0.95 pu (worst: %d-%d, %.3f pu)', ...
        out.n_below, out.n_solved, out.from(w), out.to(w), out.Vm_min(w));
end
title(ttl, 'FontSize', 14);
save_figure(fig, fullfile(opts.figures, 'fig5_n1_min_voltage.png'), 1100);
end

