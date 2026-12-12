%MAIN  IEEE 14-bus power-flow study: own Newton-Raphson solver + studies.
%
%   Runs, in order:
%     Stage 1  load case14, classify buses, build scheduled injections
%     Stage 2  own Ybus, checked against MATPOWER makeYbus
%     Stage 3  own polar Newton-Raphson from flat start
%     Stage 4  slack/PV generation, branch flows, losses -> CSV
%     Stage 5  validation against MATPOWER runpf          (studies/)
%     Stage 6  solar PV integration sweep at weakest PQ bus (studies/)
%     Stage 7  N-1 branch-outage screening                (studies/)
%
%   Works in MATLAB R2021a+ and GNU Octave 8+. Only MATPOWER_PATH below
%   needs to be set. MATPOWER is used for case data (loadcase) and, in
%   the validation stage only, for makeYbus / runpf / mpoption.

%% ---------------- Configuration ----------------
MATPOWER_PATH = fullfile('..', 'matpower');   % relative to this repo, or absolute
if ~isempty(getenv('MATPOWER_PATH'))          % optional override from the shell
    MATPOWER_PATH = getenv('MATPOWER_PATH');
end

TOL    = 1e-8;    % NR convergence tolerance on max |mismatch| [pu]
MAX_IT = 20;      % NR iteration limit

%% ---------------- Paths ----------------
root = fileparts(mfilename('fullpath'));
if isempty(root), root = pwd; end
if ~(numel(MATPOWER_PATH) > 1 && (MATPOWER_PATH(1) == '/' || MATPOWER_PATH(2) == ':'))
    MATPOWER_PATH = fullfile(root, MATPOWER_PATH);
end
mp_dirs = {'lib', 'data', fullfile('mips', 'lib'), ...
           fullfile('mp-opt-model', 'lib'), fullfile('mptest', 'lib')};
for k = 1:numel(mp_dirs)
    d = fullfile(MATPOWER_PATH, mp_dirs{k});
    if exist(d, 'dir'), addpath(d); end
end
assert(exist('loadcase', 'file') == 2, ...
    'MATPOWER not found. Set MATPOWER_PATH at the top of main.m.');
addpath(fullfile(root, 'src'), fullfile(root, 'studies'));

opts.root    = root;
opts.tables  = fullfile(root, 'results', 'tables');
opts.figures = fullfile(root, 'results', 'figures');
opts.tol     = TOL;
opts.max_it  = MAX_IT;
if ~exist(opts.tables, 'dir'),  mkdir(opts.tables);  end
if ~exist(opts.figures, 'dir'), mkdir(opts.figures); end
set(0, 'DefaultFigureVisible', 'off');

%% ---------------- Stage 1: data ----------------
fprintf('\n=== Stage 1: case data ===\n');
mpc = loadcase('case14');
sys = prepare_case(mpc);
fprintf('Buses: %d slack, %d PV, %d PQ (total %d)\n', ...
    numel(sys.ref), numel(sys.pv), numel(sys.pq), sys.nb);
fprintf('Slack bus: %d | PV buses: %s\n', sys.ref, mat2str(sys.pv'));
fprintf('Total load: %.1f MW, %.1f MVAr\n', sum(sys.Pd), sum(sys.Qd));

%% ---------------- Stage 2: Ybus ----------------
fprintf('\n=== Stage 2: Ybus ===\n');
[Ybus, Yf, Yt] = build_ybus(mpc.baseMVA, mpc.bus, mpc.branch);
Ybus_mp = makeYbus(mpc.baseMVA, mpc.bus, mpc.branch);   % validation only
ybus_err = full(max(abs(Ybus(:) - Ybus_mp(:))));
fprintf('Ybus: %dx%d, %d nonzeros, max |Ybus_own - Ybus_mp| = %.3e (limit 1e-10)\n', ...
    size(Ybus, 1), size(Ybus, 2), nnz(Ybus), ybus_err);
assert(ybus_err < 1e-10, 'Ybus check failed');

%% ---------------- Stage 3: Newton-Raphson ----------------
fprintf('\n=== Stage 3: Newton-Raphson (flat start) ===\n');
[Vm, Va, iter, mis_hist, converged] = newton_raphson(Ybus, sys.Sbus, ...
    sys.Vm0, sys.Va0, sys.ref, sys.pv, sys.pq, TOL, MAX_IT);
for k = 1:numel(mis_hist)
    fprintf('  iter %d: max |mismatch| = %.3e pu\n', k - 1, mis_hist(k));
end
assert(converged, 'Newton-Raphson did not converge');
fprintf('Converged in %d iterations.\n', iter);
% Jacobian sparsity: J has the nonzero pattern of the matching Ybus blocks.
pvpq = [sys.pv; sys.pq];
Ypat = spones(Ybus);
Jpat = [Ypat(pvpq, pvpq), Ypat(pvpq, sys.pq); Ypat(sys.pq, pvpq), Ypat(sys.pq, sys.pq)];
fprintf('Jacobian: %dx%d, %d structural nonzeros (%.1f%%); Ybus: %d of %d nonzeros (%.1f%%)\n', ...
    size(Jpat, 1), size(Jpat, 2), nnz(Jpat), 100 * nnz(Jpat) / numel(Jpat), ...
    nnz(Ybus), numel(Ybus), 100 * nnz(Ybus) / numel(Ybus));

%% ---------------- Stage 4: flows and losses ----------------
fprintf('\n=== Stage 4: flows and losses ===\n');
flows = compute_flows(mpc, sys, Ybus, Yf, Yt, Vm, Va);
fprintf('Slack bus %d: P = %.3f MW, Q = %.3f MVAr\n', sys.ref, ...
    flows.Pg(sys.ref), flows.Qg(sys.ref));
for k = sys.pv'
    fprintf('PV bus %2d: Q = %8.3f MVAr\n', k, flows.Qg(k));
end
fprintf('Total losses: %.4f MW, %.4f MVAr\n', flows.Ploss_total, flows.Qloss_total);

write_csv(fullfile(opts.tables, 'bus_results.csv'), ...
    {'bus', 'type', 'Vm_pu', 'Va_deg', 'Pg_MW', 'Qg_MVAr', 'Pd_MW', 'Qd_MVAr'}, ...
    [mpc.bus(:, 1), mpc.bus(:, 2), Vm, Va * 180 / pi, ...
     flows.Pg, flows.Qg, sys.Pd, sys.Qd]);
write_csv(fullfile(opts.tables, 'branch_flows.csv'), ...
    {'from', 'to', 'Pf_MW', 'Qf_MVAr', 'Pt_MW', 'Qt_MVAr', 'Ploss_MW', 'Qloss_MVAr'}, ...
    [mpc.branch(:, 1:2), real(flows.Sf), imag(flows.Sf), real(flows.St), ...
     imag(flows.St), real(flows.Sloss), imag(flows.Sloss)]);

base.mpc = mpc;  base.sys = sys;  base.Ybus = Ybus;  base.ybus_err = ybus_err;
base.Vm = Vm;  base.Va = Va;  base.iter = iter;  base.mis_hist = mis_hist;
base.flows = flows;

%% ---------------- Stage 5: validation ----------------
fprintf('\n=== Stage 5: validation against MATPOWER runpf ===\n');
val = validate_matpower(base, opts);

%% ---------------- Stage 6: PV integration ----------------
if exist('pv_integration', 'file')
    fprintf('\n=== Stage 6: solar PV integration ===\n');
    pv_res = pv_integration(base, opts);
end

%% ---------------- Stage 7: N-1 contingency ----------------
if exist('n1_contingency', 'file')
    fprintf('\n=== Stage 7: N-1 contingency screening ===\n');
    n1_res = n1_contingency(base, opts);
end

fprintf('\nDone. Tables in results/tables, figures in results/figures.\n');
