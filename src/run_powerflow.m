function pf = run_powerflow(mpc, tol, max_it)
%RUN_POWERFLOW  Full own power flow for one case: Ybus -> NR -> flows.
%
%   pf = run_powerflow(mpc, tol, max_it)
%
%   Purpose
%     Convenience wrapper used by the studies (PV sweep, N-1) so that every
%     scenario runs exactly the same chain: prepare_case, build_ybus,
%     newton_raphson (flat start) and compute_flows.
%
%   Inputs
%     mpc     MATPOWER case struct (possibly modified by the study)
%     tol     mismatch tolerance [pu]          (default 1e-8)
%     max_it  maximum Newton iterations        (default 20)
%
%   Output (struct pf)
%     sys, Ybus, Yf, Yt   from prepare_case / build_ybus
%     Vm [pu], Va [rad], iter, mis_hist [pu], converged
%     flows               struct from compute_flows (empty if not converged)

if nargin < 2 || isempty(tol),    tol = 1e-8; end
if nargin < 3 || isempty(max_it), max_it = 20; end

pf.sys = prepare_case(mpc);
[pf.Ybus, pf.Yf, pf.Yt] = build_ybus(mpc.baseMVA, mpc.bus, mpc.branch);
[pf.Vm, pf.Va, pf.iter, pf.mis_hist, pf.converged] = newton_raphson( ...
    pf.Ybus, pf.sys.Sbus, pf.sys.Vm0, pf.sys.Va0, ...
    pf.sys.ref, pf.sys.pv, pf.sys.pq, tol, max_it);

if pf.converged
    pf.flows = compute_flows(mpc, pf.sys, pf.Ybus, pf.Yf, pf.Yt, pf.Vm, pf.Va);
else
    pf.flows = [];
end
end
