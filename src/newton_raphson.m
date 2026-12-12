function [Vm, Va, iter, mis_hist, converged] = newton_raphson(Ybus, Sbus, Vm0, Va0, ref, pv, pq, tol, max_it)
%NEWTON_RAPHSON  Polar-form Newton-Raphson power flow.
%
%   [Vm, Va, iter, mis_hist, converged] = ...
%       newton_raphson(Ybus, Sbus, Vm0, Va0, ref, pv, pq, tol, max_it)
%
%   Purpose
%     Solves the power-flow equations  S_i = V_i * conj(sum_j Y_ij V_j)
%     for the unknown bus angles (all buses except the slack) and voltage
%     magnitudes (PQ buses), so that the computed injections match Sbus.
%
%   Inputs
%     Ybus      nb x nb bus admittance matrix [pu]
%     Sbus      scheduled net injection Pg - Pd + j(Qg - Qd) [pu]
%     Vm0, Va0  initial voltage magnitude [pu] and angle [rad]
%     ref, pv, pq  index vectors of slack, PV and PQ buses
%     tol       convergence tolerance on max |mismatch| [pu]
%     max_it    maximum number of Newton iterations
%
%   Outputs
%     Vm, Va    solved voltage magnitude [pu] and angle [rad]
%     iter      number of Newton updates performed
%     mis_hist  max |mismatch| [pu] at iterations 0..iter
%     converged true if max |mismatch| < tol (no error is thrown otherwise)
%
%   Equations (Saadat, Power System Analysis, Ch. 6, Newton-Raphson power
%   flow in polar form), with
%   Y_ij = |Y_ij| e^{j theta_ij}, V_i = |V_i| e^{j delta_i}:
%     P_i =  sum_j |V_i||V_j||Y_ij| cos(theta_ij - delta_i + delta_j)
%     Q_i = -sum_j |V_i||V_j||Y_ij| sin(theta_ij - delta_i + delta_j)
%   Newton step:  [dP; dQ] = [J1 J2; J3 J4] [d_delta; d_|V|]
%     J1 = dP/d delta,  J2 = dP/d|V|,  J3 = dQ/d delta,  J4 = dQ/d|V|
%   Rows: dP at PV+PQ buses, dQ at PQ buses.
%   Columns: delta at PV+PQ buses, |V| at PQ buses.

pvpq = [pv(:); pq(:)];
npvpq = numel(pvpq);
% The slack bus is the angle reference and absorbs the power balance, so
% none of its variables may appear among the unknowns.
assert(~any(ismember(ref, pvpq)), 'newton_raphson: slack bus listed as PV/PQ');
Vm = Vm0(:);
Va = Va0(:);

mis_hist  = zeros(max_it + 1, 1);
converged = false;
iter      = 0;

while true
    % --- Mismatch: scheduled minus calculated injection ---
    V   = Vm .* exp(1j * Va);
    S   = V .* conj(Ybus * V);           % calculated P_i + jQ_i [pu]
    dS  = Sbus - S;
    mis = [real(dS(pvpq)); imag(dS(pq))];
    mis_hist(iter + 1) = max(abs(mis));

    if mis_hist(iter + 1) < tol
        converged = true;
        break;
    end
    if iter >= max_it
        break;
    end

    % --- Analytic Jacobian, polar form ---
    J = polar_jacobian(Ybus, V, Vm, S, pv, pq);

    % --- Newton update ---
    dx = J \ mis;
    Va(pvpq) = Va(pvpq) + dx(1:npvpq);
    Vm(pq)   = Vm(pq)   + dx(npvpq + 1:end);
    iter = iter + 1;
end

mis_hist = mis_hist(1:iter + 1);
end


function J = polar_jacobian(Ybus, V, Vm, S, pv, pq)
%POLAR_JACOBIAN  Four-block Jacobian of the polar power-flow equations.
%
%   Uses E_ij = V_i conj(Y_ij) conj(V_j)
%            = |V_i||V_j||Y_ij| e^{-j(theta_ij - delta_i + delta_j)}
%   so that  Re(E_ij) =  |V_i||V_j||Y_ij| cos(theta_ij - delta_i + delta_j)
%            Im(E_ij) = -|V_i||V_j||Y_ij| sin(theta_ij - delta_i + delta_j)
%   Then, for j ~= i (Saadat Ch. 6, polar Jacobian elements):
%     J1_ij = dP_i/d delta_j = -|V_i||V_j||Y_ij| sin(.)  =  Im(E_ij)
%     J2_ij = dP_i/d|V_j|    =  |V_i||Y_ij| cos(.)       =  Re(E_ij)/|V_j|
%     J3_ij = dQ_i/d delta_j = -|V_i||V_j||Y_ij| cos(.)  = -Re(E_ij)
%     J4_ij = dQ_i/d|V_j|    = -|V_i||Y_ij| sin(.)       =  Im(E_ij)/|V_j|
%   and on the diagonal, written with P_i, Q_i and Y_ii = G_ii + jB_ii:
%     J1_ii = -Q_i - |V_i|^2 B_ii
%     J2_ii =  P_i/|V_i| + |V_i| G_ii
%     J3_ii =  P_i - |V_i|^2 G_ii
%     J4_ii =  Q_i/|V_i| - |V_i| B_ii
%   The blocks have the sparsity pattern of Ybus: bus i only couples to
%   buses it is connected to.

nb   = numel(V);
pvpq = [pv(:); pq(:)];
Dv   = sparse(1:nb, 1:nb, V, nb, nb);
E    = Dv * conj(Ybus) * conj(Dv);
E    = E - sparse(1:nb, 1:nb, diag(E), nb, nb);   % keep off-diagonal terms
invVm = sparse(1:nb, 1:nb, 1 ./ Vm, nb, nb);

P = real(S);  Q = imag(S);
G = real(diag(Ybus));  B = imag(diag(Ybus));
dg = @(x) sparse(1:nb, 1:nb, x, nb, nb);

dP_dd = imag(E)         + dg(-Q - Vm.^2 .* B);   % J1
dP_dV = real(E) * invVm + dg(P ./ Vm + Vm .* G); % J2
dQ_dd = -real(E)        + dg(P - Vm.^2 .* G);    % J3
dQ_dV = imag(E) * invVm + dg(Q ./ Vm - Vm .* B); % J4

J = [dP_dd(pvpq, pvpq), dP_dV(pvpq, pq);
     dQ_dd(pq,   pvpq), dQ_dV(pq,   pq)];
end
