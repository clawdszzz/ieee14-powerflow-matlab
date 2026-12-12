function res = compute_flows(mpc, sys, Ybus, Yf, Yt, Vm, Va)
%COMPUTE_FLOWS  Generator outputs, branch flows and losses from a solved state.
%
%   res = compute_flows(mpc, sys, Ybus, Yf, Yt, Vm, Va)
%
%   Purpose
%     Post-processes a converged power flow: the slack bus P and Q and the
%     PV-bus Q (the unknowns the solver did not iterate on), the complex
%     power at both ends of every branch, and the branch losses.
%
%   Inputs
%     mpc        MATPOWER case struct (for branch end buses)
%     sys        struct from prepare_case (baseMVA, ref, pv, Pd, Qd, Sg)
%     Ybus, Yf, Yt  admittance matrices from build_ybus [pu]
%     Vm, Va     solved voltage magnitude [pu] and angle [rad]
%
%   Output (struct res)
%     V          complex bus voltage [pu]
%     Sinj       calculated net injection V .* conj(Ybus V) [MVA]
%     Pg, Qg     generation per bus [MW, MVAr]: injection + load for the
%                solved unknowns (slack P, Q; PV-bus Q), scheduled otherwise
%     Sf, St     complex power entering each branch at its from / to end
%                [MVA], S = V_end .* conj(I_end)
%     Sloss      branch loss Sf + St [MVA]; real part is I^2 R, imaginary
%                part is I^2 X minus the reactive power from line charging
%     Ploss_total, Qloss_total  sums over all branches [MW, MVAr]
%
%   Reference
%     H. Saadat, Power System Analysis, Ch. 6 (line flows and losses).

F_BUS = 1; T_BUS = 2;
base = sys.baseMVA;

V = Vm(:) .* exp(1j * Va(:));
res.V    = V;
res.Sinj = V .* conj(Ybus * V) * base;                 % MVA

% Generation = net injection + load, but only for the quantities the power
% flow solved for: P and Q at the slack, Q at PV buses. Everything else
% keeps the scheduled value from the generator data.
Sd     = sys.Pd + 1j * sys.Qd;
Scalc  = res.Sinj + Sd;
res.Pg = real(sys.Sg);
res.Qg = imag(sys.Sg);
res.Pg(sys.ref) = real(Scalc(sys.ref));
res.Qg(sys.ref) = imag(Scalc(sys.ref));
res.Qg(sys.pv)  = imag(Scalc(sys.pv));

% Branch-end powers.
f = mpc.branch(:, F_BUS);
t = mpc.branch(:, T_BUS);
res.Sf = V(f) .* conj(Yf * V) * base;
res.St = V(t) .* conj(Yt * V) * base;
res.Sloss = res.Sf + res.St;
res.Ploss_total = sum(real(res.Sloss));
res.Qloss_total = sum(imag(res.Sloss));
end
