function [Ybus, Yf, Yt] = build_ybus(baseMVA, bus, branch)
%BUILD_YBUS  Bus admittance matrix from branch and shunt data (pi model).
%
%   [Ybus, Yf, Yt] = build_ybus(baseMVA, bus, branch)
%
%   Purpose
%     Assembles the nodal admittance matrix Ybus so that the bus current
%     injections satisfy I = Ybus * V. Every branch is a pi model with an
%     ideal transformer (complex tap) on the FROM side, as in MATPOWER.
%
%   Inputs
%     baseMVA  system base [MVA]
%     bus      MATPOWER bus matrix, buses numbered 1..nb
%     branch   MATPOWER branch matrix (r, x, b in pu; TAP ratio; SHIFT in
%              degrees; BR_STATUS = 0 means out of service)
%
%   Outputs
%     Ybus  nb x nb sparse complex bus admittance matrix [pu]
%     Yf    nl x nb sparse, If = Yf * V gives the current entering each
%           branch at its from end [pu] (zero row if out of service)
%     Yt    nl x nb sparse, same for the to end
%
%   Branch model (per branch, tau = TAP * exp(j*SHIFT)):
%       ys  = 1 / (r + j x)                series admittance
%       Ytt = ys + j b/2                   to-end self term
%       Yff = (ys + j b/2) / |tau|^2       from-end self term (tap side)
%       Yft = -ys / conj(tau)              = -ys / (tau_mag * e^{-j theta})
%       Ytf = -ys / tau                    = -ys / (tau_mag * e^{+j theta})
%     Bus shunts add (GS + j BS) / baseMVA on the diagonal (GS, BS are
%     given in MW / MVAr consumed at V = 1 pu).
%
%   Reference
%     H. Saadat, Power System Analysis, Ch. 6 (bus admittance matrix and
%     tap-changing transformer model); MATPOWER User's Manual, branch model
%     section (same pi model and tap convention).

F_BUS = 1; T_BUS = 2; BR_R = 3; BR_X = 4; BR_B = 5; TAP = 9; SHIFT = 10;
BR_STATUS = 11; GS = 5; BS = 6;

nb = size(bus, 1);
nl = size(branch, 1);

on  = find(branch(:, BR_STATUS) > 0);   % in-service branches only
f   = branch(on, F_BUS);
t   = branch(on, T_BUS);

ys  = 1 ./ (branch(on, BR_R) + 1j * branch(on, BR_X));   % series admittance
bc  = branch(on, BR_B);                                  % total line charging

tap = branch(on, TAP);
tap(tap == 0) = 1;                                       % 0 means plain line
tau = tap .* exp(1j * pi / 180 * branch(on, SHIFT));     % complex tap ratio

Ytt = ys + 1j * bc / 2;
Yff = Ytt ./ (tau .* conj(tau));
Yft = -ys ./ conj(tau);
Ytf = -ys ./ tau;

% Each branch adds a 2x2 block [Yff Yft; Ytf Ytt] at rows/cols (f, t).
Ysh  = (bus(:, GS) + 1j * bus(:, BS)) / baseMVA;
Ybus = sparse([f; f; t; t], [f; t; f; t], [Yff; Yft; Ytf; Ytt], nb, nb) ...
     + sparse(1:nb, 1:nb, Ysh, nb, nb);

% Branch-end current matrices, used later to compute line flows.
Yf = sparse([on; on], [f; t], [Yff; Yft], nl, nb);
Yt = sparse([on; on], [f; t], [Ytf; Ytt], nl, nb);
end
