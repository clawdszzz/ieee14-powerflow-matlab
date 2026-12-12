function sys = prepare_case(mpc)
%PREPARE_CASE  Classify buses and build the scheduled power injections.
%
%   sys = prepare_case(mpc)
%
%   Purpose
%     Turns a MATPOWER case struct into the quantities a power-flow solver
%     needs: bus-type index sets (slack / PV / PQ), the scheduled net complex
%     power injection at every bus, and the initial voltage guess.
%
%   Input
%     mpc  MATPOWER case struct (baseMVA, bus, gen, branch) with bus numbers
%          1..nb in order (asserted below).
%
%   Output (struct sys)
%     baseMVA   system base power [MVA]
%     nb        number of buses
%     ref, pv, pq  column vectors of bus indices for slack (type 3),
%               PV (type 2) and PQ (type 1) buses
%     Sbus      scheduled net injection S = (Pg - Pd) + j(Qg - Qd) [pu]
%               (Qg only matters at PQ buses; at PV/slack buses it is an
%               unknown that the power flow solves for)
%     Vm0       initial voltage magnitude [pu]: 1.0 at PQ buses, generator
%               set point VG at slack and PV buses (flat start)
%     Va0       initial voltage angle [rad]: 0 everywhere except the slack,
%               which keeps its reference angle from the case data
%     Sg        scheduled generation per bus [MVA]
%     Pd, Qd    bus loads [MW, MVAr]
%
%   Reference
%     H. Saadat, Power System Analysis, Ch. 6 (power flow problem: bus
%     classification and net scheduled injections).

% Column indices of the MATPOWER data format (see MATPOWER idx_bus/idx_gen).
BUS_I = 1; BUS_TYPE = 2; PD = 3; QD = 4; VA = 9;
GEN_BUS = 1; PG = 2; QG = 3; VG = 6; GEN_STATUS = 8;

nb = size(mpc.bus, 1);
assert(isequal(mpc.bus(:, BUS_I), (1:nb)'), ...
    'prepare_case: bus numbers must be consecutive 1..nb (use ext2int first).');

sys.baseMVA = mpc.baseMVA;
sys.nb      = nb;

% Bus classification: what is specified vs. what is unknown.
%   slack (3): |V| and angle specified; P and Q unknown (balances losses)
%   PV    (2): P and |V| specified;     Q and angle unknown
%   PQ    (1): P and Q specified;       |V| and angle unknown
type    = mpc.bus(:, BUS_TYPE);
sys.ref = find(type == 3);
sys.pv  = find(type == 2);
sys.pq  = find(type == 1);
assert(isscalar(sys.ref), 'prepare_case: exactly one slack bus expected.');

% Only in-service generators inject power.
on   = mpc.gen(:, GEN_STATUS) > 0;
gbus = mpc.gen(on, GEN_BUS);
Sg   = accumarray(gbus, mpc.gen(on, PG) + 1j * mpc.gen(on, QG), [nb 1]);   % MVA
Sd   = mpc.bus(:, PD) + 1j * mpc.bus(:, QD);                                % MVA

sys.Sbus = (Sg - Sd) / mpc.baseMVA;                                        % pu
sys.Sg   = Sg;                                                             % MVA
sys.Pd   = mpc.bus(:, PD);
sys.Qd   = mpc.bus(:, QD);

% Flat start: |V| = 1 pu and angle = 0, except that voltage-controlled buses
% start at their generator set point (that value is fixed, not iterated).
sys.Vm0 = ones(nb, 1);
sys.Va0 = zeros(nb, 1);
vc = gbus(type(gbus) == 2 | type(gbus) == 3);
gv = mpc.gen(on, VG);
gv = gv(type(gbus) == 2 | type(gbus) == 3);
sys.Vm0(vc) = gv;
sys.Va0(sys.ref) = mpc.bus(sys.ref, VA) * pi / 180;
end
