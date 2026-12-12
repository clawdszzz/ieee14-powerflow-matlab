# IEEE 14-Bus Power Flow with a Hand-Written Newton–Raphson Solver (MATLAB)

**This solver is written from scratch. It converges in 4 iterations from a flat start to a 1e-8 pu mismatch and matches MATPOWER `runpf` within 5.5e-12 pu in voltage magnitude and 4.7e-10 MW in total losses (13.393 MW).**

## Background

A power-flow (load-flow) study finds the steady-state voltage at every bus of a network, and with it the power flowing through every line, for a given set of loads and generator schedules. Before a new plant such as a solar farm is connected to the grid, this study is run to check that voltages stay within limits, to find out how line flows and losses change, and to see what happens when a line trips. This project implements the whole chain (admittance matrix, Newton–Raphson solver, line flows) for the IEEE 14-bus test system. It validates the result against MATPOWER and then applies the solver to a solar PV integration study and an N-1 line-outage screening.

## Method

**Bus types.** Bus 1 is the slack bus: |V| and θ are given, and its P and Q are unknown and balance the losses. Buses 2, 3, 6 and 8 are PV buses: P and |V| are given, and Q and θ are unknown. The other 9 buses are PQ (load) buses: P and Q are given, and |V| and θ are unknown.

**Admittance matrix.** Each branch is a π model with an off-nominal tap $\tau = t\,e^{j\phi}$ on the from side, where $y_s = 1/(r+jx)$:

$$
Y_{ff} = \frac{y_s + j\frac{b}{2}}{|\tau|^2},\qquad
Y_{tt} = y_s + j\frac{b}{2},\qquad
Y_{ft} = -\frac{y_s}{\tau^*},\qquad
Y_{tf} = -\frac{y_s}{\tau}
$$

Bus shunts $(G_s + jB_s)/S_\text{base}$ are added on the diagonal.

**Power-injection equations (polar form).** With $Y_{ij} = |Y_{ij}|e^{j\theta_{ij}}$ and $V_i = |V_i|e^{j\delta_i}$:

$$
P_i = \sum_{j=1}^{n} |V_i||V_j||Y_{ij}|\cos(\theta_{ij} - \delta_i + \delta_j),\qquad
Q_i = -\sum_{j=1}^{n} |V_i||V_j||Y_{ij}|\sin(\theta_{ij} - \delta_i + \delta_j)
$$

**Newton–Raphson step.** The unknowns are the angles at the 13 PV and PQ buses and the magnitudes at the 9 PQ buses, which gives a 22 × 22 Jacobian:

$$
\begin{bmatrix} \Delta P \\ \Delta Q \end{bmatrix} =
\begin{bmatrix} J_1 = \dfrac{\partial P}{\partial \delta} & J_2 = \dfrac{\partial P}{\partial |V|} \\[2mm]
J_3 = \dfrac{\partial Q}{\partial \delta} & J_4 = \dfrac{\partial Q}{\partial |V|} \end{bmatrix}
\begin{bmatrix} \Delta \delta \\ \Delta |V| \end{bmatrix}
$$

The diagonal elements are, for example, $\partial P_i/\partial\delta_i = -Q_i - |V_i|^2 B_{ii}$ and $\partial Q_i/\partial|V_i| = Q_i/|V_i| - |V_i| B_{ii}$. The off-diagonal elements are non-zero only where buses $i$ and $j$ are connected. All four blocks are written analytically in [`src/newton_raphson.m`](src/newton_raphson.m), with the formula for each block in the comments. The iteration stops when $\max|[\Delta P;\Delta Q]| < 10^{-8}$ pu. Generator reactive-power limits are not enforced, the same as `pf.enforce_q_lims = 0` in MATPOWER.

## Validation against MATPOWER

Both solvers use the same case (`case14`), Newton–Raphson, a tolerance of 1e-8 and no Q limits. Source: [`results/tables/validation.csv`](results/tables/validation.csv).

| Check | Own solver | MATPOWER `runpf` | Abs. difference | Pass limit | Status |
| --- | --- | --- | --- | --- | --- |
| Ybus, max element difference vs `makeYbus` | – | – | 0 | < 1e-10 | PASS |
| NR iterations from flat start | 4 | – | – | ≤ 6 | PASS |
| Final max mismatch (pu) | 7.8e-15 | – | – | < 1e-8 | PASS |
| Max \|Vm\| difference (pu) | – | – | 5.5e-12 | < 1e-6 | PASS |
| Max \|Va\| difference (deg) | – | – | 2.6e-10 | < 1e-4 | PASS |
| Total active loss (MW) | 13.3933 | 13.3933 | 4.7e-10 | < 0.01 | PASS |
| Total reactive loss (MVAr) | 30.1224 | 30.1224 | 2.0e-9 | – | info |
| Slack P (MW) | 232.393 | 232.393 | 4.6e-9 | – | info |
| Slack Q (MVAr) | −16.549 | −16.549 | 7.0e-10 | – | info |

![Convergence](results/figures/fig1_convergence.png)

The mismatch falls 0.92 → 0.10 → 7.1e-4 → 6.0e-8 → 7.8e-15 pu. The number of correct digits roughly doubles at each step, which is the quadratic convergence expected of Newton's method.

![Voltage profile](results/figures/fig2_voltage_profile.png)

## Network

![One-line diagram](docs/one_line.png)

One-line diagram of the base case, with bus voltages, sending-end active power on every branch, generator outputs and loads, all taken from [`bus_results.csv`](results/tables/bus_results.csv) and [`branch_flows.csv`](results/tables/branch_flows.csv). The editable draw.io source is [`docs/ieee14_one_line.drawio`](docs/ieee14_one_line.drawio).

## Study 1: Solar PV integration

The PQ bus with the lowest base-case voltage is **bus 4** (1.0177 pu, 47.8 MW load). The PV plant is modelled as an active-power injection at unity power factor and swept over 0–40 MW in 5 MW steps. Every case converged in 4 iterations. Source: [`results/tables/pv_integration.csv`](results/tables/pv_integration.csv).

![PV integration](results/figures/fig4_pv_integration.png)

Across 0–40 MW, losses fall steadily from 13.393 MW to 9.461 MW (−29%), and the bus 4 voltage rises from 1.0177 to 1.0241 pu. The lowest loss in this range is therefore at its upper end. To find where losses start to rise again, the same bus was swept further, to 300 MW ([`pv_integration_extended.csv`](results/tables/pv_integration_extended.csv)):

![Extended PV sweep](results/figures/fig4b_pv_extended_sweep.png)

Losses reach their minimum of **3.477 MW at 185 MW** of PV. At that point the slack generator's output has dropped from 232.4 MW to 37.5 MW. Beyond the minimum, surplus PV power is pushed back through the network: at 300 MW the slack bus absorbs 74.0 MW and losses climb back to 6.973 MW.

## Study 2: N-1 contingency screening

Each of the 20 in-service branches is removed in turn. Before solving, a hand-written breadth-first search checks whether the network is still connected. Source: [`results/tables/n1_contingency.csv`](results/tables/n1_contingency.csv).

![N-1 minimum voltage](results/figures/fig5_n1_min_voltage.png)

- 19 outages solved, all within 4–5 iterations. One outage (7–8) islands bus 8 and is skipped.
- No outage pushes any bus below 0.95 pu. The worst case is **line 1–2**, with a minimum of 0.9935 pu at bus 5.
- Losing line 1–2 forces the slack power onto line 1–5, where flow rises from 75.5 MW to 261.0 MW (+185.5 MW, +246%). `case14` has no thermal ratings, so flow changes are reported in percent of the base-case flow rather than as overloads. Branches carrying less than 1 MW in the base case are left out of the percentage metric.
- Caveat: generator Q limits are not enforced, so the PV buses hold their voltage set points regardless of how much reactive power that requires. The voltages are therefore optimistic. In most cases the lowest voltage is simply bus 3's set point of 1.010 pu.

## Key findings

1. **The solver is exact to numerical precision.** It needs 4 Newton iterations from a flat start (7.8e-15 pu final mismatch) and agrees with MATPOWER within 5.5e-12 pu in |V|, 2.6e-10° in angle and 4.7e-10 MW in total losses (13.393 MW).
2. **PV at bus 4 cuts losses.** 40 MW of PV lowers total losses from 13.393 to 9.461 MW (−29%) and raises the bus 4 voltage from 1.018 to 1.024 pu. The loss curve bottoms out at 3.477 MW with 185 MW of PV, then rises as surplus power flows back toward the slack bus.
3. **The 14-bus system is N-1 secure for voltage (Q limits ignored).** None of the 19 solvable line outages drops a bus below 0.95 pu (worst: line 1–2, 0.9935 pu at bus 5). That same outage more than triples the flow on line 1–5, and line 7–8 is a radial link whose loss islands bus 8.

## How to run

1. Install MATPOWER **outside** this repo, for example next to it:
   ```bash
   git clone https://github.com/MATPOWER/matpower.git ../matpower
   ```
2. If MATPOWER is somewhere else, edit `MATPOWER_PATH` at the top of `main.m`, or set the `MATPOWER_PATH` environment variable.
3. Run from the repo root:
   ```bash
   matlab -batch "main"          # MATLAB
   octave --no-gui --eval "main" # GNU Octave
   ```
   All tables are written to `results/tables/` and all figures to `results/figures/`. A console log of the last run is in `results/run_log.txt`.

**Tested with:** MATLAB R2026b (26.2.0.3386108) and MATPOWER 8.1.1-dev (GitHub commit `b6c85b0`, 13-Nov-2026). The code avoids MATLAB-only features (`table`, `string`, `graph`, `arguments` blocks) so that it also runs in GNU Octave 8+, but it has **not yet been tested in Octave**.

MATPOWER is used only for case data (`loadcase`) and, in the validation stage, for `makeYbus`, `runpf` and `mpoption`. The solver itself (Ybus, Jacobian, Newton–Raphson, flows) does not call any MATPOWER routine.

## Repository layout

```
main.m                    runs stages 1-7
src/prepare_case.m        bus types, scheduled injections, flat start
src/build_ybus.m          Ybus (+ branch-end Yf, Yt) with taps, phase shift, charging, shunts
src/newton_raphson.m      polar NR with analytic four-block Jacobian
src/compute_flows.m       slack/PV generation, branch flows, losses
src/run_powerflow.m       wrapper: prepare -> Ybus -> NR -> flows (used by studies)
src/is_connected.m        BFS connectivity check for N-1
src/write_csv.m, save_figure.m, plot_colors.m   I/O and plotting helpers
studies/validate_matpower.m, pv_integration.m, n1_contingency.m
results/tables/*.csv, results/figures/*.png
docs/WALKTHROUGH_ID.md    code walkthrough and interview notes (Indonesian)
docs/one_line.png, docs/ieee14_one_line.drawio   one-line diagram (PNG + editable draw.io source)
```

## License

MIT, see [LICENSE](LICENSE).
