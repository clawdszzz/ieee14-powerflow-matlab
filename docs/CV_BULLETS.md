Power Flow Study of the IEEE 14-Bus System (MATLAB) | Dec 2026 | github.com/clawdszzz/ieee14-powerflow-matlab
- Built a Newton–Raphson power-flow solver from scratch (Ybus with transformer taps and line charging, analytic Jacobian), converging in 4 iterations to 1e-8 pu and matching MATPOWER within 5.5e-12 pu.
- Simulated 0–40 MW of solar PV at bus 4: total losses fell from 13.39 MW to 9.46 MW (−29%) at 40 MW of PV, while bus voltage rose to 1.024 pu; an extended sweep located the loss minimum at 185 MW (3.48 MW).
- Screened 20 N-1 line outages; none pushed a bus below 0.95 pu (generator Q limits not enforced), with the worst case on line 1–2 (0.993 pu at bus 5, line 1–5 flow +246%); outage of line 7–8 islands bus 8.
