# se3-guidewire-mechanics

MATLAB code for the computations in

> Stonko DP. *Stiff Guidewire-Blood Vessel Mechanics on SE(3).* Manuscript in preparation for Proceedings of the Royal Society A, 2026.

A stiff guidewire is clamped at the sheath in the groin, its tip floats free in the descending thoracic aorta, and it must stay inside the lumen of an elastic vessel held by surrounding tissue. The code computes the equilibrium of wire and vessel on a synthetic planar test vessel and on a non-planar one, and checks it against the analytical results of the paper. It reproduces every computed number in Section 6 and the data in Figures 3 to 5 and figure S2. All of these come from the spatial code in `matlab/threed/`, with a geometrically linear vessel beam and a constant lumen radius of 6 mm. The planar code in `matlab/`, with a turning-angle vessel energy, was used for drafts up to v30 and is kept as a second code.

Up to draft v30 the planar example used that older code and a lumen that widens from 6 to 10 mm. Its vessel energy does not resist changes of length, and neighbouring edges of the vessel polygon strained by between -41% and +36%. That problem also did not converge at half the node spacing. The planar example was therefore recomputed for v31.

`lean/` holds a Lean 4 formalization of the algebra and calculus behind Theorem 5.4, Corollary 5.5, Propositions 2.2 and 5.6 and the Bishop frame. See [`lean/README.md`](lean/README.md) for what it covers and what it does not.

Sections, theorems, figures and tables are numbered as in draft v31 of the paper. "ESM" is its electronic supplementary material.

All computation is in MATLAB. Python is used only to draw figures from the saved MATLAB results.

## Requirements

- MATLAB R2025b with the Optimization Toolbox (`fmincon`). Earlier releases with the interior-point `fmincon` and `HessianFcn` should work but were not tested.
- For the figures only: Python 3 with NumPy, SciPy and Matplotlib.

## Reproduce the paper

```matlab
cd matlab/threed
run_planar_beam('lsi')     % planar example: lengths, random starts, insertion (Sections 6.2 to 6.4, Figures 3, 4 and S2)
run_planar_beam('r')       % its mesh refinement. About 30 minutes, use matlab -batch
run_planar_sweep()         % other vessel parameters (Section 6.3)
run_demos_3d(30, 6)        % non-planar vessel and clock position (Sections 6.5 and 6.6, Figure 5, table S3)
soft_mode3d(30, 6)         % the softest admissible mode of the non-planar equilibrium
```

`run_planar_beam` overwrites its output files. The saved files are from a single call with all four parts, `run_planar_beam('lsir')`. Calls that take longer than about a minute should be run with `matlab -batch`.

Then, for the figures:

```bash
python3 figures/python/fig_obstacle.py OUT      # Figure 3 (panel B from planar_beam.mat)
python3 figures/python/fig_from_matlab.py OUT   # Figure 4 and figure S2
cd matlab/threed && python3 fig_3d_paper.py     # Figure 5, from results/run3d_R6.mat
```

## Where each number comes from

Files are in `matlab/threed/results/`.

| Paper | Value | Source |
|---|---|---|
| Section 6.3: wall reaction, multipliers against line load with H = 0 | 6.4721 against 6.4654 N | `planar_beam.log`, 120 mm |
| Section 6.3: contact arcs | 2.0739, 3.1734 and 1.2248 N | same |
| Section 6.3: peak displacement | 5.8708 mm | same |
| Section 6.3: rigid vessel | 10.485 N | same |
| Section 6.3: material force after the first edge, against B kappa^2/2 | at most 0.0127 N against 1.1449 N | same |
| ESM section S3: material force on the first edge | -0.4534 N | same |
| Section 7.1: edge strain and shortening of the vessel | -11.9% to +0.8%, 8.80 mm | same |
| Section 6.3: node spacing 0.8 and 0.4 mm | 6.5261 and 6.5492 N, 5.8782 and 5.8779 mm, material force at most 0.0126 and 0.0034 N | same, REFINEMENT |
| Section 6.3: twenty random starts, insertion in 10 mm steps | wire within 1.7e-6 and 6.9e-6 mm of the base solution | same |
| Section 6.3: other vessel parameters | 4.45 to 9.61 N, 1.17 to 11.10 mm | `planar_sweep.log` |
| Section 6.4: 60, 90, 120, 150 and 180 mm | E = 118.895957 N mm, displacements within 7.3e-7 mm | `planar_beam.log` |
| Section 6.4: 30 and 0 mm | E = 118.716255 and 113.963978 N mm, tip force 0.7500 and 1.7638 N | same |
| Section 6.4: H at the tip, last edge against the formula of Theorem 5.4 | -0.0339 against -0.0340 N, -0.3961 against -0.3965 N | same |
| Section 6.1: unique multipliers and second-order condition | smallest singular value 1.5e-2, reduced Hessian positive definite at every length | same, KKT diagnostics |
| Section 6.5: non-planar vessel | wall reaction 5.879 N (rigid 8.283 N), peak 4.901 mm | `run3d_R6.log`, part 4 |
| Section 6.5: material force | below 0.0155 N, against 0.967 N for B kappa^2/2 | same |
| Section 6.5: line load, vector form, against multipliers | 5.8765 against 5.8792 N | same |
| Section 6.6, table S3: clock shift | +2.81, -0.48, -6.86, -1.91, -0.24, -0.89 degrees | `run3d_R6.log`, part 5 |
| ESM section S5: second code, constant radius | 6.49 N, 5.87 mm | `matlab/results/checks_nested_R6.log` |

## The older planar code

```matlab
cd matlab
run_demos                          % widening lumen, every length, derivative checks, about a minute
run_checks_v17('const')            % constant lumen radius of 6 mm
run_checks_v17('nested', [], 6)    % constant radius at h = 1.6, 0.8 and 0.4 mm, about 4 minutes
```

This code uses a geometrically exact vessel energy (turning angles). The spatial code uses the geometrically linear beam, `B_v/2 sum |u_{i+1} - 2u_i + u_{i-1}|^2/h^3`, and the curvature-binormal wire energy of Bergou et al. A comparison on the planar geometry therefore compares two vessel models as well as two codes. With the widening lumen the solve at 0.8 mm stops on the step tolerance and gives no first-order certificate.

## Files

| File | Purpose |
|---|---|
| `matlab/threed/run_planar_beam.m`, `run_planar_sweep.m` | Every planar computation of Section 6 |
| `matlab/run_demos.m` | The older planar code: every length with the widening lumen |
| `matlab/kkt_diagnostics.m` | LICQ, second-order check, discrete thickness and the conditions of Proposition 5.3(ii) at a solution |
| `matlab/evar_geometry.m` | State 1 test vessel: sine iliac segment and straight aorta, lumen radius 6 to 10 mm |
| `matlab/build_problem.m` | Problem data, unknowns, and the column of every node coordinate |
| `matlab/pack_nodes.m`, `unpack_nodes.m` | Node positions to and from the vector of unknowns |
| `matlab/bend_energy.m` | Turning-angle bending energy of a polygon, with exact gradient and Hessian |
| `matlab/objective.m` | Total energy: wire, vessel and foundation |
| `matlab/contact_terms.m` | Lumen constraint at the wire nodes, with exact Jacobian and weighted Hessian |
| `matlab/constraints.m` | All constraints in the form `fmincon` expects |
| `matlab/lagrangian_hessian.m` | Exact Hessian of the Lagrangian |
| `matlab/solve_equilibrium.m` | One interior-point solve |
| `matlab/continuation_solve.m` | Nearly rigid vessel, then raise the wire stiffness, then relax the foundation |
| `matlab/postprocess.m` | Contact forces, line load with H = 0, material force H from the multipliers, contact arcs |
| `matlab/check_derivatives.m` | Finite-difference check of every derivative |
| `matlab/audit_solution.m` | Independent checks of a saved equilibrium: feasibility, inactive box bounds, the signs required by equation (15) on each contact arc, and the force balance |
| `matlab/report_v18.m` | Quantities read from the saved solutions: stretch of the planar vessel polygon, where the wire leaves the iliac segment (Figures 4B and 5D), the tip position at equilibrium (§6.2) and the extremes of the clock shift (§6.6). Writes `results/report_v18.json` and `.log` |
| `matlab/run_checks_v17.m` | Further checks of the planar computation: strict complementarity, the second-order condition in H^1, constant radius, mesh refinement |
| `matlab/continuation_solve_strict.m`, `mesh_strict.m` | Continuation that accepts only exit flag 1, used to document the stall at h = 0.8 mm with the widening lumen |
| `matlab/run_logged.m` | Run a function and keep the command-window output in a file |
| `matlab/threed/run_demos_3d.m` | Every spatial computation of Sections 6.5 and 6.6 |
| `matlab/threed/geometry3d.m`, `build_problem3d.m`, `objective3d.m`, `wire_bend3d.m`, `contact_terms3d.m`, `constraints3d.m`, `lagrangian_*3d.m`, `solve_equilibrium3d.m`, `continuation_solve3d.m` | The spatial counterparts of the planar files |
| `matlab/threed/postprocess3d.m`, `kkt_diagnostics3d.m`, `clock_shift3d.m`, `soft_mode3d.m`, `check_derivatives3d.m` | Forces, line load in vector and Frenet form, KKT diagnostics, clock shift (Proposition 2.2), softest mode, derivative check |
| `matlab/threed/fig_3d_paper.py`, `fig_3d.py` | Figure 5, and working figures |
| `matlab/results/` | Saved equilibria, `summary.json` and the run log |
| `figures/python/` | Drawing scripts for Figures 3 and 4 and figure S2 |
| `figures/*.pdf` | The figures of the paper. `fig_anatomy`, `fig_lift` and `fig_contact` (Figures 1 and 2 and figure S1) are schematics. |

## The discrete problem of the older planar code

The problem solved by the spatial code is in ESM section S3.

    minimize   B/2 sum phi_j^2/l_j  +  B_v/2 sum (phi_i - phi_i^ref)^2/l_i  +  1/2 sum k_i |x_i - P_i|^2
    subject to dist(y_j, vessel polygon)^2 - delta_j^2 <= 0      (wire inside the lumen)
               |y_j - y_{j-1}|^2 = h^2                           (wire does not stretch)
               (y_1 - y_0) x t_0 = 0                              (direction of the sheath)

`phi` is the signed turning angle at a node and `l` the mean length of the two adjacent edges. `x_i` are the vessel nodes, `y_j` the wire nodes and `P_i` State 1. The turning-angle energy is the standard bending energy of a polygonal rod (Bergou et al. 2008).

Parameters: wire bending stiffness B = 158.4 GPa times the second moment of area of a 0.035 inch section (4856.6 N mm^2, Lunderquist Extra Stiff, Harrison et al. 2011), vessel bending stiffness 200 N mm^2, foundation 0.0158 N/mm^2, node spacing 1.598 mm (the spacing closest to 1.6 mm that divides the vessel evenly).

## Notes from the code audit (31 October 2026)

- `run_demos` was re-run from a clean copy. Every reported number matched the 16 October run to the printed precision.
- `audit_solution` confirms, for each saved equilibrium, that the lumen constraint and edge lengths hold to 2e-7 mm^2 and 1e-13 mm, that the 25 mm box bounds are inactive (largest node move 21.0 mm), and that on both inner-wall arcs the curvature toward the wall is positive and concave and the line load is positive, as equation (15) requires.
- In `continuation_solve`, an intermediate step that stops on step size (exit flag 2) is accepted and the continuation goes on. Only solves with exit flag 1 (first-order optimality met) are reported.
- When `run_demos` is driven from outside the MATLAB desktop (for example by an automation tool), `diary` may write an empty log. The log in `results/` was captured from the command window.

## License

MIT. See [LICENSE](LICENSE).

## Citation

See [CITATION.cff](CITATION.cff). Please cite the paper once it is published.

The LICQ values of the mesh refinement with the older planar code (smallest singular values 0.015, 0.0075 and 0.0038) are in `matlab/results/checks_nested_R6.json` (`licq_smin`).
