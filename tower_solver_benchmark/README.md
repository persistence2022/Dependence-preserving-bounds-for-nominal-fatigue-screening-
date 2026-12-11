# Tower solver benchmark

The program compares sparse condensed and augmented direct solves, a reduced port solve, and a remainder-bounded port Neumann series on the same 89-node, 228-member lattice tower. Each query includes three unit-load responses, relative connection rotations, stress recovery and all 131,328 registered material points. The source tower geometry, sections, spectra and rigid-model properties are supplied in `inputs`.

Run in MATLAB R2024b with base MATLAB functions. No additional toolbox is required.

```matlab
addpath('tower_solver_benchmark')
run_tower_solver_benchmark('', 'validation')
run_tower_solver_benchmark('', 'timing')
plot_tower_solver_benchmark
```

The optional first argument selects a separate result directory. Timing uses one complete warm-up per method and five batches with rotated method order. Execute timing while no other intensive calculation is running. Results include per-query component costs and exact-versus-approximate target comparisons. The bounded method terminates when its upper-minus-lower target gap is at most 0.002 times its positive lower bound.

Seventeen deterministic connection states comprise five uniform states and six height and six east-west patterns. The range-only kernel is evaluated at load multipliers 0.8, 1.0 and 1.2 and orders zero through six. The inherited mean-sensitive kernel is checked at unit load for the uniform soft, lower-soft/upper-stiff and east-soft/west-stiff states at orders zero, three and six. These are related computational cases from one structural model.

The figure routine saves the native MATLAB figure and vector PDF, SVG and EMF. EMF export requires MATLAB on Windows. Units are millimetres, newtons, radians and MPa. The prescribed spring parameter is dimensionless and scales each selected beam-end rotational stiffness. See the manuscript for the connection domain and fatigue definitions.
