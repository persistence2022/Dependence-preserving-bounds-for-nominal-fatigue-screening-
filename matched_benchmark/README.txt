Matched enclosure comparison

The derivative certificate has a separate self-contained numerical check.
python verify_derivative_certificate.py --out C:/study_runs/derivative_certificate_checks.json
It checks 48 small-matrix cases, 4848 derivative samples, twelve scalar endpoint identities and repeated-eigenspace rotation invariance.

Run from this directory using Python 3.12 and NumPy 2.3.5.
python run_matched_benchmark.py --mode smoke --output C:/study_runs/matched_smoke
python run_matched_benchmark.py --mode formal --output C:/study_runs/matched_formal

For MATLAB R2024b, add this directory to the path and execute
run_matched_benchmark('smoke','C:/study_runs/matched_matlab_smoke')
run_matched_benchmark('formal','C:/study_runs/matched_matlab_formal')

The output directory must not already exist. Python uses the supplied tower_core.py and tower_family.py. MATLAB contains an independently implemented beam assembly, force recovery, kernel and comparison procedures. Both use the same seven input files. Construction and common point pruning are reported separately from method timings. The formal mode evaluates both kernels, three load multipliers, seven segment budgets and four methods. Each method receives an untimed complete evaluation followed by three timed repetitions with cyclic method order. Method time includes its coefficient bounds, derivative certification and fatigue propagation.

The endpoint_estimate method forms coefficient hulls from parameter endpoints. Its reported decision is an estimate, and BoundStatus identifies that distinction. The other three methods use analytic enclosures in real arithmetic and numerical coverage checks in double precision. The taylor_certified method uses a second derivative remainder and its derivative-sign test. The derivative_endpoint_certified method bounds the derivative using ordered squared resolvents, substitutes endpoints when its sign is certified, and uses the Taylor enclosure otherwise. The hybrid method intersects the resolvent and Taylor enclosures with the original derivative-sign test.

comparison.csv contains bounds, target and coefficient checks, monotonicity certification fractions, decisions and timing summaries. timing_repeats.csv retains each timed observation. attained_reference.csv contains the reference values at 144 parameters. retained_points.csv identifies the shared 1072 material points, and full_grid_checks.csv compares their target with the complete 131328-point grid at three parameters per scenario. summary.json records the actual environment, input identity and preparation costs. Endpoint and interior coefficient checks are performed outside the timed intervals.

The comparison follows the source tower, kernels and parameter domain in the article. It adapts endpoint selection motivated by the sensitivity methods discussed by Genovese and Sofi, Advances in Engineering Software 192 (2024), 103629, DOI 10.1016/j.advengsoft.2024.103629. Complete definitions and the derivative-enclosure proof are supplied in Supplementary Section S9.7.
