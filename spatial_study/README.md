# Spatial connection stiffness study

The study evaluates two prescribed stiffness partitions on the same 56 ordinary connection ports in the delivered tower model. The height partition uses four lower and three upper levels. The east–west partition uses the sign of the port x coordinate. The shared stiffness ratio is the diagonal of each two-parameter domain.

## Reproduction

MATLAB R2024b or a compatible later release is required. No additional toolbox is required.

    addpath('path/to/spatial_study')
    run_spatial_study('path/to/mechanical_study/inputs','path/to/new_results_folder')
    plot_spatial_study('path/to/new_results_folder','path/to/mechanical_study/inputs','path/to/new_figures_folder')

The output directory must not already exist. The calculation reconstructs the tower from nodes, members, model parameters and fixed spectra. Source inputs are not modified. The main outputs are surfaces.csv, enclosures.csv, formal_summary.csv, common_path.csv, member_targets.csv and mechanism_states.csv. Their values retain full computational precision. Display rounding is applied only in manuscript text.

run_spatial_study.m contains the structural assembly, force recovery, fatigue evaluation, noncommuting resolvent enclosure, multivariate Taylor intersection and domain-wide screening. The full 131,328-point grid is screened afresh for each setting. Exact values are attained samples, while lower and upper columns are enclosures. Mathematical bounds are implemented using floating-point arithmetic with a stated numerical padding.

plot_spatial_study.m writes an editable MATLAB FIG and PDF, SVG and EMF vector exports. The PNG is a display preview. All quantitative panels derive from the output CSV files. The structure drawing derives from the original node and member tables.

The scientific calculations are implemented in MATLAB. The unified Python entry verifies the supplied file hashes. The existing mechanical_study Python implementation supplies the independent tower assembly and fatigue kernel.
