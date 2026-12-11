# Software and data guide

Dependence-preserving bounds for nominal fatigue screening under uncertain stress transfer

## Requirements

The MATLAB implementation targets MATLAB R2024b with base MATLAB functions, the standard JVM and a valid MATLAB license. The recorded MATLAB environment is R2024b, version 24.2.0.2712019, PCWIN64. The JVM is used to calculate SHA-256 file identities. Additional MATLAB toolboxes are not required for the supplied numerical modules.

The independent Python implementation uses Python 3.12. The recorded numerical environment is Python 3.12.14, NumPy 2.3.5 and OpenBLAS 0.3.30 on Windows 11 build 26200. Install the dependencies listed in `requirements.txt` in the Python environment used for the calculations.

```text
python -m pip install -r requirements.txt
```

The plotting environment also requires ReportLab, pypdf, pypdfium2 and Pillow at the versions specified in `requirements.txt`. Quantitative Python figure generation uses the Windows Times New Roman fonts in `C:/Windows/Fonts`. MATLAB EMF export requires Windows. Editable PowerPoint illustration masters and their equation sources accompany the separate figure files.

Abaqus/Standard 2025 generated the recorded unloaded short-beam reference. An installed and licensed Abaqus solver is required only to solve those reference input decks again. The connection algebra reads the supplied reference compliance data and does not require a new Abaqus solve. Commercial software binaries are not included. Dependency notices are in `THIRD_PARTY_NOTICES.txt` and `third_party_licenses`.

## Working directory and output safety

Use the directory containing `run_article.m`, `run_article.py` and this guide as the working directory. Preserve its subdirectories and file names. Run the integrity check before numerical calculations.

Choose a new output directory for every execution. The unified entries reject an existing destination so that delivered results and earlier calculations remain intact. The example destinations below are relative to the working directory. Change the destination name when repeating a command. Source inputs are read without modification.

The entries construct the relative input paths required by the supplied modules. Python copies numerical outputs to the selected destination and removes its temporary calculation tree after successful execution. MATLAB retains the calculation tree and generated outputs beneath the selected destination. An `article_run_summary.json` file records the selected mode, scope, environment and completion status. Logs and numerical results remain with that execution.

## Unified MATLAB workflow

Open MATLAB in this directory and execute the commands in order, inspecting each completed output before the next stage.

```matlab
addpath(pwd)
run_article('verify','all','runs/matlab_verify')
run_article('smoke','all','runs/matlab_smoke')
run_article('formal','all','runs/matlab_formal')
```

`verify` checks distributed input and source identities without running a new numerical analysis. `smoke` runs the module checks and reduced calculations. For the tower solver benchmark, the smoke scope executes its numerical validation without timing. The spatial smoke scope checks assembly, action balance, coefficient recovery and the fatigue kernel. Connection mapping evaluates its algebraic and reference checks. `formal` runs the complete declared calculations and associated quantitative plots. The `modules` mode is also available for module-level execution.

Use a study scope in place of `all` to run only the required calculation. All scopes use the same calling convention and require a new destination.

| Scope | Analysis |
|---|---|
| `legacy` | Fixed-bin fatigue, archived transfer coefficients, local endpoint balances, strength scenarios and domain checks |
| `mechanical` | Single-connection and common 56-connection assembled-tower analyses |
| `near_threshold` | Exploratory 41-load grid and whole-stiffness-interval decisions |
| `matched_benchmark` | Matched endpoint, Taylor, derivative and combined enclosure comparisons |
| `spatial` | Height and east–west stiffness partitions and two-parameter enclosures |
| `tower_benchmark` | Actual-tower direct and bounded solver comparisons |
| `connection_mapping` | Work-conjugate CTJ mapping and unloaded short-beam comparisons |
| `enhancements` | The `spatial`, `tower_benchmark` and `connection_mapping` scopes together |
| `all` | All supplied MATLAB studies |

For example, the following commands separate spatial analysis from tower validation and timing.

```matlab
run_article('formal','spatial','runs/spatial_formal')
run_article('smoke','tower_benchmark','runs/tower_validation')
run_article('formal','tower_benchmark','runs/tower_formal')
```

## Independent Python workflow

The Python entry verifies the complete distribution. Its numerical scopes are `legacy`, `mechanical`, `near_threshold` and `matched_benchmark`.

```text
python -B run_article.py --mode verify --scope all --output runs/python_verify
python -B run_article.py --mode smoke --scope mechanical --output runs/python_mechanical_smoke
python -B run_article.py --mode formal --scope mechanical --output runs/python_mechanical_formal
python -B run_article.py --mode formal --scope near_threshold --output runs/python_near_threshold
python -B run_article.py --mode formal --scope matched_benchmark --output runs/python_matched
```

The unified Python entry does not execute MATLAB. Its `all`, `enhancements`, `spatial`, `tower_benchmark` and `connection_mapping` scopes support integrity verification only. Use the MATLAB entry for the corresponding full numerical studies. The connection package additionally supplies the independent algebraic Python command below.

```text
python -B connection_mapping/code/analyze_connection.py --output runs/connection_python
```

The independent scalar, operator and derivative checks have separate entries.

```text
python -B code/independent_checks/check_bounds.py --output runs/independent_bounds
python -B matched_benchmark/verify_derivative_certificate.py --out runs/derivative_certificate_checks.json
```

The first command checks 120 scalar intervals using 70-digit decimal arithmetic, all expansion orders for the 216 prescribed-operator scenarios, the fixed-operator versus whole-family distinction, and four fallback, domain or overflow cases. Its random seed is 20261014011. The derivative check evaluates 48 small-matrix cases, 4,848 derivative samples, twelve endpoint identities and invariance under rotations within a repeated eigenspace. These checks complement the MATLAB–Python comparisons recorded in the article.

## Input organization and interpretation

| Location | Contents and use |
|---|---|
| `data/original_records` | Preserved original spreadsheet bytes |
| `data/archived_ctj` | Original endpoint evidence, coordinate states, matched references and source records |
| `data/prescribed_operators` | Retained numerical matrices for the controlled operator comparisons |
| `config` | Extracted spectra, numerical parameters and operator configuration inputs |
| `mechanical_study/inputs` | Tower nodes, members, spectra, model parameters, baseline displacements and baseline forces |
| `mechanical_study/protocol_single.json` | Single-connection calculation conditions |
| `mechanical_study/protocol_family.json` | Common 56-connection family conditions |
| `near_threshold_study` | Load-grid protocol, required baseline enclosures and calculation entries |
| `matched_benchmark/inputs` | Shared structural and spectral inputs for the matched-method comparison |
| `spatial_study/results` | Retained full-precision spatial response and enclosure tables |
| `tower_solver_benchmark` | Solver inputs, retained accuracy and timing outputs, and plotting entry |
| `connection_mapping` | Six-component connection records, short-beam reference data, input decks and analysis entries |
| `figure_sources` and `figure_analysis_inputs` | Programs and data defining published quantitative curves |

The two original workbooks are `0338_Markov_matrices.xlsx` and `0339_Tubular.xlsx`. The runtime mapping restores their module-specific names and locations when the calculation tree is assembled. Source extraction programs are retained because the extracted scientific records depend on them. The numerical prefixes in distributed file names identify these source records and their manifest entries.

In the Markov workbook, the `My` and `Mz` sheets each use cells `A3:A130` for 128 mean moments, `B2:DY2` for 128 full ranges and `B3:DY130` for the 128 by 128 count matrix. The reader resolves the named sheets through workbook relationships. All 16,640 required cells on a sheet must contain finite numerical values. Formulas, spreadsheet errors, strings and missing cells are rejected. Ranges and counts must be nonnegative. Fractional cycle weights are retained without normalization or rounding. The recorded full range is the peak-to-valley difference.

Moment means and ranges in the source workbook are in kN m. The calculation multiplies them by 10^6 to obtain N mm. Structural lengths are in mm, stresses in MPa and rotations in radians. The nominal fatigue index, normalized connection stiffness and load multiplier are dimensionless. The article defines the mathematical variables, fatigue resistance, angular grids and analysis conditions.

The four archived release labels are `D17_section_legacy`, `D17_section_plate_all_conditional`, `D17_section_plate_to_leg` and `D17_section_rigid`. Each contains the same 228 members. Join member dimensions and classes to transfer records using the combination of `CaseID` and `ElementID`, rather than row position. Four spectrum constructions per member give 3,648 member–spectrum records. Related release, spectrum and load cases retain their common source identity.

The CTJ records identify each endpoint, its matched reference, parent preload state and source. The A24 and A20MATCH families have different mesh and assembly bolt states. Amplitude variants reuse their parent assembly. These identifiers must be preserved when selecting endpoint pairs or interpreting the local action balances.

## File integrity and generated matrices

`provenance/runtime_manifest.csv` contains the distributed path, runtime path, scientific role, byte count and SHA-256 value for the inputs and source modules used to construct a calculation tree. `provenance/distribution_manifest.csv` covers the distributed files. Module-specific `package_manifest.csv` files, and the near-threshold `file_manifest.json`, identify their local dependencies. Do not rename or edit files covered by these manifests when reproducing the delivered calculation.

The controlled operator families use seeds 20261013 and 2026101303. Their generation programs retain the random-number call order. The retained CSV matrices enable direct comparison without differences from QR sign choices or numerical-library implementations. Read these full-precision matrices for the reported cross-language comparisons. The article and Supplementary Information give the scientific generation rules and comparison tolerances.

Verification reports an error if a required file is absent or its content differs from its manifest. Inspect the reported relative path and use the intact supplied input. Keep exploratory changes in a separate working copy with explicitly revised scientific configurations.

## Output tables and figures

The numerical tables retain full calculation precision. Display rounding belongs to the manuscript and captions. Reported lower and upper values are enclosures under the stated numerical conditions; attained values are evaluated samples. Decision columns distinguish all-parameter pass, all-parameter fail and unresolved cases. They do not represent experimental frequencies or independent population samples.

The near-threshold calculation writes `load_grid_results.csv` for all 41 load multipliers. The matched-method calculation writes `comparison.csv`, `timing_repeats.csv`, `attained_reference.csv`, `retained_points.csv`, `full_grid_checks.csv` and `summary.json`. Its `BoundStatus` field distinguishes the endpoint estimate from analytic enclosure methods. The spatial calculation writes `surfaces.csv`, `enclosures.csv`, `formal_summary.csv`, `common_path.csv`, `member_targets.csv` and `mechanism_states.csv`. Module README files describe their direct entries and remaining output fields.

The supplied Python figure entry generates fifteen quantitative figures from the fixed plotting inputs.

```text
python -B figure_sources/reproduce_figures.py --output runs/quantitative_figures
```

The formal MATLAB spatial and tower-benchmark scopes generate their associated quantitative figures. Their plotting entries retain editable MATLAB FIG files and export vector PDF, SVG and EMF. Figure 1 and the graphical abstract use separate editable PowerPoint masters and native equation sources supplied with the figure files. Figures embedded in the article can therefore be traced to their numerical data or illustration sources.

## Timing experiments

Run formal timing while no other intensive calculation is active. Keep the recorded method order, warm-up, repetition count and common-preparation accounting. Structural solves, recovery, fatigue evaluation and bound propagation must be compared under the same inputs and output requirements. Recomputed wall-clock measurements depend on the processor, numerical libraries and system activity.

The controlled-operator experiment uses one warm-up and five timed calls per case and method. Structural-query batches contain 17 states and are repeated five times after an untimed batch. The matched-method experiment uses one untimed full evaluation and three timed repeats with cyclic method order. Its Python timings set numerical-library thread counts to one. The tower complete-query timing uses MATLAB R2024b on an Intel Core i9-14900KF system and five rotated batches. The scientific timing definitions and observations are retained in the article and Supplementary Information.

The original matched-method timing observations are in `data/timing/matched_python_timing.csv` and `data/timing/matched_matlab_timing.csv`, with conditions in `matched_timing_conditions.json`. They support the published cost comparison and are separate from deterministic model outputs. `mechanical_study/run_mechanical_benchmark.m` provides the structural-query timing calculation. The tower benchmark module also permits validation and timing to be run separately, as described in its README.

## Optional short-beam finite-element calculation

The delivered reference data allow the algebraic CTJ calculation to run directly. To solve the three unloaded B31 short-beam meshes and extract all six tip-action responses again, use the installed Abaqus command with the supplied script.

```text
python -B connection_mapping/code/reproduce_stub.py --abaqus abaqus --output runs/stub_reference
```

Replace `abaqus` with the full executable or launcher path if it is not available on the system path. The input decks retain the 4-, 8- and 16-element meshes used in the reference comparison. Preserve the stated coordinates, action units and reference-length transport when comparing regenerated compliances.

## Sources and sharing

The source tower and fatigue methods are described by Xiong et al., Engineering Structures 302 (2024), 117314, DOI 10.1016/j.engstruct.2023.117314, and Xiong et al., Journal of Constructional Steel Research 214 (2024), 108492, DOI 10.1016/j.jcsr.2024.108492. The connection geometry and its source-to-tower mapping are documented in Xiong, Fatigue Assessment and Optimization Design Methods for Ultra-High Upright Lattice Wind Turbine Towers, Sichuan University, 2025. Dongfang Electric Wind Power Co., Ltd. and Goldwind Science & Technology Co., Ltd. supplied data for the source study.

The code and data accompany the submission and are publicly available at https://github.com/persistence2022/Dependence-preserving-bounds-for-nominal-fatigue-screening-. The original records, derived computational inputs and generated numerical outputs are organized separately. The article presents the core scientific method and findings. Supplementary Information contains detailed derivations and extended scientific evidence. This guide and the module README files contain the software-operation and data-use instructions.

## Parameter labels in stored tables

The common spring-stiffness parameter denoted by xi in the article is stored under the column name `Theta` in the common-parameter mechanical-study CSV tables. It is dimensionless and differs from the loading-direction angle. Use the article definitions when interpreting stored column names.
