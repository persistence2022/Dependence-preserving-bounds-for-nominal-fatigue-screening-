Dependence-preserving bounds for nominal fatigue screening under uncertain stress transfer

Detailed software operation, input-file layouts and output interpretation are provided in Software_and_Data_Guide.md.
COMPUTATION
MATLAB R2024b or later with the standard JVM and a valid license is required for the MATLAB implementation. Python 3.12 with the packages in requirements.txt provides a separate implementation. Install the Python dependencies using python -m pip install -r requirements.txt.

From MATLAB, add this directory to the path and execute the required mode.
run_article('verify','all','C:/study_runs/matlab_verify')
run_article('smoke','all','C:/study_runs/matlab_smoke')
run_article('formal','all','C:/study_runs/matlab_formal')

Python verification covers the complete distribution. Existing independent numerical scopes can also be selected
python run_article.py --mode verify --scope all --output C:/study_runs/python_verify
python run_article.py --mode smoke --scope mechanical --output C:/study_runs/python_mechanical_smoke
python run_article.py --mode formal --scope matched_benchmark --output C:/study_runs/python_matched_formal

Use an absent output directory for each execution. Verification checks all distributed code and data hashes, including all module dependencies. Smoke runs the scalar module checks, a reduced operator calculation, archived local action balances, reduced assembled-tower calculations and endpoint load cases. MATLAB formal runs the full declared calculations and extension analyses, including quantitative plots. The tower_benchmark smoke scope executes its complete numerical validation without timing. The spatial smoke scope executes assembly, action-reaction, coefficient and kernel checks. Connection mapping reproduces all algebraic mapping and reference checks. Formal tower timing should run without other intensive calculations. The scopes legacy, mechanical, near_threshold and matched_benchmark select the fixed-bin/local analyses, spring-assembled tower study, exploratory load-grid study and matched-method comparison. The MATLAB all scope also executes spatial, tower_benchmark and connection_mapping. The enhancements scope selects these three studies. Python all supports verify, while the four established numerical scopes execute their independent Python implementations. Runtime summaries are generated in the chosen output directory. Python copies numerical results from its calculation tree and removes that tree after successful completion. MATLAB retains its calculation tree and generated results under the selected output directory. MATLAB and Python commands execute their stated implementations separately. The spatial and actual-tower calculations use MATLAB. Their supplied outputs include the full-precision formal results and observed timing data.

INDEPENDENT NUMERICAL CHECKS
python code/independent_checks/check_bounds.py --output C:/study_runs/independent_bounds

This separate calculation checks 120 scalar intervals using 70-digit Decimal arithmetic and all expansion orders for 216 prescribed operators. It also distinguishes a fixed-operator remainder bound from a whole norm-ball uncertainty bound and exercises four forced fallback, domain and overflow cases. It uses the same declared kernel and retained operator matrices with independent arithmetic and direct solves.

python matched_benchmark/verify_derivative_certificate.py --out C:/study_runs/derivative_certificate_checks.json

This independent check evaluates 48 small-matrix cases and 4848 derivative samples, twelve scalar endpoint identities and invariance under rotations within a repeated eigenspace.

QUANTITATIVE FIGURES
python figure_sources/reproduce_figures.py --output C:/study_runs/figures

This command generates the fifteen quantitative main and supplementary figures from the supplied plotting programs and data. Windows Times New Roman fonts are required at C:/Windows/Fonts. The editable Figure 1 PowerPoint master and its equation sources are supplied with the separate figure files. Original vector figures and native illustration sources are not duplicated in this numerical package.

DATA
data/original_records contains the two original spreadsheet files. data/archived_ctj contains original numerical endpoint evidence, coordinate states and their source records. data/prescribed_operators contains the retained numerical matrices used by the MATLAB operator calculations. config supplies numerical parameters, spectra and operator inputs. Source extraction programs are retained because the archived CTJ source index identifies them as dependencies of the extracted records. No finite-element solver installation is required to recompute the reported endpoint algebra from these extracts.

The provenance/runtime_manifest.csv maps inputs and code into the temporary calculation tree and specifies their SHA-256 values. The provenance/distribution_manifest.csv additionally covers the complete supplied package, and each additional module has its own package_manifest.csv. The calculation tree is generated under the selected output directory. This mapping preserves the relative input paths expected by the scientific modules. The inputs remain unchanged during execution.

mechanical_study/inputs contains the tower nodes, members, spectra, baseline displacements, baseline forces and model parameters. protocol_single.json and protocol_family.json define the single-connection and 56-connection analyses. near_threshold_study contains the exploratory 41-load calculation and its necessary endpoint baseline. Numerical plotting tables are retained separately in figure_sources and figure_analysis_inputs because they define the published curves and the reported timing measurements. Recomputed timings depend on the execution environment. The original three-repeat timing observations for the matched-method comparison are in data/timing/matched_python_timing.csv and matched_matlab_timing.csv. matched_timing_conditions.json records their execution conditions and source identity. These observations support the method-cost comparisons in Supplementary Table S9 and are distinct from reproducible deterministic model outputs.

Moment units are N mm, stress units are MPa, and structural dimensions are mm. The nominal fatigue index, common stiffness parameter and load multiplier are dimensionless. The article and Supplementary Information define the kernels, point/direction grids, parameter sets and numerical acceptance conditions.

SOURCE INFORMATION
The source tower and fatigue methods are described by Xiong et al., Engineering Structures 302 (2024), 117314, DOI 10.1016/j.engstruct.2023.117314, and Xiong et al., Journal of Constructional Steel Research 214 (2024), 108492, DOI 10.1016/j.jcsr.2024.108492. The connection geometry and source-to-tower mapping are documented in Xiong, Fatigue Assessment and Optimization Design Methods for Ultra-High Upright Lattice Wind Turbine Towers, Sichuan University, 2025, and in the Supplementary Information. Dongfang Electric Wind Power Co., Ltd. and Goldwind Science & Technology Co., Ltd. provided data for the source study.

SHARING
Code and data are available at https://github.com/persistence2022/Dependence-preserving-bounds-for-nominal-fatigue-screening- and accompany the submission. Dependency licenses and notices are supplied in third_party_licenses and THIRD_PARTY_NOTICES.txt. Commercial software binaries are not distributed.

ADDITIONAL MODULES
spatial_study reuses mechanical_study/inputs and evaluates two prescribed connection partitions. Its six CSV outputs and port-group coordinates define the spatial response, enclosures and redistribution panels. tower_solver_benchmark compares the exact assembled and reduced solvers with the bounded port series on the same complete material-point grid. connection_mapping reproduces the work-conjugate two-sided CTJ operator and the unloaded CHS reference calculation. Their README files describe direct entry points and output files.

The supplied original spreadsheet bytes are preserved. Derived model inputs, algebraic connection records, computed target tables and timing observations are organized separately from data/original_records. Software versions in dependency requirements identify the actual numerical environment.
