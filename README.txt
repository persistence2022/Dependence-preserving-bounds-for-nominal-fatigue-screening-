Dependence-preserving bounds for nominal fatigue screening under uncertain stress transfer

COMPUTATION
MATLAB R2024b or later with the standard JVM and a valid license is required for the MATLAB implementation. Python 3.12 with the packages in requirements.txt provides a separate implementation. Install the Python dependencies using python -m pip install -r requirements.txt.

From MATLAB, add this directory to the path and execute the required mode.
run_article('verify','all','C:/study_runs/matlab_verify')
run_article('smoke','all','C:/study_runs/matlab_smoke')
run_article('formal','all','C:/study_runs/matlab_formal')

The corresponding Python commands are
python run_article.py --mode verify --scope all --output C:/study_runs/python_verify
python run_article.py --mode smoke --scope all --output C:/study_runs/python_smoke
python run_article.py --mode formal --scope all --output C:/study_runs/python_formal

Use an absent output directory for each execution. Verification checks the distributed input hashes. Smoke runs the scalar module checks, a reduced operator calculation, archived local action balances, reduced assembled-tower calculations and endpoint load cases. Formal runs the full declared calculations and extension analyses. The scopes legacy, mechanical, near_threshold and matched_benchmark select the fixed-bin/local analyses, spring-assembled tower study, exploratory load-grid study and matched-method comparison. The all scope executes all four studies. Runtime summaries are generated in the chosen output directory. Python copies numerical results from its calculation tree and removes that tree after successful completion. MATLAB retains its calculation tree and generated results under the selected output directory. MATLAB and Python commands execute their respective implementations separately.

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

The provenance/runtime_manifest.csv maps inputs and code into the temporary calculation tree and specifies their SHA-256 values. The calculation tree is generated under the selected output directory. This mapping preserves the relative input paths expected by the scientific modules. The inputs remain unchanged during execution.

mechanical_study/inputs contains the tower nodes, members, spectra, baseline displacements, baseline forces and model parameters. protocol_single.json and protocol_family.json define the single-connection and 56-connection analyses. near_threshold_study contains the exploratory 41-load calculation and its necessary endpoint baseline. Numerical plotting tables are retained separately in figure_sources and figure_analysis_inputs because they define the published curves and the reported timing measurements. Recomputed timings depend on the execution environment. The original three-repeat timing observations for the matched-method comparison are in data/timing/matched_python_timing.csv and matched_matlab_timing.csv. matched_timing_conditions.json records their execution conditions and source identity. These observations support the method-cost comparisons in Supplementary Table S9 and are distinct from reproducible deterministic model outputs.

Moment units are N mm, stress units are MPa, and structural dimensions are mm. The nominal fatigue index, common stiffness parameter and load multiplier are dimensionless. The article and Supplementary Information define the kernels, point/direction grids, parameter sets and numerical acceptance conditions.

SOURCE INFORMATION
The source tower and fatigue methods are described by Xiong et al., Engineering Structures 302 (2024), 117314, DOI 10.1016/j.engstruct.2023.117314, and Xiong et al., Journal of Constructional Steel Research 214 (2024), 108492, DOI 10.1016/j.jcsr.2024.108492. The connection geometry and source-to-tower mapping are documented in Xiong, Fatigue Assessment and Optimization Design Methods for Ultra-High Upright Lattice Wind Turbine Towers, Sichuan University, 2025, and in the Supplementary Information. Dongfang Electric Wind Power Co., Ltd. and Goldwind Science & Technology Co., Ltd. provided data for the source study.

SHARING
Code and data are available at https://github.com/persistence2022/Dependence-preserving-bounds-for-nominal-fatigue-screening- and accompany the submission. Dependency licenses and notices are supplied in third_party_licenses and THIRD_PARTY_NOTICES.txt. Commercial software binaries are not distributed.
