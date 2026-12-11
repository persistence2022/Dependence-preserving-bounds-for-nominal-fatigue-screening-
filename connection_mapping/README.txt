Connection mapping and CHS reference calculations

Run run_connection_mapping(output_directory) in MATLAB R2024b. The entry reads the six-component matrices and recorded beam-compliance data, computes the relative-increment operator and scalar boundary comparisons, checks work-conjugate identities and compares against the supplied independent Python results. It writes quantitative data and editable figures in the selected directory.

The independent Python calculation uses NumPy and runs as
python connection_mapping/code/analyze_connection.py --output path/to/new_results

The CTJ inputs are finite-increment numerical records for a fixed central-plate root and tightening state. Coordinates are q = [u/200, logarithmic rotation] and scaled physical actions are Q = [200 force, moment], with lengths in mm and forces in N. The six-component operator retains its specified port constraints and coupling terms.

The stub reference is an unloaded linear elastic B31 PIPE-section model. Optional Abaqus reproduction runs all three meshes and extracts six tip-action responses
python connection_mapping/code/reproduce_stub.py --abaqus path/to/abaqus --output path/to/new_stub_results

Recorded reference results were produced with Abaqus/Standard 2025. A local commercial Abaqus installation is required for this optional solve. The algebraic mapping runs directly from the supplied compliance data.

The unloaded stub compliance defines the reference de-embedding. The prestressed CTJ operator retains its contact and tightening state. A replacement mapping uses consistent reference coordinates, geometric terms and replacement length.

MATLAB exports native FIG and vector PDF, SVG and EMF. All quantitative source data and plotting instructions are included. EMF export requires Windows.
