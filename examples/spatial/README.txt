PDAC ABO | Spatial analysis examples for peer review

Scope

This package lets reviewers run four R routines on synthetic inputs. It covers
expression summaries, fixed gene-set scoring, nearest-cell distances and the
composition of predefined niches. The data, gene names, group assignments
and labels in the example are artificial. They carry no biological meaning.

The examples demonstrate how the routines handle particular inputs. Their
use in generating individual manuscript figures has not been verified. The
package does not contain patient data, the clinical survival analysis or the
complete code for reproducing the manuscript. It does not perform cell-type
annotation, TLS detection, niche discovery or statistical tests of treatment
effects. The synthetic results provide no evidence for the scientific claims.

1. Install

Open a terminal in the examples/spatial directory containing this file.
Use a writable directory and a recent R 4 installation.
The example was tested on Linux with R 4.5.0, Matrix 1.7-3 and RANN 2.6.2.
In an R console, run the following command if the packages are missing.

    install.packages(c("Matrix", "RANN"), repos = "https://cloud.r-project.org")

The examples require no network connection after the packages are installed.
No access to a private repository or clinical database is needed.

2. Run

From a terminal in the extracted directory, enter

    Rscript --vanilla 01_run_example.R

For a second run, choose a fresh directory name, for example

    Rscript --vanilla 01_run_example.R another_demo

Existing directories are protected against overwriting. The parent directory
must already exist. In a fresh R session with the working directory set to the
extracted folder, source("01_run_example.R") also runs the default example.

3. Check the result

The success message is

    PASS: four components and eight synthetic reference tables agree.

The default run creates demo_output/ and writes tables to demo_output/results/.
The script checks known answers and compares eight CSV files against expected/
with a numeric tolerance of 1e-8. Rows are matched by key. Timing, file paths,
session details and checksums may depend on the local system. Review locally
generated logs before sharing them, as they can include local paths.

4. Inspect the two inputs

example/cells.csv contains nine artificial cells from four fictional donors.
Each cell is identified within a panel, section, donor and core. Coordinates
x and y are in micrometres. G1 and G2 are integer counts. Cell labels T and
B define disjoint sender and receiver sets. An empty niche label represents
an unassigned observation.

example/logcpm.csv is a separate, synthetic patient-by-gene table containing
values on a logCPM scale. These values were chosen for a hand calculation.
They are independent of the cell counts. G3 appears only in the scoring
example. The code does not derive logCPM from the nine example cells.

5. Inspect the analyses and reference outputs

Expression
  code/p2_expression_summary.R calculates counts and positive fractions by
  patient, core and cell type. code/p2_driver.R then averages across observed
  cores with equal weight. For D01, T cells have mean G1 counts of 1 and 6
  in the two cores. The resulting mean is 3.5 and the mean positive fraction
  is 0.75. G_absent is deliberately missing and receives NA values.
  See expression_core_lineage.csv and expression_patient_lineage.csv.

Fixed gene-set score
  code/p2_fixed_score.R standardizes each gene across donors within a panel
  using the sample standard deviation. It averages the three z scores only
  when all three are finite. For D01 the expected score is 0.12909944.
  See score_gene_audit.csv, score_z_values.csv and score_scores.csv.

Nearest-cell distance
  code/p2_spatial_niche.R finds the nearest B-cell centroid to each T-cell
  centroid within the same panel, section, donor and core. For C01 the result
  is 5 micrometres. A closer B cell in a different core is correctly excluded.
  C08 has no eligible receiver and receives NA. D04 has no sender.
  See spatial_nearest_distances.csv and spatial_core_audit.csv.

Niche composition
  code/p2_spatial_niche.R summarizes supplied assignments among eligible
  focal cells. D01 core B has an unassigned fraction of 0.5. D03 has no
  eligible cells and receives NA fractions. See niche_composition.csv.

6. Inspect or adapt the code

02_config_example.R defines paths, labels, units, gene sets and parameters.
01_run_example.R reads the two CSV files, prepares local RDS inputs, records
their MD5 checksums, runs the driver and verifies this specific example.
The driver checks the input files against those checksums before reading.
The demo configuration is sized for the tiny example only. To use different
inputs, copy the configuration and the input-preparation section of the
runner to a new working folder and revise the example-specific assertions.
The four routines are available separately in code/. Keep individual panels
separate and ensure that expression grouping keys identify unique cores.

SHA256SUMS.txt lists the SHA-256 digests for all other supplied files.
