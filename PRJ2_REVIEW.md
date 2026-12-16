# PDAC ABO–TLS manuscript code

This private repository contains a **first review package** for V7 Project2. The code under [p2/](p2/) is a candidate for code review; scientific adoption is not established.

## Scope and status

- V7 fixed project ID: PRJ2 (PDAC Xenium ABO/TLS manuscript).
- The package preserves the original basenames produced in existing Claude Code CLI invocations. The source catalog does not show a registered per-file V7 rule name for these files, so this PR leaves the rule-name field unassigned and does not rename the sources.
- p2/provenance.json records private invocation lookup keys, source/request/response SHA-256 values, Project/Task references, Config expectations, and the run-linkage status. It does not contain conversation text or local filesystem paths.
- The existing board record workflow-p2-cloud concerns P2 driver correction/regression work, but the Claude generation receipts do not carry that Task ID. The association is marked as related, not as a verified origin-task link.
- No patient data, sample identifiers, analysis outputs, credentials, local private paths, or Claude conversation transcript are included.

## Files

- p2/p2_driver.R: one-panel driver.
- p2/p2_expression_summary.R, p2/p2_fixed_score.R, p2/p2_spatial_niche.R: separate module sources.
- p2/Config_P2.R: explicit template with unset inputs and resource values.
- p2/README_P2.md: original generated run contract, preserved as received.

## Verification in this PR

R syntax parsing is the only check performed for this PR. No tests, analysis, data reads, or SHIROKANE jobs were run. The generation receipts record that the code was not executed during those generation calls. The preserved generated p2/README_P2.md contains a statement that four modules were tested separately on synthetic data. Those test artifacts/results were not independently reverified for this PR. It also states that the driver/config integration was not tested. This package does not claim production readiness or scientific adoption.

From the repository root, parse-only check:

```sh
Rscript -e 'for (f in c("p2/p2_driver.R", "p2/p2_expression_summary.R", "p2/p2_fixed_score.R", "p2/p2_spatial_niche.R", "p2/Config_P2.R")) invisible(parse(file=f)); cat("R syntax OK\n")'
```

## Future run outline

The template intentionally has no input paths or checksums. A later, separately approved run should copy it to a private run-specific Config, fill every required field and expected input checksum, confirm resource limits, and use a new output directory for exactly one panel. Set module paths to the reviewed files under p2/. The driver checks required inputs and configured MD5s before it reads RDS files. Use the generated run contract in p2/README_P2.md for the expected outputs; link any future V7 Run ID to its code commit, Config fingerprint, input fingerprints, and output receipt in the private V7 ledger.

Do not place real Config values, input/output files, patient-level identifiers, or transcripts in this repository.
