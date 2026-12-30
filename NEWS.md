# windowaudit 0.1.1

* `audit_window()` checks grouped binomial models for complete and quasi-complete separation and Poisson models for directions of recession. An affected fit returns `NA` for its coefficient. The structural windows and all count denominators are unchanged.
* The check uses a null-space reduction and a linear program via **lpSolve**. The conditional likelihood and split-rank diagnostic are unchanged.
* The companion manuscript reports the original study analysis. See [version comparison](analysis/VALIDATION.md) for the scope of the comparison with 0.1.1.

# windowaudit 0.1.0

* Initial study implementation of paired-window diagnostics, patient summaries, conditional calibration and count splitting.
