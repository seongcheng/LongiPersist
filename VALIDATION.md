# Validation scope

The environment originally used for numerical validation is recorded in `environment/validated.json`. Native compilation was validated on macOS arm64; the source uses macOS CommonCrypto. Other operating systems have not been validated.

A subsequent check on macOS 27.2 reproduced 421 of 480 reference hashes exactly. Of the 59 differing records, 55 were compared with recovered historical numerical values. The other four records refer to one historical covariance matrix whose numerical values were not recovered. The strict hash-based regression remains unresolved; the reference values and thresholds have not been changed to make that check pass.

Recomputed summaries for the 400 C1/Z0 evaluations agreed with the stored summaries. This does not establish that all 400 parameter-chain fits have been rerun. The distributed simulation package contains inputs, truths, seeds and recorded summaries; it does not contain the full set of 400 fitted chains.

Recorded scientific exceptions remain explicit: undefined baseline targets C.8/M.8, incomplete short-T1 results, and failed or unstarted endpoint/oracle comparisons. Successful compilation, a short chain, an interface test or a recomputed summary is not a convergence or coverage guarantee.

Use `RUN_GUIDE.md` and `ANALYSIS_MAP.md` to distinguish fitting, summary reconstruction, diagnostics, PPC and figure generation. Reconstructing new results may require externally obtained inputs or additional fitting outputs described by the relevant command.
