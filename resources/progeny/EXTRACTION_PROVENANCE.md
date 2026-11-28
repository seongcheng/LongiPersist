# PROGENy weight extraction

The weights come from the official PROGENy model table, version 1.17.3, repository https://github.com/saezlab/progeny at commit `cad6be0514c3248b9465e48f1cfd2f6a4c3dfb6f`. The original Apache-2.0 license and package author information are retained.

`model_human_full.rda` contains the `model_human_full` object with 274,143 rows and fields `gene`, `pathway`, `weight`, `p.value`. The TNFa subset has 22,479 rows. These are gene/pathway model weights, not expression samples.

Original resource: 4,338,248 bytes; SHA-256 `3094f1fa1bb5395c1074280402c0e30ef47ba9ec36f4829ca3e539d019255ee5`; Git blob SHA-1 `d2dae97a0698a97bb1f7244edcfc6462ab389733`.

Selection rule:

1. Select rows whose pathway is exactly `TNFa`.
2. Set the cutoff to the 100th smallest source `p.value`.
3. Retain every row at or below the cutoff, including ties; order by `p.value` and source symbol for display.
4. Here the result has exactly 100 unique symbols and 100 positive weights, with no negative or zero weights. TNF and TNFRSF1A are absent from this footprint set.
5. Preserve original binary64 values. Source hexadecimal representations use R `sprintf("%a", x)` and Python `float.fromhex`; rounded display decimals do not replace them.

The selection corresponds to the official `getModel` grouping and `top_n(top, -p.value)` rule. Selection does not use this cohort's expression, outcomes or fitted results. Exact weights are embedded in `src/program/program_data.py`. Extraction consistency alone does not establish the biological applicability of the footprint.
