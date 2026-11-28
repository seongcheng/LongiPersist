# LongiPersist

LongiPersist estimates patient-level changes in ligand, receptor and downstream-program expression coordinates using a baseline cut model and conditional post-treatment inference.

## Contents

- `src/`: Stan models, two baseline sampling kernels, scientific calculations and English figure generation.
- `tools/`: executable preparation, fitting, checking and export commands.
- `config/`: fixed scientific settings, seeds and validation cases.
- `environment/`: recorded R environment and tested software versions.
- `resources/progeny/`: public PROGENy attribution, license and weight-extraction rule.
- `PUBLIC_MANIFEST.json`: hashes of the distributed code files.

The independent `LongiPersist_data/` directory belongs beside this repository. It contains the 67 specimen summaries, cohort annotations, frozen model inputs, selected baseline states, recorded draws and source tables. Set `LONGIPERSIST_DATA_DIR` to use another location. Missing data produces an error; there is no fallback location.

See [RUN_GUIDE.md](RUN_GUIDE.md) for commands and [ANALYSIS_MAP.md](ANALYSIS_MAP.md) for the analysis-to-output map. Verify distributions with `python tools/verify_release.py`; use `--code-only` before obtaining the data.

## Environments

Numerical validation used Python 3.12.14 and NumPy 2.3.5. Create a Python 3.12 environment and install `requirements.txt`. English figure comparisons used a separate Python 3.14.5 environment with `requirements-figures.txt`. The optional Excel audit uses `requirements-metadata.txt`. Exact tested versions are in `environment/validated.json`.

The native programs were compiled on macOS with Apple Clang and CmdStan 2.39.0. The source uses macOS CommonCrypto. Other operating systems have not been validated. Restore the R packages with `renv::restore(lockfile="environment/renv.lock")` in a separate R project/library and pass its library directory to the MultiNicheNet launcher.

## Scientific scope

The baseline has 16 patients and 19 units; five pairs enter the conditional analysis. The main result gives equal weights to 16 selected baseline states. The T1 long analysis has a separate set of state inputs: similarly named `omega_N.json` files are not interchangeable.

Keep the recorded undefined baseline targets C.8/M.8, incomplete short T1 results, and failed or unstarted oracle comparisons. Successful execution or a short-chain interface check does not establish convergence, calibrated coverage or complete cut accuracy. Recomputed score summaries do not silently convert archived diagnostic failures to passes.

Processed count matrices and cell annotations originate from GEO GSE222556, within GSE222557. Ten specimens used by MultiNicheNet are included in the local data distribution; regenerating all 67 count summaries requires obtaining the remaining GEO files. NicheNet prior downloads and original checksums are in `config/MNN_external_resources.json`; `tools/fetch_resources.py` checks them. PROGENy 1.17.3 weight values and public attribution are retained.

## Repository and licensing

Project repository: https://github.com/seongcheng/LongiPersist.

The companion data package is documented in its own `LongiPersist_data/README.md`. A data DOI and an archived code-release DOI have not yet been assigned; archive links will be added when the corresponding versions are deposited. The repository address alone is not a version-specific archive identifier.

Original LongiPersist software is licensed under the GNU General Public License, version 3 only (**GPL-3.0-only**); see [LICENSE](LICENSE). This grant specifies version 3 only, not a later version.

Project-authored documentation is licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). Attribute LongiPersist, link to this repository and the license, and indicate changes. The independent data package states the scope of its CC BY 4.0 grant in its README and LICENSE.

Third-party software, data, license texts and notices retain their own terms; see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). The project grants only rights it is entitled to license.

GitHub distribution consists of this code directory. The separate data archive retains all 33 bundled upstream resources and all 67 derived specimen summaries.

See [VALIDATION.md](VALIDATION.md) for the numerical checks, unresolved strict regression and scientific exceptions.
