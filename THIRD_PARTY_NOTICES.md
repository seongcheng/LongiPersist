# Third-party sources and notices

Project licensing does not replace the terms of the materials listed below.

## MultiNicheNet and NicheNet software

The workflow in `tools/multinichenet_public.R` uses:

- MultiNicheNet (`multinichenetr` 2.0.1), by Robin Browaeys, commit `d5f95b5c913b9d91f3465167800fa825590ee283`. The package declares `GPL-3 + file LICENSE`: [package metadata](https://github.com/saeyslab/multinichenetr/blob/d5f95b5c913b9d91f3465167800fa825590ee283/DESCRIPTION), [license](https://github.com/saeyslab/multinichenetr/blob/d5f95b5c913b9d91f3465167800fa825590ee283/LICENSE).
- NicheNet (`nichenetr` 2.2.0), by Robin Browaeys and Chananchida Sang-aram, commit `f9906f3a51ddc09405a04ece9de375688e03facb`. The package declares `GPL-3`: [package metadata](https://github.com/saeyslab/nichenetr/blob/f9906f3a51ddc09405a04ece9de375688e03facb/DESCRIPTION).

The workflow directly calls package functions and checks selected native conditions and outputs. The packages are restored into an external R library using `environment/renv.lock`. Relevant upstream workflow documentation includes the [paired-analysis tutorial](https://github.com/saeyslab/multinichenetr/blob/d5f95b5c913b9d91f3465167800fa825590ee283/vignettes/paired_analysis_SCC.Rmd). Upstream authorship and license terms remain applicable; the packages are not represented as project-authored software.

## PROGENy

PROGENy 1.17.3 is used at commit `cad6be0514c3248b9465e48f1cfd2f6a4c3dfb6f`. Its Apache-2.0 license and author information are retained in `resources/progeny/progeny_LICENSE.txt` and `resources/progeny/progeny_DESCRIPTION.txt`. The 100 TNFa weights, including the constants embedded in `src/program/program_data.py`, retain this source attribution. Selection and numeric representation are described in `resources/progeny/EXTRACTION_PROVENANCE.md`. This notice does not relicense the upstream material.

## Stan and other dependencies

The model headers identify their generator, stanc v2.39.0. CmdStan/Stan and the Python and R dependencies are installed separately and retain their own licenses. Model source, compiler provenance and version information are retained. The environment lock and requirements files specify dependencies; they are not a grant of ownership over dependency code.

## Public data and clinical sources

Processed expression counts and cell annotations originate from [GEO GSE222556](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222556), within [GSE222557](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222557). GEO states that NCBI places no restrictions on use/distribution while preserving possible submitter rights; the project does not assign its own license to these upstream files. See the [GEO disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html).

The NicheNet prior objects are by Robin Browaeys: [NicheNet-v2 networks and ligand-target matrices](https://doi.org/10.5281/zenodo.7074291) (2022) and [NicheNet-v2 ligand-receptor networks](https://doi.org/10.5281/zenodo.10229222) (2023). Both records specify [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The two RDS objects in the companion data package are unchanged. Download locations and expected hashes are recorded in `config/MNN_external_resources.json`.

Clinical fields derive from Supplementary Table S1 (`mmc1.xlsx`) of Luo Y, Xia Y, Liu D, et al., *Cell* 187, 4905–4925 (2024), [doi:10.1016/j.cell.2024.06.013](https://doi.org/10.1016/j.cell.2024.06.013), published under CC BY 4.0. `LongiPersist_data/resources/clinical/table_s1_cells.json` retains source cell text, column letters and worksheet row numbers, omitting workbook application metadata. The original workbook hash is recorded in `resources/clinical/SOURCE.json` in the data package.

The clinical CSV reorganizes selected fields and adds source-row references, analysis grouping and weights, baseline/post-treatment linkage, lesion/endpoint annotations and a derived CA125 change field. Sample mapping tables combine GEO identifiers, Table S1 fields, public annotation counts and project validation fields. Detailed field provenance is in the data package's `SOURCE_PROVENANCE.md`. These transformations do not establish lesion identity or equate CA125 response with local lesion clearance.
