# pmbb-assoc (working name)

ExWAS and rare-variant burden (SAIGE) on PMBB, for any phenotype defined in
[`assets/phenotypes.yaml`](assets/phenotypes.yaml). Design and decisions:
[`ARCHITECTURE.md`](ARCHITECTURE.md).

**Status: skeleton.** Only input checking runs. Blocks B1–B6 are not built yet.

## Run

```bash
module load nextflow/26.04.6

# synthetic data, local, seconds
nextflow run nextflow/ -profile test

# PMBB on the LPC -- from a login node, inside tmux
nextflow run nextflow/ -profile lpc,pmbb_v4 --runs nextflow/assets/runs/pmbb_hl.csv --outdir <dir>
```

## Inputs

| | what | where |
|---|---|---|
| phenotype catalog | what each phenotype is | `assets/phenotypes.yaml` (`--phenotypes` to override) |
| run sheet | what to run on which phenotype | `assets/runs/*.csv` (`--runs`) |

Run sheet columns: `unit, phenotype, sample_filter, ancestries, arms, mask_schemes`.
Lists are `;`-separated. The fixed values are:

- ancestries: `combined`, `EUR` and `AFR` (all three when empty)
- arms: `exwas`, `burden`
- mask schemes: `custom`, `brava` and `brava_am` (all three when empty and burden is on)

The `syn` synonymous control is added to every burden unit automatically.

## Layout

```
main.nf                 entry point
nextflow.config         params, profiles
conf/                   base (resources), lpc (LSF), pmbb_v4 (release paths), test
assets/                 phenotype catalog, run sheets
modules/local/          one process per file
bin/                    the Python each process calls
tests/                  make_test_data.py and the synthetic data it writes
```

## Tests

`tests/make_test_data.py` writes ~120 synthetic people, each following a hand-written
scenario with its expected status per phenotype (`tests/data/expected_cohorts.tsv`).
The expectations are written by hand on purpose. If they were computed by the code under
test, they would test nothing. Rerunning it rewrites the same bytes.
