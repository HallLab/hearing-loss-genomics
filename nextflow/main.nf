// pmbb-assoc -- ExWAS and rare-variant burden on PMBB for catalog-defined phenotypes.
//
// Six blocks (ARCHITECTURE.md section 2). Built so far: input checking only.
//
//   B1 INGEST      release -> standard tables          (skipped when --standard_tables)
//   B2 COHORT      phenotype catalog -> cases/controls
//   B3 REFERENCE   GRM, PCs, masks -- once per release
//   B4 ASSOCIATION SAIGE step 1, then step 2 per arm
//   B5 AGGREGATE   merge, refusals, ACAT, bars
//   B6 REPORT      figures, enrichment, power

include { CHECK_INPUTS } from './modules/local/check_inputs'

workflow {
    if (!params.runs) {
        error "--runs is required: a run sheet, e.g. assets/runs/pmbb_hl.csv"
    }
    if (!params.standard_tables && !params.release) {
        error "Neither --standard_tables nor --release is set: use -profile pmbb_v4 or -profile test"
    }

    CHECK_INPUTS(
        file(params.phenotypes, checkIfExists: true),
        file(params.runs, checkIfExists: true)
    )

    // One item per analysis unit, defaults already filled in by check_inputs.py.
    units = CHECK_INPUTS.out.units
        .flatMap { f -> new groovy.json.JsonSlurper().parse(f).units }

    units.subscribe { u -> log.info("unit ${u.unit}: ${u.phenotype}, ${u.ancestries.join('/')}, ${u.arms.join('+')}") }
}
