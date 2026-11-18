// Catalog and run sheet, checked before anything is submitted. bin/check_inputs.py.

process CHECK_INPUTS {
    label 'process_low'
    executor 'local'   // seconds of work; not worth a trip through the queue
    publishDir "${params.outdir}/inputs", mode: 'copy'

    input:
    path phenotypes
    path runs

    output:
    path 'units.json', emit: units
    path phenotypes,   emit: catalog
    path runs,         emit: runs

    script:
    """
    check_inputs.py --phenotypes ${phenotypes} --runs ${runs} --out units.json
    """
}
