process REPORT {
    label 'process_low'

    input:
    path template
    path tables, stageAs: 'tables/*'
    val settings

    output:
    path "methylewas_report.html", emit: html
    path "versions.yml"          , emit: versions

    script:
    def json = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(settings))
    """
    cat > settings.json <<'JSON'
    ${json.replace('\n', '\n    ')}
    JSON
    report.R --template ${template} --tables tables --settings settings.json --process ${task.process}
    """
}
