param(
    [Parameter(ValueFromRemainingArguments = $true)]
    [string[]]$NextflowArgs
)

$projectRoot = Split-Path -Parent $MyInvocation.MyCommand.Path
$workspaceRoot = Split-Path -Parent (Split-Path -Parent $projectRoot)
$java = Join-Path $workspaceRoot '.tools\java21\jdk-21.0.11+10-jre\bin\java.exe'
$nextflow = Join-Path $workspaceRoot '.tools\nextflow-26.04.6-one.jar'

if (-not (Test-Path -LiteralPath $java)) {
    throw "Portable Java was not found: $java"
}
if (-not (Test-Path -LiteralPath $nextflow)) {
    throw "Nextflow was not found: $nextflow"
}

& $java -jar $nextflow @NextflowArgs
exit $LASTEXITCODE
