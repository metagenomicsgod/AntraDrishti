# Run from the same normal Windows user account that initialized Ubuntu.
# Administrator PowerShell is not required, but Ubuntu may request the Linux sudo password.
$ErrorActionPreference = 'Stop'

$projectRoot = Split-Path -Parent (Split-Path -Parent $MyInvocation.MyCommand.Path)
$distros = @(wsl.exe --list --quiet | ForEach-Object { ($_ -replace "`0", '').Trim() } | Where-Object { $_ })
if ($LASTEXITCODE -ne 0 -or $distros.Count -eq 0) {
    throw 'No initialized WSL distribution was found. Open Ubuntu from Start, finish username/password setup, then rerun this script.'
}

$userDistros = @($distros | Where-Object { $_ -notmatch '^docker-desktop(-data)?$' })
if ($userDistros.Count -eq 0) {
    throw "Only Docker Desktop's internal WSL distribution is registered. Open Ubuntu from Start, complete its username/password setup, then rerun this script. Registered: $($distros -join ', ')"
}
$preferred = @($userDistros | Where-Object { $_ -match '^Ubuntu' })
$distro = if ($preferred.Count -gt 0) { $preferred[0] } else { $userDistros[0] }
Write-Host "Using WSL distribution: $distro" -ForegroundColor Cyan
$resolvedProject = (Resolve-Path -LiteralPath $projectRoot).Path
$pathMatch = [regex]::Match($resolvedProject, '^([A-Za-z]):\\(.*)$')
if (-not $pathMatch.Success) {
    throw "Unsupported Windows project path: $resolvedProject"
}
$drive = $pathMatch.Groups[1].Value.ToLower()
$relative = $pathMatch.Groups[2].Value -replace '\\', '/'
$linuxProject = "/mnt/$drive/$relative"
Write-Host "Linux project path: $linuxProject" -ForegroundColor DarkCyan

$linuxCommand = @"
set -euo pipefail
cd '$linuxProject'
sudo apt-get update
sudo DEBIAN_FRONTEND=noninteractive apt-get install -y openjdk-21-jre-headless curl git python3
chmod +x bootstrap-linux.sh
./bootstrap-linux.sh
export PATH="`$HOME/.local/bin:`$PATH"
nextflow -version
nextflow run main.nf -profile test \
  --input tests/smoke/samplesheet.csv \
  --metadata tests/smoke/metadata.csv \
  --outdir smoke_results 2>&1 | tee tests/smoke/wsl-smoke.log
test -s smoke_results/validation/validation_summary.json
python3 - <<'PY'
import json
from pathlib import Path
p = Path('smoke_results/validation/validation_summary.json')
r = json.loads(p.read_text())
assert r['status'] == 'PASS', r
print('WSL_NEXTFLOW_SMOKE=PASS')
PY

preview_root=/tmp/gmp_nextflow_preview
mkdir -p "`$preview_root"
printf 'preview only\n' > "`$preview_root/classifier.qza"
printf 'Sample Name,Species Name,Read Count,Normalized Read Count,Detected\nSMOKE001,Example species,1,1,Detected\n' \
  > "`$preview_root/ion_target.csv"

nextflow run main.nf -preview \
  --input tests/smoke/samplesheet.csv \
  --metadata tests/smoke/metadata.csv \
  --analysis_mode generic_16s --read_type short \
  --silva_classifier "`$preview_root/classifier.qza" \
  --outdir preview_generic 2>&1 | tee tests/smoke/wsl-preview-generic.log

nextflow run main.nf -preview \
  --input tests/smoke/samplesheet.csv \
  --metadata tests/smoke/metadata.csv \
  --analysis_mode combined_16s_target_panel --read_type short \
  --silva_classifier "`$preview_root/classifier.qza" \
  --ion_target_results "`$preview_root/ion_target.csv" \
  --outdir preview_ion 2>&1 | tee tests/smoke/wsl-preview-ion.log

echo WSL_NEXTFLOW_PREVIEWS=PASS
"@

wsl.exe -d $distro -- bash -lc $linuxCommand
if ($LASTEXITCODE -ne 0) {
    throw "WSL smoke test failed with exit code $LASTEXITCODE. See tests\smoke\wsl-smoke.log when present."
}

Write-Host 'WSL Nextflow smoke test passed.' -ForegroundColor Green
Write-Host "Log: $projectRoot\tests\smoke\wsl-smoke.log"
