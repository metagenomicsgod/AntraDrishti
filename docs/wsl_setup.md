# WSL2 setup for AntraDrishti

Current diagnostic state on this workstation:

- WSL default version is 2.
- No Linux distribution is installed.
- WSL2 cannot start because virtualization/Virtual Machine Platform is unavailable.
- Administrative system diagnostics are not accessible from the Codex sandbox.

## 1. Check firmware virtualization

Open **Task Manager > Performance > CPU** and confirm that **Virtualization** is
`Enabled`. If it is disabled, enter BIOS/UEFI and enable Intel VT-x/VT-d or AMD
SVM/AMD-V. The exact menu name depends on the computer manufacturer.

## 2. Enable Windows components

Open **Windows PowerShell as Administrator**, change to the pipeline directory,
and run:

```powershell
Set-ExecutionPolicy -Scope Process Bypass
.\windows\enable-wsl2.ps1
```

Restart Windows manually.

## 3. Install Ubuntu

After restart, open **Windows PowerShell as Administrator** again and run:

```powershell
Set-ExecutionPolicy -Scope Process Bypass
.\windows\install-ubuntu-wsl.ps1
```

Open Ubuntu once and create the Linux user account. Confirm that VERSION is 2:

```powershell
wsl.exe --list --verbose
```

The installer automatically retries with `--web-download` if the Microsoft
Store/catalog route is unavailable. If both routes are blocked by an institutional
firewall, install **Ubuntu 24.04 LTS** from Microsoft Store and then repeat the
verification command.

## 4. Verify the pipeline parser

From Ubuntu:

```bash
cd /mnt/c/path/to/AntraDrishti
chmod +x bootstrap-linux.sh
./bootstrap-linux.sh --with-micromamba
source ./activate-linux.sh
nextflow run main.nf -profile test \
  --input tests/smoke/samplesheet.csv \
  --metadata tests/smoke/metadata.csv \
  --outdir smoke_results
```

The `--with-micromamba` option installs the self-contained Micromamba executable
under `~/.local/bin`. The pipeline's `conda` profile selects Nextflow's native
Micromamba integration to create the process environments from `envs/*.yml`.
The activation script sets `NXF_CONDA_CACHEDIR` to a native Ubuntu path so large
environments are not created on the slower `/mnt/c` filesystem.

Alternatively, from the normal Windows account that initialized Ubuntu, run:

```powershell
Set-ExecutionPolicy -Scope Process Bypass
.\windows\run-wsl-smoke.ps1
```

This installs only Java/curl/git/Python system prerequisites, installs Nextflow
under the Linux user account, executes the validation fixture, and preview-compiles
the Generic 16S and Combined 16S Community and Target Panel graphs. Logs are written under
`tests/smoke/wsl-*.log`. Preview compilation uses dummy reference paths and does
not install or execute the large biological databases or analysis environments.
