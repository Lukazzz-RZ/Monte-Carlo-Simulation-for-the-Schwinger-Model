# Compatibility wrapper for the portable smoke test.
$ErrorActionPreference = "Stop"
$root = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
& cmake -S $root -B (Join-Path $root "build") -G "Visual Studio 17 2022" -A x64
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
& cmake --build (Join-Path $root "build") --config Release
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
& python -m pip install -r (Join-Path $root "analysis/requirements.txt")
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
& python (Join-Path $PSScriptRoot "smoke-test.py") (Join-Path $root "build/Release/SchwingerWorm.exe")
exit $LASTEXITCODE
