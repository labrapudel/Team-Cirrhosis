param(
    [string]$Python = '.venv/Scripts/python.exe',
    [string]$Rscript = 'C:/Program Files/R/R-4.4.1/bin/Rscript.exe',
    [ValidateSet('prepared','raw')][string]$Mode = 'raw',
    [switch]$Vanilla
)
$ErrorActionPreference = 'Stop'
Set-Location -LiteralPath $PSScriptRoot
if (!(Test-Path -LiteralPath './run.py')) { throw 'Поместите Run-QA.ps1 рядом с run.py в копии проекта.' }
if (!(Test-Path -LiteralPath $Python)) { throw 'Создайте .venv и установите requirements.txt по README или задайте -Python.' }
if (!(Test-Path -LiteralPath $Rscript)) { throw 'Укажите полный путь к Rscript.exe параметром -Rscript.' }
$env:LC_ALL = 'Russian_Russia.utf8'
$env:PYTHONIOENCODING = 'utf-8'
$qaDir = Join-Path $PSScriptRoot ('qa-run-' + (Get-Date -Format 'yyyyMMdd-HHmmss'))
New-Item -ItemType Directory -Path $qaDir | Out-Null
Start-Transcript -Path (Join-Path $qaDir 'run.log') | Out-Null
try {
    Get-Date
    [Environment]::OSVersion.VersionString
    & $Python --version
    & $Rscript --version
    & $Python -m pip check
    if ($LASTEXITCODE -ne 0) { throw 'Обнаружены конфликты пакетов Python.' }
    $argsList = @('run.py','--mode',$Mode,'--r',$Rscript)
    if ($Vanilla) { $argsList += '--vanilla' }
    & $Python @argsList
    if ($LASTEXITCODE -ne 0) { throw 'Пайплайн остановлен с ошибкой. Смотрите журнал.' }
    & $Python verify.py
    if ($LASTEXITCODE -ne 0) { throw 'Независимая сверка метрик завершилась ошибкой.' }
    & $Python -m pip freeze | Set-Content -LiteralPath (Join-Path $qaDir 'python-packages.txt') -Encoding utf8
    Get-ChildItem -LiteralPath './results/ml' -Filter '*.csv' -File | Get-FileHash -Algorithm SHA256 | Export-Csv -LiteralPath (Join-Path $qaDir 'sha256.csv') -NoTypeInformation -Encoding utf8
    'PASS' | Set-Content -LiteralPath (Join-Path $qaDir 'status.txt') -Encoding utf8
} finally {
    Stop-Transcript | Out-Null
}
