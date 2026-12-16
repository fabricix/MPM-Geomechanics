<#
.SYNOPSIS
    Builds MPM-Geomechanics using MSBuild on Windows.
.EXAMPLE
    .\build_msbuild.ps1
    .\build_msbuild.ps1 -Rebuild
    .\build_msbuild.ps1 -Configuration Debug
#>

param(
    [ValidateSet("Release", "Debug")]
    [string]$Configuration = "Release",

    [ValidateSet("x64", "Win32")]
    [string]$Platform = "x64",

    [switch]$Rebuild
)

$ErrorActionPreference = "Stop"

# Locate repository root (works whether the script is in root or in build\msbuild\)
$ScriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path
if (Test-Path (Join-Path $ScriptDir "build\msbuild\MPM-Geomechanics.sln")) {
    $RepoRoot = $ScriptDir
} elseif (Test-Path (Join-Path $ScriptDir "MPM-Geomechanics.sln")) {
    $RepoRoot = Resolve-Path (Join-Path $ScriptDir "..\..")
} else {
    Write-Error "Could not locate build\msbuild\MPM-Geomechanics.sln relative to $ScriptDir"
    exit 1
}

$SlnPath = Join-Path $RepoRoot "build\msbuild\MPM-Geomechanics.sln"

# Find MSBuild in PATH or via vswhere (Visual Studio 2019/2022)
$MsBuildCmd = Get-Command msbuild -ErrorAction SilentlyContinue | Select-Object -ExpandProperty Source
if (-not $MsBuildCmd) {
    $VsWhere = "${env:ProgramFiles(x86)}\Microsoft Visual Studio\Installer\vswhere.exe"
    if (Test-Path $VsWhere) {
        $MsBuildCmd = & $VsWhere -latest -requires Microsoft.Component.MSBuild -find "MSBuild\**\Bin\MSBuild.exe" | Select-Object -First 1
    }
}

if (-not $MsBuildCmd -or -not (Test-Path $MsBuildCmd)) {
    Write-Error "MSBuild.exe not found. Please install Visual Studio with 'Desktop development with C++'."
    exit 1
}

$Target = if ($Rebuild) { "Rebuild" } else { "Build" }

Write-Host "=== Building MPM-Geomechanics ($Configuration | $Platform) ===" -ForegroundColor Cyan
Write-Host "MSBuild : $MsBuildCmd"
Write-Host "Solution: $SlnPath`n"

& $MsBuildCmd $SlnPath `
    /t:$Target `
    /m `
    /p:Configuration=$Configuration `
    /p:Platform=$Platform

if ($LASTEXITCODE -ne 0) {
    Write-Error "Build failed with exit code $LASTEXITCODE."
    exit $LASTEXITCODE
}

$ExePath = Join-Path $RepoRoot "build\msbuild\$Platform\$Configuration\MPM-Geomechanics.exe"
Write-Host "`nBuild succeeded! Executable: $ExePath" -ForegroundColor Green