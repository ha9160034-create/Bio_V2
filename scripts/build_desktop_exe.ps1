<#
.SYNOPSIS
    Builds the self-contained single-file BIOBIO.exe Windows desktop application (.NET 8 WinForms + WebView2).
.DESCRIPTION
    Locates the .NET 8 SDK (in %LOCALAPPDATA%\Microsoft\dotnet or PATH), publishes desktop/BIOBIO.csproj
    as a win-x64 self-contained single-file EXE, and copies the resulting BIOBIO.exe to both:
      - <repo>\BIOBIO.exe
      - <repo>\dist\BIOBIO.exe
#>
[CmdletBinding()]
param(
    [ValidateSet('Release', 'Debug')]
    [string]$Configuration = 'Release'
)

$ErrorActionPreference = 'Stop'

$RepoRoot = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$ProjectPath = Join-Path $RepoRoot 'desktop\BIOBIO.csproj'
$PublishDir = Join-Path $RepoRoot "desktop\bin\$Configuration\net8.0-windows\win-x64\publish"
$DistDir = Join-Path $RepoRoot 'dist'

if (-not (Test-Path $ProjectPath)) {
    throw "Desktop project not found at: $ProjectPath"
}

function Resolve-DotNet8Exe {
    $candidates = @()

    $userDotNet = Join-Path $env:LOCALAPPDATA 'Microsoft\dotnet\dotnet.exe'
    if (Test-Path $userDotNet) {
        $candidates += $userDotNet
    }

    $cmd = Get-Command dotnet -ErrorAction SilentlyContinue
    if ($cmd -and $cmd.Source -and ($candidates -notcontains $cmd.Source)) {
        $candidates += $cmd.Source
    }

    $progDotNet = Join-Path $env:ProgramFiles 'dotnet\dotnet.exe'
    if ((Test-Path $progDotNet) -and ($candidates -notcontains $progDotNet)) {
        $candidates += $progDotNet
    }

    foreach ($exe in $candidates) {
        try {
            $sdks = & $exe --list-sdks 2>$null
            if ($LASTEXITCODE -eq 0 -and ($sdks | Where-Object { $_ -match '^8\.' })) {
                return $exe
            }
        } catch {
            # Try next candidate
        }
    }

    return $null
}

$dotnetExe = Resolve-DotNet8Exe
if (-not $dotnetExe) {
    throw (
        "Could not find a .NET 8 SDK in %LOCALAPPDATA%\Microsoft\dotnet or PATH.`n" +
        "Install it in user-space without admin rights via:`n" +
        "  Invoke-WebRequest https://dot.net/v1/dotnet-install.ps1 -OutFile `$env:TEMP\dotnet-install.ps1; " +
        "& `$env:TEMP\dotnet-install.ps1 -Channel 8.0 -InstallDir `"`$env:LOCALAPPDATA\Microsoft\dotnet`""
    )
}

Write-Host "Using .NET SDK: $dotnetExe" -ForegroundColor Cyan
$sdkVersion = (& $dotnetExe --list-sdks | Where-Object { $_ -match '^8\.' } | Select-Object -First 1)
Write-Host "Detected SDK:   $sdkVersion" -ForegroundColor Cyan

# Ensure DOTNET_ROOT points to the chosen SDK directory so publish resolves cleanly
$env:DOTNET_ROOT = Split-Path -Parent $dotnetExe
$env:DOTNET_CLI_TELEMETRY_OPTOUT = '1'

if (Test-Path $PublishDir) {
    Remove-Item -Recurse -Force $PublishDir
}

Write-Host "`nPublishing BIOBIO.exe ($Configuration, win-x64, self-contained single-file)..." -ForegroundColor Cyan
& $dotnetExe publish $ProjectPath `
    -c $Configuration `
    -r win-x64 `
    --self-contained true `
    -p:PublishSingleFile=true `
    -p:IncludeNativeLibrariesForSelfExtract=true `
    -p:EnableCompressionInSingleFile=true `
    -p:DebugType=none `
    -p:DebugSymbols=false `
    -o $PublishDir

if ($LASTEXITCODE -ne 0) {
    throw "dotnet publish failed with exit code $LASTEXITCODE"
}

$builtExe = Join-Path $PublishDir 'BIOBIO.exe'
if (-not (Test-Path $builtExe)) {
    throw "Expected publish output not found: $builtExe"
}

New-Item -ItemType Directory -Force -Path $DistDir | Out-Null

$rootExe = Join-Path $RepoRoot 'BIOBIO.exe'
$distExe = Join-Path $DistDir 'BIOBIO.exe'

Copy-Item -Path $builtExe -Destination $rootExe -Force
Copy-Item -Path $builtExe -Destination $distExe -Force

# Ensure Medium mandatory integrity level so launching from folders with inherited
# Low Mandatory Level ACLs does not fail with 0xC0000142 (STATUS_DLL_INIT_FAILED).
& icacls $rootExe /setintegritylevel Medium | Out-Null
& icacls $distExe /setintegritylevel Medium | Out-Null

$sizeMB = [Math]::Round((Get-Item $distExe).Length / 1MB, 2)
Write-Host "`nBuild succeeded!" -ForegroundColor Green
Write-Host "  Root EXE: $rootExe ($sizeMB MB)" -ForegroundColor Green
Write-Host "  Dist EXE: $distExe ($sizeMB MB)" -ForegroundColor Green
