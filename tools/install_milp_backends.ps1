# --------------------------------------------------------------------------- #
#    Install the backends of MILPSolver, on Windows                           #
#                                                                             #
#    The counterpart of install_milp_backends.sh for the backends that vcpkg  #
#    does not give (the others come from the vcpkg.json of the umbrella), one #
#    per call, chosen by -Backend:                                            #
#                                                                             #
#        scip      the installer of the latest SCIP Optimization Suite        #
#                  9.2.x (-Version), run unattended, whose directory is       #
#                  renamed to the prefix (C:\Program Files\SCIPOptSuite by    #
#                  default) and every system variable that named the old one  #
#                  changed                                                    #
#        mosek     the MSI of the latest MOSEK 12.0.x (-Version), which       #
#                  installs into C:\Program Files\Mosek (the prefix), one     #
#                  directory per major.minor version, and upgrades in place   #
#        gurobi    the MSI of the latest Gurobi 13.0.x (-Version), run        #
#                  unattended, whose directory is renamed to the prefix       #
#                  (C:\gurobi by default) and every system variable that      #
#                  named the old one changed                                  #
#        clarabel  the C interface of Clarabel (Clarabel.cpp) at its latest   #
#                  release, built by cargo (Rust is installed by Chocolatey   #
#                  if missing), into the prefix (C:\clarabel by default)      #
#                                                                             #
#    It is idempotent:                                                        #
#                                                                             #
#        .\install_milp_backends.ps1 -Backend <name> [-Prefix <dir>]          #
#                                    [-Version <ver>] [-EnvFile <file>]       #
#                                                                             #
#    It accepts the parameters common to the installers of the modules of     #
#    SMS++ (also -Jobs, which it does not use), throws on failure and on a    #
#    wrong -Backend, exits with 3 for a backend that it does not install,     #
#    writes the prefix (SCIP_ROOT, MOSEK_ROOT, GUROBI_ROOT, Clarabel_ROOT)    #
#    and the directory of the DLLs (BINDIR) into the -EnvFile, and adds       #
#    nothing to the Path, which INSTALL.ps1 does from the -EnvFile; the       #
#    license of MOSEK and Gurobi is left to the user.                         #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #
param(
    [string]$Prefix = "",
    [string]$Version = "",
    [int]$Jobs = 0,
    [string]$EnvFile = "",
    [string]$Backend = ""
)

# ----- BEGIN smspp installer helpers --------------------------------------- #
# The same in every tools/install_*.ps1 of the modules of SMS++, as the CI of #
# the umbrella checks: the version marker and the set-aside of an             #
# installation replaced. The common parameters are declared by param() at     #
# the top of each installer.                                                  #
# --------------------------------------------------------------------------- #

$ErrorActionPreference = "Stop"

# Whether the installation in $Root is not at the version $Version (or is not
# there at all): one made before this check has no .smspp-version, and it is
# taken as being at the version asked for
function Test-VersionDiffers
{
    param(
        [Parameter(Mandatory=$true)][string]$Root,
        [Parameter(Mandatory=$true)][string]$Version
    )

    if (-not (Test-Path $Root)) { return $true }
    $versionFile = Join-Path $Root ".smspp-version"
    if (-not (Test-Path $versionFile)) {
        Set-Content -Path $versionFile -Value $Version
        return $false
    }
    return ((Get-Content $versionFile -Raw).Trim() -ne $Version)
}

# Before an installation is made again, the old one is moved aside: it is
# removed once the new one is in place [see Set-InstalledVersion], and put
# back if the installation fails [see Restore-SetAside]
function Set-Aside
{
    param([Parameter(Mandatory=$true)][string]$Root)

    if (Test-Path $Root) {
        Remove-Item "$Root.old" -Recurse -Force -ErrorAction SilentlyContinue
        Move-Item -Path $Root -Destination "$Root.old"
    }
}

function Restore-SetAside
{
    param([Parameter(Mandatory=$true)][string]$Root)

    if (Test-Path "$Root.old") {
        Remove-Item $Root -Recurse -Force -ErrorAction SilentlyContinue
        Move-Item -Path "$Root.old" -Destination $Root
    }
}

# The version $Version of the installation just made in $Root, and the one
# it replaced removed
function Set-InstalledVersion
{
    param(
        [Parameter(Mandatory=$true)][string]$Root,
        [Parameter(Mandatory=$true)][string]$Version
    )

    if (Test-Path $Root) {
        Set-Content -Path (Join-Path $Root ".smspp-version") -Value $Version
    }
    Remove-Item "$Root.old" -Recurse -Force -ErrorAction SilentlyContinue
}

# Write KEY=VALUE into the env-file, if one is given: where the dependency
# is (<NAME>_ROOT), its libraries (LIBDIR) and its programs (BINDIR)
function Write-Env
{
    param([string]$Key, [string]$Value)

    if ($EnvFile) { Add-Content -Path $EnvFile -Value "$Key=$Value" }
}
# ----- END smspp installer helpers ----------------------------------------- #

# Clone the repository $Url into the directory $Dir, or bring an existing
# clone up to date, and say whether there is something new to build: with a
# pattern (a regular expression) the clone goes to the latest tag that
# matches it, e.g., the latest release, otherwise it follows its branch,
# pulling what is new
function Update-GitLatest
{
    param(
        [Parameter(Mandatory=$true)][string]$Url,
        [Parameter(Mandatory=$true)][string]$Dir,
        [string]$Pattern = ""
    )

    $fresh = $false
    if (-not (Test-Path (Join-Path $Dir ".git"))) {
        git clone -q $Url $Dir | Out-Null
        if ($LASTEXITCODE -ne 0) {
            throw "Update-GitLatest: cannot clone $Url"
        }
        $fresh = $true
    }
    $before = (git -C $Dir rev-parse HEAD).Trim()
    if ($Pattern) {
        git -C $Dir fetch -q --tags --force origin | Out-Null
        $tag = git -C $Dir tag --sort=-v:refname |
                Where-Object { $_ -match $Pattern } | Select-Object -First 1
        if ($tag) { git -C $Dir checkout -q $tag | Out-Null }
    } elseif (-not $fresh) {
        git -C $Dir pull -q --ff-only | Out-Null
    }
    git -C $Dir submodule update -q --init --recursive | Out-Null
    $after = (git -C $Dir rev-parse HEAD).Trim()
    return ($fresh -or ($before -ne $after))
}

# The latest version $Series.<patch> that is published, i.e., whose file,
# named by $UrlOf from the version, answers: the patch versions are tried
# upwards from $Floor, the first missing one ending the search, and
# $Series.$Floor is taken if none answers (e.g., offline). A backend follows
# the patch versions of the one major.minor version that the CI tests,
# since a new one may change the API that the wrapper uses or, for the
# commercial ones, need a new license
function Get-LatestPatch
{
    param(
        [Parameter(Mandatory=$true)][string]$Series,
        [Parameter(Mandatory=$true)][int]$Floor,
        [Parameter(Mandatory=$true)][scriptblock]$UrlOf
    )

    $found = "$Series.$Floor"
    for ($p = $Floor; ; $p++) {
        try {
            Invoke-WebRequest -UseBasicParsing -Method Head `
                -Uri (& $UrlOf "$Series.$p") | Out-Null
            $found = "$Series.$p"
        } catch {
            break
        }
    }
    return $found
}

# Replace $oldPattern by $newValue in every system environment variable
# that holds it, e.g., the directory of an installation that is renamed
function Update-EnvironmentVariables
{
    param (
        [string]$oldPattern,
        [string]$newValue
    )

    $escapedPattern = [regex]::Escape($oldPattern)
    $envVars = [System.Environment]::GetEnvironmentVariables(
        [System.EnvironmentVariableTarget]::Machine)
    foreach ($envVar in $envVars.GetEnumerator()) {
        if ($envVar.Value -match $escapedPattern) {
            $newEnvVarValue = $envVar.Value -replace $escapedPattern, $newValue
            [System.Environment]::SetEnvironmentVariable($envVar.Key,
                $newEnvVarValue, [System.EnvironmentVariableTarget]::Machine)
            Write-Host "Updated $($envVar.Key) in the system Path."
        }
    }
}

# Run an installer with no dialog and stop on a failure: an installer that
# waits for a click never ends where nobody is there to click (3010 is the
# code of an MSI that asks for a restart)
function Invoke-Unattended
{
    param([string]$FilePath, [string[]]$ArgumentList)
    $p = Start-Process -FilePath $FilePath -ArgumentList $ArgumentList `
        -Wait -PassThru
    if ($p.ExitCode -ne 0 -and $p.ExitCode -ne 3010) {
        throw "$FilePath $($ArgumentList -join ' ') exited with $($p.ExitCode)"
    }
}

# The SCIP Optimization Suite, from its installer, which puts it in
# C:\Program Files\SCIPOptSuite <version>: the directory is renamed to the
# prefix, which has no version in it. The latest 9.2.x, the version that
# the CI builds SCIPMILPSolver on
function Install-SCIP
{
    $root = if ($Prefix) { $Prefix } else { "C:\Program Files\SCIPOptSuite" }
    $ver = $Version
    if (-not $ver) {
        $ver = Get-LatestPatch -Series "9.2" -Floor 1 -UrlOf {
            param($v)
            $exe = "SCIPOptSuite-$v-win64.exe"
            "https://www.scipopt.org/download/release/$exe"
        }
    }
    Write-Host "Installing or updating SCIP..."
    if (Test-VersionDiffers -Root $root -Version $ver) {
        Set-Aside -Root $root
        try {
            $exe = "SCIPOptSuite-$ver-win64.exe"
            $setup = Join-Path $env:TEMP $exe
            Invoke-WebRequest -UseBasicParsing -OutFile $setup `
                -Uri "https://www.scipopt.org/download/release/$exe"
            Invoke-Unattended -FilePath $setup -ArgumentList "/S"
            Remove-Item $setup
            $installed = "C:\Program Files\SCIPOptSuite $ver"
            Move-Item -Path $installed -Destination $root -ErrorAction Stop
            # the variables (the Path) that the installer set
            Update-EnvironmentVariables -oldPattern $installed -newValue $root
            Set-InstalledVersion -Root $root -Version $ver
        } catch {
            Restore-SetAside -Root $root
            throw
        }
        Write-Host "... SCIP installed successfully."
    } else {
        Write-Host "... SCIP already at its version."
    }
    Write-Env SCIP_ROOT $root
    Write-Env BINDIR "$root\bin"
}

# MOSEK, from the MSI of the latest 12.0.x version, whose number is
# published next to it (12.0.0 if it cannot be read); the MSI of a newer
# version upgrades the one installed, in the same directory of its
# major.minor version, hence nothing is set aside
function Install-MOSEK
{
    $root = if ($Prefix) { $Prefix } else { "C:\Program Files\Mosek" }
    $url = "https://download.mosek.com/stable"
    $ver = $Version
    Write-Host "Installing or updating MOSEK..."
    if (-not $ver) {
        try {
            $ver = (Invoke-WebRequest -UseBasicParsing `
                -Uri "$url/12.0/version").Content.Trim()
        } catch {
            $ver = ""
        }
        if ($ver -notmatch '^12\.0\.[0-9]+$') { $ver = "12.0.0" }
    }
    if (Test-VersionDiffers -Root $root -Version $ver) {
        $msi = Join-Path $env:TEMP "moseksetupwin64x86.msi"
        Invoke-WebRequest -UseBasicParsing -OutFile $msi `
            -Uri "$url/$ver/moseksetupwin64x86.msi"
        Invoke-Unattended -FilePath "msiexec.exe" `
            -ArgumentList "/i", $msi, "/qn", "/norestart"
        Remove-Item $msi
        Set-InstalledVersion -Root $root -Version $ver
        Write-Host "... MOSEK installed successfully."
    } else {
        Write-Host "... MOSEK already at its version."
        $ver = (Get-Content (Join-Path $root ".smspp-version") -Raw).Trim()
    }
    Write-Host "MOSEK needs a license (free for academic use, see"
    Write-Host "https://www.mosek.com/products/academic-licenses/):"
    Write-Host "put it in %USERPROFILE%\mosek\mosek.lic or point"
    Write-Host "MOSEKLM_LICENSE_FILE to it."
    $majorMinor = $ver.Substring(0, $ver.LastIndexOf('.'))
    Write-Env MOSEK_ROOT $root
    Write-Env BINDIR "$root\$majorMinor\tools\platform\win64x86\bin"
}

# Gurobi, from its MSI, which puts it in C:\gurobi<version without dots>:
# the directory is renamed to the prefix, which has no version in it. The
# latest 13.0.x, since a license of Gurobi holds for one major version
function Install-Gurobi
{
    $root = if ($Prefix) { $Prefix } else { "C:\gurobi" }
    $ver = $Version
    if (-not $ver) {
        $ver = Get-LatestPatch -Series "13.0" -Floor 1 -UrlOf {
            param($v)
            "https://packages.gurobi.com/13.0/Gurobi-$v-win64.msi"
        }
    }
    Write-Host "Installing or updating Gurobi..."
    if (Test-VersionDiffers -Root $root -Version $ver) {
        Set-Aside -Root $root
        try {
            $majorMinor = $ver.Substring(0, $ver.LastIndexOf('.'))
            $msi = "Gurobi-$ver-win64.msi"
            $setup = Join-Path $env:TEMP $msi
            Invoke-WebRequest -UseBasicParsing -OutFile $setup `
                -Uri "https://packages.gurobi.com/$majorMinor/$msi"
            Invoke-Unattended -FilePath "msiexec.exe" `
                -ArgumentList "/i", $setup, "/qn", "/norestart"
            Remove-Item $setup
            $installed = "C:\gurobi" + $ver.Replace('.', '')
            Move-Item -Path $installed -Destination $root -ErrorAction Stop
            # the variables (the Path) that the installer set
            Update-EnvironmentVariables -oldPattern $installed -newValue $root
            Set-InstalledVersion -Root $root -Version $ver
        } catch {
            Restore-SetAside -Root $root
            throw
        }
        Write-Host "... Gurobi installed successfully."
    } else {
        Write-Host "... Gurobi already at its version."
    }
    Write-Host "Gurobi needs a license (free for academic use, see"
    Write-Host ("https://www.gurobi.com/academia/" +
        "academic-program-and-licenses/): put gurobi.lic in")
    Write-Host "%USERPROFILE% or point GRB_LICENSE_FILE to it."
    Write-Env GUROBI_ROOT $root
    Write-Env BINDIR "$root\win64\bin"
}

# The C interface of Clarabel (Clarabel.cpp) at its latest release, whose
# DLL is built by cargo from the Rust solver it carries as a submodule; its
# CMake installs nothing, hence the headers are taken from its include
# directory and the DLL and its import library are copied into its lib
# directory, where SMS++ looks for them [see extlib/makefile-default-paths-win
# of the umbrella]
function Install-Clarabel
{
    $root = if ($Prefix) { $Prefix } else { "C:\clarabel" }
    Write-Host "Installing or updating Clarabel..."
    if (-not (Get-Command cargo -ErrorAction SilentlyContinue)) {
        choco install rust-ms -y --limit-output
        Import-Module $env:ChocolateyInstall\helpers\chocolateyProfile.psm1
        refreshenv
    }
    $fresh = -not (Test-Path (Join-Path $root ".git"))
    try {
        $repo = "https://github.com/oxfordcontrol/Clarabel.cpp.git"
        if (Update-GitLatest -Url $repo -Dir $root `
                -Pattern '^v[0-9]+\.[0-9]+\.[0-9]+$') {
            Set-Location "$root\rust_wrapper"
            cargo build --release
            if ($LASTEXITCODE -ne 0) { throw "cargo could not build Clarabel" }
            New-Item -ItemType Directory -Force -Path "$root\lib" | Out-Null
            Copy-Item -Force "target\release\clarabel_c.dll", `
                "target\release\clarabel_c.dll.lib" -Destination "$root\lib"
            Write-Host "... Clarabel installed successfully."
        } else {
            Write-Host "... Clarabel already up to date."
        }
    } catch {
        # only a new clone is removed: a failed update leaves the
        # installation that was there
        if ($fresh) {
            Set-Location $env:TEMP
            Remove-Item $root -Recurse -Force -ErrorAction SilentlyContinue
        }
        throw
    }
    Write-Env Clarabel_ROOT $root
    Write-Env BINDIR "$root\lib"
}

Push-Location
try {
    switch ($Backend) {
        "scip" { Install-SCIP }
        "mosek" { Install-MOSEK }
        "gurobi" { Install-Gurobi }
        "clarabel" { Install-Clarabel }
        { $_ -in "highs", "daqp", "qpoases", "proxsuite", "piqp", "osqp",
                 "qpmad", "quadprog" } {
            Write-Host "On Windows, $Backend comes from vcpkg."
            exit 3
        }
        { $_ -in "pips", "hpipm", "permon" } {
            Write-Host "$Backend is not installed on Windows."
            exit 3
        }
        default { throw "unknown backend: '$Backend'" }
    }
} finally {
    Pop-Location
}
