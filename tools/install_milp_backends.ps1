# --------------------------------------------------------------------------- #
#    Install the backends of MILPSolver, on Windows                           #
#                                                                             #
#    The counterpart of install_milp_backends.sh for the backends that vcpkg  #
#    does not give (the others come from the vcpkg.json of the umbrella), one #
#    per call, chosen by -Backend:                                            #
#                                                                             #
#        scip      the installer of the latest SCIP Optimization Suite        #
#                  (-Version), run unattended, whose directory is renamed     #
#                  to the prefix (C:\Program Files\SCIPOptSuite by default)   #
#                  and every system variable that named the old one changed   #
#        mosek     the MSI of the latest MOSEK (-Version), which installs     #
#                  into C:\Program Files\Mosek (the prefix), one directory    #
#                  per major.minor version, and upgrades in place             #
#        gurobi    the MSI of the latest Gurobi (-Version), run unattended,   #
#                  whose directory is renamed to the prefix (C:\gurobi by     #
#                  default) and every system variable that named the old one  #
#                  changed                                                    #
#        clarabel  the C interface of Clarabel (Clarabel.cpp) at its latest   #
#                  release (-Version), built by cargo (Rust is installed      #
#                  by Chocolatey if missing), into the prefix (C:\clarabel    #
#                  by default)                                                #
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
#    license of MOSEK and Gurobi is left to the user. The versions are the    #
#    latest (SCIP, MOSEK and Gurobi within their cap) or the fallbacks of the #
#    records of deps.tsv of the umbrella.                                     #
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

# ----- BEGIN smspp deps helpers -------------------------------------------- #
# The same in INSTALL.ps1 and in every tools/install_*.ps1 of the modules of  #
# SMS++, as the CI of the umbrella checks: the version and the file of a      #
# dependency, read from deps.tsv of the umbrella [see its head].              #
# --------------------------------------------------------------------------- #

# deps.tsv: $env:SMSPP_DEPS, the one of the checkout that this script is in,
# or the one of the develop of the umbrella, downloaded
$script:SmsppDeps = $env:SMSPP_DEPS
if (-not $script:SmsppDeps -or -not (Test-Path $script:SmsppDeps)) {
    $script:SmsppDeps = $null
    if ($PSScriptRoot) {
        foreach ($f in (Join-Path $PSScriptRoot "deps.tsv"),
                       (Join-Path $PSScriptRoot "..\..\deps.tsv")) {
            if (Test-Path $f) {
                $script:SmsppDeps = (Resolve-Path $f).Path
                break
            }
        }
    }
    if (-not $script:SmsppDeps) {
        $f = Join-Path ([System.IO.Path]::GetTempPath()) "smspp-deps.tsv"
        try {
            Invoke-WebRequest -UseBasicParsing -OutFile $f -Uri `
                "https://gitlab.com/smspp/smspp-project/-/raw/develop/deps.tsv"
            $script:SmsppDeps = $f
        } catch {
        }
    }
    if ($script:SmsppDeps) { $env:SMSPP_DEPS = $script:SmsppDeps }
}

# The field $Field (name, kind, source, tag, cap, fallback, linux, macos or
# windows) of the record $Name of deps.tsv, "" if it is "-"
function Get-DepField
{
    param([string]$Name, [string]$Field)

    $cols = @{ name = 0; kind = 1; source = 2; tag = 3; cap = 4;
               fallback = 5; linux = 6; macos = 7; windows = 8 }
    if (-not $script:SmsppDeps) { return "" }
    $text = (Get-Content -Raw $script:SmsppDeps) -replace '\\\r?\n\s*', ' '
    foreach ($line in $text -split '\r?\n') {
        $f = $line.Trim() -split '\s+'
        if ($f[0] -eq $Name) {
            $i = $cols[$Field]
            if (($i -lt $f.Count) -and ($f[$i] -ne '-')) { return $f[$i] }
            return ""
        }
    }
    return ""
}

# The template $Template of the record $Name for the version $Version, with
# the other {<key>} given by $Extra [see deps.tsv]
function Expand-DepTemplate
{
    param([string]$Name, [string]$Template, [string]$Version = "",
          [hashtable]$Extra = @{})

    $re = Get-DepField $Name tag
    $tag = $Version
    if ($re -and $Version) {
        $t = $re.TrimStart('^').TrimEnd('$')
        $tag = $t.Substring(0, $t.IndexOf('(')) + $Version +
               $t.Substring($t.IndexOf(')') + 1)
        $tag = $tag.Replace('\', '')
    }
    $s = $Template.Replace('{v}', $Version).Replace('{tag}', $tag)
    $s = $s.Replace('{cap}', (Get-DepField $Name cap))
    $s = $s.Replace('{vnodot}', $Version.Replace('.', ''))
    foreach ($k in $Extra.Keys) { $s = $s.Replace("{$k}", "$($Extra[$k])") }
    while ($s -match '\{([a-z0-9-]+)\}') {
        $key = $Matches[1]
        $s = $s.Replace("{$key}", (Get-DepField $key source))
    }
    return $s
}

# The repository or the address of the record $Name
function Get-DepSource
{
    param([string]$Name)

    return (Expand-DepTemplate $Name (Get-DepField $Name source))
}

# The address of the file of the record $Name at the version $Version for
# Windows, with the {<key>} given by $Extra
function Get-DepUrl
{
    param([string]$Name, [string]$Version, [hashtable]$Extra = @{})

    $t = Get-DepField $Name windows
    if (-not $t) { return "" }
    return (Expand-DepTemplate $Name $t $Version $Extra)
}

# Whether the address $Url answers
function Test-DepAnswers
{
    param([string]$Url)

    try {
        Invoke-WebRequest -UseBasicParsing -Method Head -TimeoutSec 60 `
            -Uri $Url | Out-Null
        return $true
    } catch {
        return $false
    }
}

# The version of the record $Name to install: the latest [see deps.tsv], or
# its fallback if the latest cannot be read or has no file for Windows; $Extra
# are the {<key>} of its file, and $Cap, if given, the cap in place of that
# of the record
function Get-DepVersion
{
    param([string]$Name, [hashtable]$Extra = @{}, [string]$Cap = "")

    $kind = Get-DepField $Name kind
    $src = Get-DepSource $Name
    $re = Get-DepField $Name tag
    $cap = if ($Cap) { $Cap } else { Get-DepField $Name cap }
    $fb = Get-DepField $Name fallback
    $v = ""
    $t = ""
    switch ($kind) {
        "release" {
            try {
                $r = Invoke-WebRequest -UseBasicParsing -Method Head `
                    -TimeoutSec 60 `
                    -Uri "https://github.com/$src/releases/latest"
                $uri = $r.BaseResponse.ResponseUri
                if (-not $uri) {
                    $uri = $r.BaseResponse.RequestMessage.RequestUri
                }
                $t = ("$uri" -split '/tag/')[-1]
            } catch {
            }
        }
        "tag" {
            try {
                $tags = git ls-remote --tags --refs --sort=-v:refname $src `
                            2> $null |
                        ForEach-Object { ($_ -split 'refs/tags/')[-1] }
            } catch {
                $tags = @()
            }
            foreach ($g in $tags) {
                if ("$g" -notmatch $re) { continue }
                $w = if ($Matches[1]) { $Matches[1] } else { "$g" }
                if ((-not $cap) -or $w.StartsWith("$cap.")) {
                    $v = $w
                    break
                }
            }
        }
        "probe" {
            $v = $fb
            $n = 0
            if ($fb.Substring(0, $fb.LastIndexOf('.')) -eq $cap) {
                $n = [int]$fb.Substring($fb.LastIndexOf('.') + 1)
            }
            while (Test-DepAnswers `
                       (Get-DepUrl $Name "$cap.$($n + 1)" $Extra)) {
                $n++
                $v = "$cap.$n"
            }
        }
        "text" {
            try {
                $t = (Invoke-WebRequest -UseBasicParsing -TimeoutSec 60 `
                          -Uri $src).Content.ToString().Trim()
                if ($t.Substring(0, $t.LastIndexOf('.')) -eq $cap) {
                    $v = $t
                }
            } catch {
            }
            $t = ""
        }
        "commit" { $v = $fb }
    }
    if ($t -and ("$t" -match $re)) {
        $v = if ($Matches[1]) { $Matches[1] } else { "$t" }
    }
    # a version whose file for Windows is not there is not taken
    if ($v -and ($v -ne $fb) -and ($kind -ne "probe")) {
        $u = Get-DepUrl $Name $v $Extra
        if ($u -and -not (Test-DepAnswers $u)) { $v = "" }
    }
    if ($v) { return $v }
    return $fb
}
# ----- END smspp deps helpers ---------------------------------------------- #

# Clone the repository $Url into the directory $Dir, or bring an existing
# clone to the reference $Ref (a tag or a commit, the pin of the backend,
# which -Version overrides), and say whether there is something new to build
function Update-GitAt
{
    param(
        [Parameter(Mandatory=$true)][string]$Url,
        [Parameter(Mandatory=$true)][string]$Dir,
        [Parameter(Mandatory=$true)][string]$Ref
    )

    $fresh = $false
    if (-not (Test-Path (Join-Path $Dir ".git"))) {
        git clone -q $Url $Dir | Out-Null
        if ($LASTEXITCODE -ne 0) {
            throw "Update-GitAt: cannot clone $Url"
        }
        $fresh = $true
    }
    $before = (git -C $Dir rev-parse HEAD).Trim()
    git -C $Dir rev-parse -q --verify "$Ref^{commit}" | Out-Null
    if ($LASTEXITCODE -ne 0) {
        git -C $Dir fetch -q --tags --force origin | Out-Null
    }
    git -C $Dir checkout -q --detach "$Ref^{commit}" | Out-Null
    if ($LASTEXITCODE -ne 0) {
        throw "Update-GitAt: no $Ref in $Url"
    }
    git -C $Dir submodule update -q --init --recursive | Out-Null
    $after = (git -C $Dir rev-parse HEAD).Trim()
    return ($fresh -or ($before -ne $after))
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
# prefix, which has no version in it
function Install-SCIP
{
    $root = if ($Prefix) { $Prefix } else { "C:\Program Files\SCIPOptSuite" }
    $ver = if ($Version) { $Version } else { Get-DepVersion scip }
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

# MOSEK, from the MSI of its version 12.0.x; the MSI of a newer version
# upgrades the one installed, in the same directory of its major.minor
# version, hence nothing is set aside
function Install-MOSEK
{
    $root = if ($Prefix) { $Prefix } else { "C:\Program Files\Mosek" }
    $url = "https://download.mosek.com/stable"
    $ver = if ($Version) { $Version } else { Get-DepVersion mosek }
    Write-Host "Installing or updating MOSEK..."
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
# the directory is renamed to the prefix, which has no version in it
function Install-Gurobi
{
    $root = if ($Prefix) { $Prefix } else { "C:\gurobi" }
    $ver = if ($Version) { $Version } else { Get-DepVersion gurobi }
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

# The C interface of Clarabel (Clarabel.cpp) at its release, whose
# DLL is built by cargo from the Rust solver it carries as a submodule; its
# CMake installs nothing, hence the headers are taken from its include
# directory and the DLL and its import library are copied into its lib
# directory, where SMS++ looks for them [see extlib/makefile-default-paths-win
# of the umbrella]
function Install-Clarabel
{
    $root = if ($Prefix) { $Prefix } else { "C:\clarabel" }
    $ver = if ($Version) { $Version } else { Get-DepVersion clarabel }
    Write-Host "Installing or updating Clarabel..."
    if (-not (Get-Command cargo -ErrorAction SilentlyContinue)) {
        choco install rust-ms -y --limit-output
        Import-Module $env:ChocolateyInstall\helpers\chocolateyProfile.psm1
        refreshenv
    }
    $fresh = -not (Test-Path (Join-Path $root ".git"))
    try {
        $repo = "https://github.com/oxfordcontrol/Clarabel.cpp.git"
        if (Update-GitAt -Url $repo -Dir $root -Ref "v$ver") {
            Set-Location "$root\rust_wrapper"
            cargo build --release
            if ($LASTEXITCODE -ne 0) { throw "cargo could not build Clarabel" }
            New-Item -ItemType Directory -Force -Path "$root\lib" | Out-Null
            Copy-Item -Force "target\release\clarabel_c.dll", `
                "target\release\clarabel_c.dll.lib" -Destination "$root\lib"
            Write-Host "... Clarabel installed successfully."
        } else {
            Write-Host "... Clarabel already at $ver."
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
