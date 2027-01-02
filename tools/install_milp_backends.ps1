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
#        hpipm     HPIPM and BLASFEO at their latest releases (-Version for   #
#                  HPIPM), built with the compiler of the toolchain, with     #
#                  the generic target of BLASFEO and as static libraries,     #
#                  into the prefix (C:\hpipm by default)                      #
#        cplex     the installer of IBM ILOG CPLEX Optimization Studio of     #
#                  -CplexInstaller, which is never downloaded and whose run   #
#                  accepts its license, whose IBM directory is moved from     #
#                  C:\Program Files to C:\, so that its path has no spaces,   #
#                  and its CPLEX_Studio<version> renamed to the prefix        #
#                  (C:\IBM\ILOG\CPLEX_Studio by default); without it, an      #
#                  installation in the prefix is used as it is, and there     #
#                  being none the script exits with 3                         #
#                                                                             #
#    It is idempotent:                                                        #
#                                                                             #
#        .\install_milp_backends.ps1 -Backend <name> [-Prefix <dir>]          #
#                                    [-Version <ver>] [-EnvFile <file>]       #
#                                    [-Toolchain <t>]                         #
#                                    [-CplexInstaller <file>]                 #
#                                                                             #
#    It accepts the parameters common to the installers of the modules of     #
#    SMS++ (-Jobs, the parallel jobs of the build of HPIPM, and -Toolchain,   #
#    whose compilers build HPIPM and whose Chocolatey installs Rust [see      #
#    packages.tsv]), throws on failure and on a wrong -Backend, exits with 3  #
#    for a backend that it does not install, writes the prefix (SCIP_ROOT,    #
#    MOSEK_ROOT, GUROBI_ROOT, Clarabel_ROOT, HPIPM_ROOT, CPLEX_ROOT, and      #
#    cplex_DIR for the installer of Fast Downward)                            #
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
[CmdletBinding(PositionalBinding=$false)]
param(
    [string]$Prefix = "",
    [string]$Version = "",
    [int]$Jobs = 0,
    [string]$EnvFile = "",
    [string]$Backend = "",
    [string]$Toolchain = "",
    [string]$CplexInstaller = ""
)

# ----- BEGIN smspp installer helpers --------------------------------------- #
# The same in every tools/install_*.ps1 of the modules of SMS++, as the CI of #
# the umbrella checks: the version marker, the set-aside of an installation   #
# replaced, and the toolchain [see the toolchain helpers]. The common         #
# parameters are declared by param() at the top of each installer.            #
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

# The toolchain of -Toolchain, of SMSPP_TOOLCHAIN or the default of Windows
# [see Get-TcDefault], in $script:Toolchain, the manager of its libraries in
# $script:Manager, and the arguments of CMake that build with it in
# $script:TcArgs [see Get-TcCmakeArgs]: called once the helpers of the
# tables are there, it exits with 2 on a toolchain of another system
function Initialize-Tc
{
    $script:Toolchain = Get-TcDefault $Toolchain
    if ((Get-TcField $script:Toolchain os) -ne "windows") {
        [Console]::Error.WriteLine("${script:Toolchain}: no toolchain " +
                                   "of windows [see toolchains.tsv]")
        exit 2
    }
    $script:Manager = Get-TcManager $script:Toolchain
    $script:TcArgs = @(Get-TcCmakeArgs $script:Toolchain)
}

# Install the programs $Names of packages.tsv that the toolchain takes from
# Chocolatey, i.e., with its libraries from vcpkg [see Install-Pkg]
function Install-SysPkg
{
    param([string[]]$Names)

    if ($script:Manager -eq "vcpkg") { Install-Pkg choco $Names }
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

# ----- BEGIN smspp toolchain helpers --------------------------------------- #
# The same in INSTALL.ps1 and in every tools/install_*.ps1 of the modules of  #
# SMS++, as the CI of the umbrella checks: the fields of a toolchain, and the #
# packages that give a dependency with a package manager, read from           #
# toolchains.tsv and packages.tsv of the umbrella [see their heads].          #
# --------------------------------------------------------------------------- #

# toolchains.tsv and packages.tsv: $env:SMSPP_TOOLCHAINS and
# $env:SMSPP_PACKAGES, those of the checkout that this script is in, or those
# of the develop of the umbrella, downloaded
foreach ($t in "TOOLCHAINS", "PACKAGES") {
    $v = "SMSPP_$t"
    $n = "$($t.ToLower()).tsv"
    $f = [Environment]::GetEnvironmentVariable($v)
    if (-not $f -or -not (Test-Path $f)) {
        $f = $null
        if ($PSScriptRoot) {
            foreach ($g in (Join-Path $PSScriptRoot $n),
                           (Join-Path $PSScriptRoot "..\..\$n")) {
                if (Test-Path $g) {
                    $f = (Resolve-Path $g).Path
                    break
                }
            }
        }
        if (-not $f) {
            $g = Join-Path ([System.IO.Path]::GetTempPath()) "smspp-$n"
            try {
                Invoke-WebRequest -UseBasicParsing -OutFile $g -Uri `
                    "https://gitlab.com/smspp/smspp-project/-/raw/develop/$n"
                $f = $g
            } catch {
            }
        }
        if ($f) { [Environment]::SetEnvironmentVariable($v, $f) }
    }
}

# The records of the table $Path, each an array of its fields, the records
# that go on in the next line joined and the comments left out
function Get-TcRecords
{
    param([string]$Path)

    if (-not $Path -or -not (Test-Path $Path)) { return @() }
    $text = (Get-Content -Raw $Path) -replace '\\\r?\n\s*', ' '
    $records = @()
    foreach ($line in $text -split '\r?\n') {
        $line = $line.Trim()
        if (-not $line -or $line.StartsWith('#')) { continue }
        $records += , ($line -split '\s+')
    }
    return $records
}

# The field $Field (key, os, manager, cc, cxx, generator, modules, bootstrap
# or tools) of the toolchain $Key of toolchains.tsv, "" if it is "-"
function Get-TcField
{
    param([string]$Key, [string]$Field)

    $cols = @{ key = 0; os = 1; manager = 2; cc = 3; cxx = 4;
               generator = 5; modules = 6; bootstrap = 7; tools = 8 }
    foreach ($f in @(Get-TcRecords $env:SMSPP_TOOLCHAINS)) {
        if ($f[0] -eq $Key) {
            $i = $cols[$Field]
            if (($i -lt $f.Count) -and ($f[$i] -ne '-')) { return $f[$i] }
            return ""
        }
    }
    return ""
}

# The toolchains of the system $Os (linux, macos or windows), its default
# first
function Get-TcKeys
{
    param([string]$Os)

    return @(Get-TcRecords $env:SMSPP_TOOLCHAINS |
             Where-Object { $_[1] -eq $Os } | ForEach-Object { $_[0] })
}

# The toolchain $Key, or else SMSPP_TOOLCHAIN in the environment, or else
# the first toolchain of Windows, its default
function Get-TcDefault
{
    param([string]$Key)

    if ($Key) { return $Key }
    if ($env:SMSPP_TOOLCHAIN) { return $env:SMSPP_TOOLCHAIN }
    return @(Get-TcKeys windows)[0]
}

# The package manager of the libraries of the toolchain $Key, its field
# manager
function Get-TcManager
{
    param([string]$Key)

    return (Get-TcField $Key manager)
}

# The field $Field (name, role, modules, dir, windir, license, users, or a
# manager: apt, aur, msys2, brew, choco, vcpkg) of the dependency $Name of
# packages.tsv, "" if it is "-"
function Get-PkgField
{
    param([string]$Name, [string]$Field)

    $cols = @{ name = 0; role = 1; apt = 2; aur = 3; msys2 = 4; brew = 5;
               choco = 6; vcpkg = 7; modules = 8; dir = 9; windir = 10;
               license = 11; users = 12 }
    foreach ($f in @(Get-TcRecords $env:SMSPP_PACKAGES)) {
        if ($f[0] -eq $Name) {
            $i = $cols[$Field]
            if (($i -lt $f.Count) -and ($f[$i] -ne '-')) { return $f[$i] }
            return ""
        }
    }
    return ""
}

# The dependencies of the roles $Role (tool, core, dep, opt, build,
# package) of packages.tsv, in the order of its records
function Get-PkgNames
{
    param([string[]]$Role)

    return @(Get-TcRecords $env:SMSPP_PACKAGES |
             Where-Object { $Role -contains $_[1] } |
             ForEach-Object { $_[0] })
}

# What the manager $Manager gives of the dependency $Name: the names of its
# packages separated by ",", + if nothing is to be installed,
# @<Module>/<what>[:<backend>] if an installer installs it, and "" if it is
# not available [see packages.tsv]
function Get-PkgName
{
    param([string]$Name, [string]$Manager)

    return (Get-PkgField $Name $Manager)
}

# The packages that the manager $Manager installs for the dependencies
# $Names: those that an installer installs, and those that the manager does
# not have, are left out, and on msys2 each has the prefix of the
# environment, but a package msys:<name> of the environment MSYS (e.g.,
# make), which is <name>
function Get-PkgList
{
    param([string]$Manager, [string[]]$Names)

    $list = @()
    foreach ($d in $Names) {
        $p = Get-PkgName $d $Manager
        if ((-not $p) -or ($p -eq '+') -or $p.StartsWith('@')) { continue }
        foreach ($q in $p -split ',') {
            if ($Manager -eq 'msys2') {
                if ($q.StartsWith('msys:')) {
                    $q = $q.Substring(5)
                } else {
                    $q = "$env:MINGW_PACKAGE_PREFIX-$q"
                }
            }
            $list += $q
        }
    }
    return $list
}

# Installs by the manager $Manager the packages of the dependencies $Names
# [see Get-PkgList]: by Chocolatey (choco), whose packages may carry the
# arguments of their installer in brackets, e.g., cmake[ADD_CMAKE_TO_PATH=
# System]; vcpkg, whose ports are those of vcpkg.json, installs nothing here
function Install-Pkg
{
    param([string]$Manager, [string[]]$Names)

    foreach ($p in (Get-PkgList $Manager $Names)) {
        switch ($Manager) {
            "choco" {
                $global:LASTEXITCODE = 0
                if ($p -match '^([^\[]+)\[(.*)\]$') {
                    $n = $Matches[1]
                    choco install $n --installargs $Matches[2] -y `
                        --limit-output
                } else {
                    $n = $p
                    choco install $n -y --limit-output
                }
                # 1641 and 3010: installed, a reboot is wanted
                if ($LASTEXITCODE -notin 0, 1641, 3010) {
                    throw "Install-Pkg: choco install $n failed" +
                        " (exit code $LASTEXITCODE)"
                }
            }
            "vcpkg" { }
            default {
                throw "Install-Pkg: $Manager is not a manager of Windows"
            }
        }
    }
}

# The arguments of CMake that make it build with the toolchain $Key: its
# generator, but that of Visual Studio, which the script finds, its toolset
# (vs:<toolset>) and its compilers [see toolchains.tsv]
function Get-TcCmakeArgs
{
    param([string]$Key)

    $a = @()
    $g = Get-TcField $Key generator
    if ($g -match '^vs:(.+)$') {
        $a += @("-T", $Matches[1])
    } elseif ($g -and ($g -ne 'vs')) {
        $a += @("-G", $g)
    }
    $c = Get-TcField $Key cc
    if ($c) { $a += "-DCMAKE_C_COMPILER=$c" }
    $c = Get-TcField $Key cxx
    if ($c) { $a += "-DCMAKE_CXX_COMPILER=$c" }
    return $a
}
# ----- END smspp toolchain helpers ----------------------------------------- #

# the toolchain [see Initialize-Tc]
Initialize-Tc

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
# of the umbrella]; it is built with the feature faer-sparse, whose
# supernodal factorization runs on the threads that ClarabelMILPSolver gives
# it, and built again where an earlier one lacks it
function Install-Clarabel
{
    $root = if ($Prefix) { $Prefix } else { "C:\clarabel" }
    $ver = if ($Version) { $Version } else { Get-DepVersion clarabel }
    $features = "clarabel/faer-sparse"
    $marker = Join-Path $root ".smspp-features"
    Write-Host "Installing or updating Clarabel..."
    if (-not (Get-Command cargo -ErrorAction SilentlyContinue)) {
        Install-SysPkg rust
        Import-Module $env:ChocolateyInstall\helpers\chocolateyProfile.psm1
        refreshenv
    }
    $fresh = -not (Test-Path (Join-Path $root ".git"))
    try {
        $repo = "https://github.com/oxfordcontrol/Clarabel.cpp.git"
        $build = Update-GitAt -Url $repo -Dir $root -Ref "v$ver"
        if ((-not $build) -and ((Get-Content $marker -ErrorAction `
                SilentlyContinue) -ne $features)) {
            $build = $true
        }
        if ($build) {
            Set-Location "$root\rust_wrapper"
            cargo build --release --features $features
            if ($LASTEXITCODE -ne 0) { throw "cargo could not build Clarabel" }
            Set-Content -Path $marker -Value $features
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

# HPIPM, and BLASFEO, which it is built on, from their releases, both with
# the generic target (the one of BLASFEO that MSVC builds, with no code in
# assembly) and as static libraries, whose functions have no dllexport for
# a DLL of Windows, into the prefix; HPIPM is built again also when
# BLASFEO changed
function Install-HPIPM
{
    $root = if ($Prefix) { $Prefix } else { "C:\hpipm" }
    # the prefix for CMake, which reads a backslash as an escape
    $cmroot = $root -replace '\\', '/'
    $ver = if ($Version) { $Version } else { Get-DepVersion hpipm }
    $bver = Get-DepVersion blasfeo
    # the generator of the latest Visual Studio, with the toolset of the
    # toolchain, as CMake lists it (e.g., "Visual Studio 17 2022"): the
    # CMake in the PATH, or else the one of that Visual Studio, as a CMake
    # older than a Visual Studio does not know its generator
    $vswhere = Join-Path ${env:ProgramFiles(x86)} `
                         "Microsoft Visual Studio\Installer\vswhere.exe"
    $vs = & $vswhere -latest -products * -property installationVersion
    $vsPath = & $vswhere -latest -products * -property installationPath
    $vsMajor = "$vs".Split('.')[0]
    $cmake = "cmake"
    foreach ($c in @("cmake", (Join-Path $vsPath ("Common7\IDE\" +
            "CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe"))))
    {
        $gen = (& $c --help) -match "Visual Studio $vsMajor \d{4}" |
               Select-Object -First 1
        if ($gen -match "(Visual Studio $vsMajor \d{4})") {
            $cmake = $c
            break
        }
    }
    if (-not $gen) {
        throw "no generator of CMake for Visual Studio $vsMajor"
    }
    $tc = @("-G", $Matches[1], "-A", "x64") + @(Get-TcCmakeArgs $Toolchain)
    $j = if ($Jobs -gt 0) { $Jobs } else { [Environment]::ProcessorCount }
    Write-Host "Installing or updating HPIPM..."
    New-Item -ItemType Directory -Force -Path $root | Out-Null
    $build = $false
    foreach ($p in @(
            @("blasfeo", $bver, @()),
            @("hpipm", $ver,
              @("-DBLASFEO_PATH=$cmroot", "-DHPIPM_TESTING=OFF"))))
    {
        $src = Join-Path $root "$($p[0])-src"
        $repo = "https://github.com/giaf/$($p[0]).git"
        if ((Update-GitAt -Url $repo -Dir $src -Ref $p[1]) -or $build) {
            $build = $true
            $a = @("-S", $src, "-B", "$src\build") + $tc + @(
                "-DCMAKE_INSTALL_PREFIX=$cmroot", "-DTARGET=GENERIC",
                "-DBUILD_SHARED_LIBS=OFF", "-DBLASFEO_EXAMPLES=OFF") + $p[2]
            & $cmake @a
            if ($LASTEXITCODE -ne 0) { throw "cannot configure $($p[0])" }
            & $cmake --build "$src\build" --config Release --parallel $j
            if ($LASTEXITCODE -ne 0) { throw "cannot build $($p[0])" }
            & $cmake --install "$src\build" --config Release
            if ($LASTEXITCODE -ne 0) { throw "cannot install $($p[0])" }
        }
    }
    if ($build) {
        Write-Host "... HPIPM installed successfully."
    } else {
        Write-Host "... HPIPM already at $ver."
    }
    Write-Env HPIPM_ROOT $root
}

# CPLEX from the installer of -CplexInstaller, in the prefix, an
# installation there being used as it is
function Install-CPLEX
{
    $root = if ($Prefix) { $Prefix } else { "C:\IBM\ILOG\CPLEX_Studio" }
    Write-Host "Installing CPLEX..."
    if (Test-Path $root) {
        Write-Host "... CPLEX already installed."
    } elseif (-not $CplexInstaller -or -not (Test-Path $CplexInstaller)) {
        Write-Host ("No installer of CPLEX: download IBM ILOG CPLEX " +
                    "Optimization Studio (e.g., through the IBM Academic " +
                    "Initiative) and install it, or give its installer by " +
                    "-CplexInstaller <file>.")
        exit 3
    } else {
        Start-Process -FilePath $CplexInstaller -Wait
        # the IBM directory moved out of C:\Program Files, so that its path
        # has no spaces, and the CPLEX_Studio<version> of the installer
        # renamed to the prefix
        $ibm = Split-Path (Split-Path $root -Parent) -Parent
        Move-Item -Path "C:\Program Files\IBM" -Destination $ibm
        $studio = Get-ChildItem -Path (Split-Path $root -Parent) -Directory `
                      -Filter "CPLEX_Studio*" | Select-Object -First 1
        Move-Item -Path $studio.FullName -Destination $root `
            -ErrorAction SilentlyContinue
        # the variables (the Path) that the installer set
        Update-EnvironmentVariables `
            -oldPattern "C:\Program Files\IBM\ILOG\$($studio.Name)" `
            -newValue $root
        Write-Host "... CPLEX installed successfully."
    }
    Write-Env CPLEX_ROOT $root
    Write-Env cplex_DIR "$root\cplex"
    Write-Env BINDIR "$root\cplex\bin\x64_win64"
}

Push-Location
try {
    switch ($Backend) {
        "scip" { Install-SCIP }
        "cplex" { Install-CPLEX }
        "mosek" { Install-MOSEK }
        "gurobi" { Install-Gurobi }
        "clarabel" { Install-Clarabel }
        "hpipm" { Install-HPIPM }
        { $_ -in "highs", "daqp", "qpoases", "proxsuite", "piqp", "osqp",
                 "qpmad", "quadprog" } {
            Write-Host "On Windows, $Backend comes from vcpkg."
            exit 3
        }
        { $_ -in "pips", "permon", "pdhcg" } {
            Write-Host "$Backend is not installed on Windows."
            exit 3
        }
        default { throw "unknown backend: '$Backend'" }
    }
} finally {
    Pop-Location
}
