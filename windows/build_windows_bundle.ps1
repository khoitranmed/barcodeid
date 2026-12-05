<#
.SYNOPSIS
Builds the Windows package of BarcodeID v1.0 from an exported release tree: BarcodeID-v1.0-windows-x64.zip and the
installer BarcodeID-v1.0-Setup.exe, both from one staged folder.

.DESCRIPTION
    powershell -NoProfile -ExecutionPolicy Bypass -File build_windows_bundle.ps1 `
        -Tree <exported tree> -OutDir <output folder> -BuildPython <python.exe 3.11 with pip> `
        -Iscc <ISCC.exe of Inno Setup 7.1.1> [-PythonZip <file>] [-InnoInstaller <innosetup-7.1.1-x64.exe>]

-Iscc is the command-line compiler of Inno Setup 7.1.1 ($InnoVersion), installed for the current user from the
installer whose name and SHA-256 are pinned below (official download: the release of jrsoftware/issrc on GitHub that
jrsoftware.org links to; Authenticode signer Pyrsys B.V.). windows/BarcodeID.iss refuses any other compiler version.
-InnoInstaller, if given, is checked against that SHA-256 (a check of the copy that was installed).

-Tree is a folder written by release/export_release_tree.py; every file is checked against its RELEASE_TREE.json
before use. -BuildPython is only a tool: its pip downloads the wheels into the package (--target); nothing is
installed into it. -PythonZip is an already downloaded copy of the Python embeddable package; without it the file is
downloaded from python.org. Either way its SHA-256 must equal the value pinned below, or the build stops.
The package holds no .pyc files: at run time the launcher has Python write its byte code under
%LOCALAPPDATA%\BarcodeID\pycache, so the program folder is never written to.

Package layout (root folder BarcodeID-v1.0-windows-x64): only three items.
    BarcodeID.bat, README.txt     copies of windows/BarcodeID.bat and windows/README.txt of the tree
    app\                          everything else:
        python\                   Python embeddable package + the libraries of src/requirements.lock
        src\, examples\           the files of the tree that the app needs at run time ($RunTimeFiles below)
        windows\                  launch_barcodeid.py and barcodeid.ico
        LICENSE, THIRD_PARTY_LICENSES\
The rest of the tree (sources of the documentation, tests, Docker and packaging files) is not in the package: the
full source is in the repository. The build prints that list.

Libraries: src/requirements.lock with --require-hashes, binary wheels for win_amd64 / CPython 3.11 only. Left out
after install, because the app never loads them (checked by running the whole app on the cut package): pydeck and
its Jupyter extension (share\), the pyarrow modules other than lib and _compute (flight, dataset, parquet, acero,
substrait, file systems, ORC, CSV, JSON, feather, test helpers) with their DLLs, static .lib files, C headers and
Cython sources, test suites, type stubs (.pyi), documentation and example folders (numpy\doc, streamlit\.agents),
the console-script launchers of pip (bin\) and
__pycache__ folders. THIRD_PARTY_LICENSES lists what remains.
Output: <OutDir>\BarcodeID-v1.0-windows-x64.zip, <OutDir>\BarcodeID-v1.0-Setup.exe, each with a .sha256 file beside
it. Zip entries are in ordinal path order with one fixed timestamp. The build stops when a relative path in the
package (root folder included) is longer than 180 characters.
#>
param(
    [Parameter(Mandatory = $true)][string]$Tree,
    [Parameter(Mandatory = $true)][string]$OutDir,
    [Parameter(Mandatory = $true)][string]$BuildPython,
    [Parameter(Mandatory = $true)][string]$Iscc,
    [string]$PythonZip = '',
    [string]$InnoInstaller = ''
)
$ErrorActionPreference = 'Stop'
Set-StrictMode -Version 2
Add-Type -AssemblyName System.IO.Compression, System.IO.Compression.FileSystem

$Name = 'BarcodeID-v1.0-windows-x64'
$PyZipName = 'python-3.11.9-embed-amd64.zip'
$PyZipSha256 = '009d6bf7e3b2ddca3d784fa09f90fe54336d5b60f0e0f305c37f400bf83cfd3b'
$PyZipUrl = 'https://www.python.org/ftp/python/3.11.9/python-3.11.9-embed-amd64.zip'
$InnoVersion = '7.1.1'
$InnoInstallerName = 'innosetup-7.1.1-x64.exe'
$InnoInstallerSha256 = '8a5a6711c3766a6e5fb74f280ba0e3551e719ce94538d901fdbd1f8f9920b3f0'
$SetupName = 'BarcodeID-v1.0-Setup'
$PyTag = @('--python-version', '3.11', '--implementation', 'cp', '--abi', 'cp311', '--platform', 'win_amd64')
$MaxRelativePath = 180
$EntryTime = New-Object DateTimeOffset 2026, 12, 1, 0, 0, 0, ([TimeSpan]::Zero)
$Utf8 = New-Object System.Text.UTF8Encoding $false
# Files of the tree that go into app\ (regular expressions on the tree path); everything else stays out.
$RunTimeFiles = @('^LICENSE$', '^examples/', '^src/app\.py$', '^src/barcodeid_engine\.py$', '^src/db_[a-z_]+\.py$',
                  '^src/barcodeid/[^/]+\.py$', '^src/data/', '^src/\.streamlit/', '^windows/launch_barcodeid\.py$',
                  '^windows/barcodeid\.ico$')
# pyarrow: the extension modules the app loads (pyarrow.lib, pyarrow._compute) and the DLLs they need.
$PyarrowKeep = @('lib.cp311-win_amd64.pyd', '_compute.cp311-win_amd64.pyd', 'arrow.dll', 'arrow_compute.dll',
                 'arrow_python.dll')

function Get-Sha256([string]$Path) {
    $sha = [System.Security.Cryptography.SHA256]::Create()
    $stream = [System.IO.File]::OpenRead($Path)
    try { return ([BitConverter]::ToString($sha.ComputeHash($stream)) -replace '-', '').ToLowerInvariant() }
    finally { $stream.Dispose(); $sha.Dispose() }
}

function Get-RelativeFiles([string]$Root) {
    $full = (Resolve-Path -LiteralPath $Root).Path.TrimEnd('\')
    [string[]]$rels = @(Get-ChildItem -LiteralPath $full -Recurse -File -Force |
        ForEach-Object { $_.FullName.Substring($full.Length + 1).Replace('\', '/') })
    [Array]::Sort($rels, [StringComparer]::Ordinal)
    return $rels
}

function Remove-Items([string]$What, [object[]]$Items) {
    # Remove files and folders; print what it saves (files, MB)
    $files = 0; $bytes = 0
    foreach ($item in $Items) {
        if (-not (Test-Path -LiteralPath $item)) { continue }
        $all = @(if ((Get-Item -LiteralPath $item).PSIsContainer) { Get-ChildItem -LiteralPath $item -Recurse -File -Force }
                 else { Get-Item -LiteralPath $item })
        $files += $all.Count
        if ($all.Count) { $bytes += ($all | Measure-Object Length -Sum).Sum }
        Remove-Item -LiteralPath $item -Recurse -Force
    }
    Write-Host ("[build] left out {0}: {1} files, {2:N1} MB" -f $What, $files, ($bytes / 1MB))
}

function Fail([string]$Message) { throw "[build] $Message" }

# 1. The exported tree, file by file against RELEASE_TREE.json.
$Tree = (Resolve-Path -LiteralPath $Tree).Path.TrimEnd('\')
$recordPath = Join-Path $Tree 'RELEASE_TREE.json'
if (-not (Test-Path -LiteralPath $recordPath)) { Fail "$Tree has no RELEASE_TREE.json: not an exported tree" }
$record = [System.IO.File]::ReadAllText($recordPath, $Utf8) | ConvertFrom-Json
[string[]]$listed = @($record.files.PSObject.Properties | ForEach-Object { $_.Name })
[Array]::Sort($listed, [StringComparer]::Ordinal)
$present = @(Get-RelativeFiles $Tree | Where-Object { $_ -ne 'RELEASE_TREE.json' })
if (Compare-Object $listed $present -CaseSensitive) { Fail 'the files of the tree differ from RELEASE_TREE.json' }
foreach ($rel in $listed) {
    if ((Get-Sha256 (Join-Path $Tree $rel)) -ne $record.files.$rel) { Fail "$rel differs from RELEASE_TREE.json" }
}
foreach ($need in @('src/requirements.lock', 'windows/BarcodeID.bat', 'windows/README.txt', 'LICENSE',
                    'windows/launch_barcodeid.py', 'windows/barcodeid.ico', 'examples/smoke_queries.fasta',
                    'windows/BarcodeID.iss')) {
    if ($listed -notcontains $need) { Fail "the tree has no $need" }
}
# The installer compiler: Inno Setup, from the pinned installer (checked when given), compiler file present.
if ($InnoInstaller -and (Get-Sha256 $InnoInstaller) -ne $InnoInstallerSha256) {
    Fail "$InnoInstaller is not $InnoInstallerName (SHA-256 $InnoInstallerSha256)"
}
if (-not (Test-Path -LiteralPath $Iscc)) { Fail "no Inno Setup compiler at $Iscc" }
$inApp = @($listed | Where-Object { $rel = $_; @($RunTimeFiles | Where-Object { $rel -match $_ }).Count -gt 0 })
$outOfApp = @($listed | Where-Object { $inApp -notcontains $_ })
Write-Host "[build] tree $($record.commit.Substring(0, 12)): $($listed.Count) files match RELEASE_TREE.json; $($inApp.Count) go into app\"
Write-Host "[build] not in the package ($($outOfApp.Count) files; BarcodeID.bat and README.txt of windows\ go to the root): $($outOfApp -join ', ')"

# 2. Output folder and staging folder (short name: the deepest library paths are long).
New-Item -ItemType Directory -Force -Path $OutDir | Out-Null
$OutDir = (Resolve-Path -LiteralPath $OutDir).Path.TrimEnd('\')
$zipPath = Join-Path $OutDir "$Name.zip"
$setupPath = Join-Path $OutDir "$SetupName.exe"
$stage = Join-Path $OutDir '_s'
foreach ($p in @($zipPath, "$zipPath.sha256", $setupPath, "$setupPath.sha256", $stage)) {
    if (Test-Path -LiteralPath $p) { Fail "$p exists already" }
}
$app = Join-Path $stage 'app'
New-Item -ItemType Directory -Path $app | Out-Null

# 3. Python embeddable package, checked against the pinned SHA-256.
if (-not $PythonZip) {
    $PythonZip = Join-Path $stage $PyZipName
    Write-Host "[build] downloading $PyZipUrl"
    [Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12
    (New-Object System.Net.WebClient).DownloadFile($PyZipUrl, $PythonZip)
}
$got = Get-Sha256 $PythonZip
if ($got -ne $PyZipSha256) { Fail "$PythonZip has SHA-256 $got, expected $PyZipSha256" }
$python = Join-Path $app 'python'
[System.IO.Compression.ZipFile]::ExtractToDirectory($PythonZip, $python)
if ($PythonZip -eq (Join-Path $stage $PyZipName)) { Remove-Item -LiteralPath $PythonZip }
# Only the package's own folders on sys.path; no "import site", so no user site-packages folder is ever read.
[System.IO.File]::WriteAllText((Join-Path $python 'python311._pth'), "python311.zip`n.`nLib\site-packages`n", $Utf8)
Write-Host "[build] Python embeddable package $PyZipName (SHA-256 ok)"

# 4. Libraries of the lock: hashed, binary wheels for win_amd64 / CPython 3.11, into the package only.
$site = Join-Path $python 'Lib\site-packages'
$lock = Join-Path $Tree 'src\requirements.lock'
$pipArgs = @('-m', 'pip', 'install', '--disable-pip-version-check', '--no-warn-script-location', '--no-compile',
             '--no-deps', '--require-hashes', '--only-binary=:all:') + $PyTag + @('--target', $site, '-r', $lock)
& $BuildPython @pipArgs
if ($LASTEXITCODE -ne 0) { Fail "pip install from $lock failed ($LASTEXITCODE)" }

# 5. What the app never loads. Each step prints what it saves.
$bin = Join-Path $site 'bin'
Remove-Items 'console-script launchers of pip (bin\)' @($bin)
# pip lists those launchers in RECORD with a hash that changes at every install; drop the lines with the files.
foreach ($recordFile in (Get-ChildItem -LiteralPath $site -Directory -Filter '*.dist-info' |
                         ForEach-Object { Join-Path $_.FullName 'RECORD' } | Where-Object { Test-Path -LiteralPath $_ })) {
    $lines = [System.IO.File]::ReadAllText($recordFile, $Utf8) -split "`n"
    $kept = @($lines | Where-Object { $_ -notlike '../../bin/*' })
    if ($kept.Count -ne $lines.Count) { [System.IO.File]::WriteAllText($recordFile, ($kept -join "`n"), $Utf8) }
}
Remove-Items 'a. pydeck and its Jupyter extension (share\)' (@((Join-Path $site 'pydeck'), (Join-Path $site 'share')) +
    @(Get-ChildItem -LiteralPath $site -Directory -Filter 'pydeck-*.dist-info' | ForEach-Object { $_.FullName }))
$pyarrow = Join-Path $site 'pyarrow'
Remove-Items 'b. pyarrow modules and DLLs the app does not load, .lib files, headers, Cython sources' (
    @(Get-ChildItem -LiteralPath $pyarrow -File | Where-Object {
        ($_.Extension -in @('.pyd', '.dll') -and $PyarrowKeep -notcontains $_.Name) -or
        $_.Extension -in @('.lib', '.pyx', '.pxd', '.pxi', '.h', '.cc') } | ForEach-Object { $_.FullName }) +
    @(@('include', 'includes', 'src') | ForEach-Object { Join-Path $pyarrow $_ }))
Remove-Items 'c. test suites, type stubs (.pyi), C headers, documentation and examples, static .lib files' (
    @(Get-ChildItem -LiteralPath $site -Recurse -Directory | Where-Object { $_.Name -eq 'tests' -and
        $_.FullName.Substring($site.Length) -notmatch '\\tests\\' } | ForEach-Object { $_.FullName }) +
    @((Join-Path $site 'numpy\_core\include'), (Join-Path $site 'numpy\doc'),
      (Join-Path $site 'streamlit\.agents')) +        # documents and example apps for the `streamlit skills` command
    @(Get-ChildItem -LiteralPath $site -Recurse -File | Where-Object { $_.Extension -in @('.pyi', '.lib', '.pxd') } |
      ForEach-Object { $_.FullName }))
foreach ($tool in @('pip', 'setuptools', 'wheel')) {
    if (Test-Path -LiteralPath (Join-Path $site $tool)) { Fail "$tool is in the package: it must not be" }
}

# 6. Licences: Python's, then every distribution still in the package; PACKAGES.txt lists them all.
$licences = Join-Path $app 'THIRD_PARTY_LICENSES'
$pyLicence = Join-Path $licences 'python-3.11.9'
New-Item -ItemType Directory -Force -Path $pyLicence | Out-Null
Copy-Item -LiteralPath (Join-Path $python 'LICENSE.txt') -Destination (Join-Path $pyLicence 'LICENSE.txt')
$summary = New-Object System.Collections.Generic.List[string]
$summary.Add('Third-party software in this package, with the licence each declares and the licence files copied here.')
$summary.Add('')
$summary.Add('python 3.11.9: PSF-2.0 (python-3.11.9/LICENSE.txt)')
$noFile = @()
foreach ($dist in (Get-ChildItem -LiteralPath $site -Directory -Filter '*.dist-info' | Sort-Object Name)) {
    $id = $dist.Name.Substring(0, $dist.Name.Length - '.dist-info'.Length)
    $meta = [System.IO.File]::ReadAllLines((Join-Path $dist.FullName 'METADATA'), $Utf8)
    $expr = @($meta | Where-Object { $_ -match '^License-Expression: ' } | Select-Object -First 1)
    if (-not $expr) { $expr = @($meta | Where-Object { $_ -match '^License: ' } | Select-Object -First 1) }
    $classifiers = @($meta | Where-Object { $_ -match '^Classifier: License :: ' } |
                     ForEach-Object { ($_ -replace '^Classifier: License :: (OSI Approved :: )?', '').Trim() })
    $declared = if ($expr) { ($expr[0] -replace '^License(-Expression)?: ', '').Trim() }
                elseif ($classifiers.Count) { $classifiers -join '; ' } else { 'not declared' }
    $files = @(Get-ChildItem -LiteralPath $dist.FullName -Recurse -File | Where-Object {
        $_.FullName.Substring($dist.FullName.Length + 1) -match '^licenses\\' -or $_.Name -match '^(LICEN[CS]E|COPYING|NOTICE|AUTHORS)' })
    $copied = @()
    foreach ($f in $files) {
        $rel = $f.FullName.Substring($dist.FullName.Length + 1)
        $dest = Join-Path (Join-Path $licences $id) $rel
        New-Item -ItemType Directory -Force -Path (Split-Path $dest) | Out-Null
        Copy-Item -LiteralPath $f.FullName -Destination $dest
        $copied += "$id/$($rel.Replace('\', '/'))"
    }
    if ($copied.Count -eq 0) {
        $noFile += $id
        $summary.Add("${id}: $declared (the wheel ships no licence file; the licence text is the one its metadata names)")
    } else {
        $summary.Add("${id}: $declared ($($copied -join ', '))")
    }
}
[System.IO.File]::WriteAllText((Join-Path $licences 'PACKAGES.txt'), (($summary -join "`n") + "`n"), $Utf8)
if ($noFile.Count) { Write-Host "[build] no licence file in the wheel of: $($noFile -join ', ') (see PACKAGES.txt)" }

# 7. The run-time files of the tree into app\, the two root files beside it.
foreach ($rel in $inApp) {
    $dest = Join-Path $app $rel.Replace('/', '\')
    New-Item -ItemType Directory -Force -Path (Split-Path $dest) | Out-Null
    Copy-Item -LiteralPath (Join-Path $Tree $rel) -Destination $dest
}
Copy-Item -LiteralPath (Join-Path $Tree 'windows\BarcodeID.bat') -Destination (Join-Path $stage 'BarcodeID.bat')
Copy-Item -LiteralPath (Join-Path $Tree 'windows\README.txt') -Destination (Join-Path $stage 'README.txt')

# 8. No byte code in the package: the launcher has Python write it under %LOCALAPPDATA%\BarcodeID\pycache.
Get-ChildItem -LiteralPath $stage -Recurse -Directory -Filter '__pycache__' | Remove-Item -Recurse -Force

# 9. Checks: three items at the root, no workspace, no byte code, no path longer than the limit.
$root = @(Get-ChildItem -LiteralPath $stage -Force | ForEach-Object { $_.Name } | Sort-Object)
if (($root -join '|') -ne 'app|BarcodeID.bat|README.txt') { Fail "the package root holds $($root -join ', ')" }
if (Test-Path -LiteralPath (Join-Path $app 'src\workspace')) { Fail 'src\workspace must not be in the package' }
if (@(Get-ChildItem -LiteralPath $stage -Recurse -File -Filter '*.pyc').Count) { Fail '.pyc files must not be in the package' }
$all = @(Get-RelativeFiles $stage)
$longest = $all | Sort-Object { $_.Length } -Descending | Select-Object -First 1
$longestLength = $Name.Length + 1 + $longest.Length
Write-Host "[build] longest relative path ($longestLength characters): $Name/$longest"
if ($longestLength -gt $MaxRelativePath) { Fail "a relative path is longer than $MaxRelativePath characters" }

# 10. Zip, then its SHA-256.
$bytes = 0
$zipStream = [System.IO.File]::Open($zipPath, [System.IO.FileMode]::CreateNew)
$zip = New-Object System.IO.Compression.ZipArchive($zipStream, [System.IO.Compression.ZipArchiveMode]::Create)
try {
    foreach ($rel in $all) {
        $entry = $zip.CreateEntry("$Name/$rel", [System.IO.Compression.CompressionLevel]::Optimal)
        $entry.LastWriteTime = $EntryTime
        $source = [System.IO.File]::OpenRead((Join-Path $stage $rel.Replace('/', '\')))
        $target = $entry.Open()
        try { $source.CopyTo($target); $bytes += $source.Length } finally { $target.Dispose(); $source.Dispose() }
    }
} finally { $zip.Dispose(); $zipStream.Dispose() }
$zipSha = Get-Sha256 $zipPath
[System.IO.File]::WriteAllText("$zipPath.sha256", "$zipSha  $Name.zip`n", $Utf8)
Write-Host ("[build] {0}: {1} files, {2:N1} MB unpacked, {3:N1} MB zipped" -f "$Name.zip", $all.Count, ($bytes / 1MB),
            ((Get-Item -LiteralPath $zipPath).Length / 1MB))
Write-Host "[build] SHA-256 $zipSha"

# 11. The installer, from the same staged folder (windows/BarcodeID.iss of the tree; Inno Setup $InnoVersion).
# The installer refuses a folder so long that a file, or the byte code of a .py file, would pass 259 characters; it needs
# the longest relative path of a file and of a .py file below the installation folder (the staged folder).
$maxRelFile = ($all | ForEach-Object { $_.Length } | Measure-Object -Maximum).Maximum
$maxRelPy = ($all | Where-Object { $_.EndsWith('.py') } | ForEach-Object { $_.Length } | Measure-Object -Maximum).Maximum
Write-Host "[build] longest relative path below the installation folder: $maxRelFile characters (a .py file: $maxRelPy)"
& $Iscc /Q "/DPackageDir=$stage" "/DOutputDir=$OutDir" "/DMaxRelFile=$maxRelFile" "/DMaxRelPy=$maxRelPy" (Join-Path $Tree 'windows\BarcodeID.iss')
if ($LASTEXITCODE -ne 0) { Fail "Inno Setup could not build the installer ($LASTEXITCODE)" }
$setupSha = Get-Sha256 $setupPath
[System.IO.File]::WriteAllText("$setupPath.sha256", "$setupSha  $SetupName.exe`n", $Utf8)
Remove-Item -LiteralPath $stage -Recurse -Force
Write-Host ("[build] {0}.exe: {1:N1} MB; SHA-256 {2}" -f $SetupName, ((Get-Item -LiteralPath $setupPath).Length / 1MB), $setupSha)
