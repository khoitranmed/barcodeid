; BarcodeID v1.0 for Windows: the installer, compiled with Inno Setup 7.1.1 by windows/build_windows_bundle.ps1 from
; the same staged folder that becomes BarcodeID-v1.0-windows-x64.zip:
;     ISCC.exe /DPackageDir=<staged package folder> /DOutputDir=<folder> /DMaxRelFile=<n> /DMaxRelPy=<n> BarcodeID.iss
; Installs for the current user only, without administrator rights, into a folder the user chooses at the first
; installation (by default %LOCALAPPDATA%\Programs\BarcodeID); a later installation finds the folder of the one there is
; (same AppId) and goes there without showing the folder page, so there is never a second program folder. To move
; BarcodeID, uninstall it and install it again. The installed files are exactly the files of the zip (BarcodeID.bat,
; README.txt, app\). Pages: the folder (first installation only), one choice (a desktop shortcut), the copy, and a last
; page that can start BarcodeID.
; The folder must be writable by the user, and short enough that no path stays above 259 characters: an installed file
; is <folder>\<relative path> (MaxRelFile: the longest relative path of a file in the package), and the byte code of a
; .py file is %LOCALAPPDATA%\BarcodeID\pycache + <folder without its drive> + \<relative path> with .cpython-311.pyc
; instead of .py (MaxRelPy: the longest relative path of a .py file). The build script measures both.

#if Ver != EncodeVer(7, 1, 1)
  #error This script is built with Inno Setup 7.1.1 (the version pinned in build_windows_bundle.ps1)
#endif
#ifndef PackageDir
  #error Give the staged package folder: ISCC /DPackageDir=<folder>
#endif
#ifndef OutputDir
  #define OutputDir "."
#endif
#ifndef MaxRelFile
  #error Give the longest relative file path of the package: ISCC /DMaxRelFile=<n> (build_windows_bundle.ps1 does)
#endif
#ifndef MaxRelPy
  #error Give the longest relative path of a .py file of the package: ISCC /DMaxRelPy=<n>
#endif

[Setup]
; The identity of the application for Windows (uninstall entry, upgrades): never change it.
AppId={{6C1F3B7E-2A94-4D5B-9E07-3B8D2C51A6F4}
AppName=BarcodeID
AppVersion=1.0
AppVerName=BarcodeID 1.0
AppPublisher=Tran Tuan Khoi
VersionInfoVersion=1.0.0.0
VersionInfoProductName=BarcodeID
PrivilegesRequired=lowest
DefaultDirName={autopf}\BarcodeID
DisableWelcomePage=yes
; The folder page only at the first installation; afterwards the folder of the installation there is.
DisableDirPage=auto
UsePreviousAppDir=yes
DisableProgramGroupPage=yes
DisableReadyPage=yes
WizardStyle=modern
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
OutputDir={#OutputDir}
OutputBaseFilename=BarcodeID-v1.0-Setup
Compression=lzma2
SolidCompression=yes
SetupIconFile={#PackageDir}\app\windows\barcodeid.ico
UninstallDisplayIcon={app}\app\windows\barcodeid.ico
UninstallDisplayName=BarcodeID
; The launcher holds this mutex while BarcodeID runs: setup and uninstall ask to close BarcodeID first.
AppMutex=BarcodeIDRunning
CloseApplications=no
; Setup holds this mutex while it runs: the uninstaller does not start meanwhile (InitializeUninstall), and a second
; Setup asks to close the first one.
SetupMutex=BarcodeIDSetup

[Languages]
Name: "english"; MessagesFile: "compiler:Default.isl"

[Tasks]
Name: "desktopicon"; Description: "Create a desktop shortcut"

[InstallDelete]
; Before the copy: the program files of an earlier installation and the byte code compiled for them.
Type: filesandordirs; Name: "{app}\app"
Type: filesandordirs; Name: "{localappdata}\BarcodeID\pycache"

[Files]
Source: "{#PackageDir}\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{autoprograms}\BarcodeID"; Filename: "{app}\app\python\pythonw.exe"; Parameters: """{app}\app\windows\launch_barcodeid.py"""; WorkingDir: "{app}\app"; IconFilename: "{app}\app\windows\barcodeid.ico"
Name: "{autodesktop}\BarcodeID"; Filename: "{app}\app\python\pythonw.exe"; Parameters: """{app}\app\windows\launch_barcodeid.py"""; WorkingDir: "{app}\app"; IconFilename: "{app}\app\windows\barcodeid.ico"; Tasks: desktopicon

[Run]
; Byte code compiled once into %LOCALAPPDATA%\BarcodeID\pycache, so the first start compiles nothing. If it fails, the
; installation still succeeds: BarcodeID then compiles on its first start.
Filename: "{app}\app\python\pythonw.exe"; Parameters: """{app}\app\windows\launch_barcodeid.py"" --precompile"; WorkingDir: "{app}\app"; StatusMsg: "Preparing BarcodeID..."; Flags: runhidden waituntilterminated
Filename: "{app}\app\python\pythonw.exe"; Parameters: """{app}\app\windows\launch_barcodeid.py"""; WorkingDir: "{app}\app"; Description: "Launch BarcodeID"; Flags: postinstall nowait skipifsilent

[UninstallDelete]
; Always removed with the program: the Edge and Chrome profiles of the BarcodeID window, the logs and the byte code.
Type: filesandordirs; Name: "{localappdata}\BarcodeID\edge"
Type: filesandordirs; Name: "{localappdata}\BarcodeID\chrome"
Type: filesandordirs; Name: "{localappdata}\BarcodeID\logs"
Type: filesandordirs; Name: "{localappdata}\BarcodeID\pycache"

[Code]
const
  MaxPathLength = 259;
  SetupRunning = 'BarcodeIDSetup';          { held by Setup (SetupMutex) }
  UninstallRunning = 'BarcodeIDUninstall';  { held by the uninstaller from its start until its process ends }

{ Setup and the uninstaller never run at the same time: one of them changing the files and the uninstall entry while
  the other one is still open could leave a program folder without an uninstall entry. }
function InitializeSetup(): Boolean;
begin
  Result := True;
  if CheckForMutexes(UninstallRunning) then
  begin
    SuppressibleMsgBox('BarcodeID is still being removed. Close the uninstaller, then run Setup again.', mbError, MB_OK, IDOK);
    Result := False;
  end;
end;

function InitializeUninstall(): Boolean;
begin
  Result := True;
  if CheckForMutexes(SetupRunning) then
  begin
    SuppressibleMsgBox('BarcodeID Setup is running. Close Setup, then uninstall BarcodeID again.', mbError, MB_OK, IDOK);
    Result := False;
  end
  else
    CreateMutex(UninstallRunning);
end;

{ The longest folder path that keeps every installed file and every byte code file within MaxPathLength. }
function FolderLimit(): Integer;
var
  ByFile, ByByteCode: Integer;
begin
  ByFile := MaxPathLength - 1 - {#MaxRelFile};
  ByByteCode := MaxPathLength - Length(ExpandConstant('{localappdata}\BarcodeID\pycache')) + 2 - 1 - {#MaxRelPy} - 13;
  if ByByteCode < ByFile then
    Result := ByByteCode
  else
    Result := ByFile;
end;

{ Whether the user can write there: a test file in the folder, or in the nearest folder above it that exists. }
function FolderWritable(Dir: String): Boolean;
var
  Existing, Probe: String;
begin
  Existing := RemoveBackslashUnlessRoot(Dir);
  while (not DirExists(Existing)) and (ExtractFileDir(Existing) <> Existing) and (ExtractFileDir(Existing) <> '') do
    Existing := ExtractFileDir(Existing);
  Result := False;
  if DirExists(Existing) then
  begin
    Probe := AddBackslash(Existing) + 'BarcodeID-write-test.tmp';
    Result := SaveStringToFile(Probe, 'BarcodeID', False);
    if Result then
      DeleteFile(Probe);
  end;
end;

function NextButtonClick(CurPageID: Integer): Boolean;
var
  Dir: String;
  Limit: Integer;
begin
  Result := True;
  if CurPageID = wpSelectDir then
  begin
    Dir := RemoveBackslashUnlessRoot(WizardDirValue);
    Limit := FolderLimit();
    if Length(Dir) > Limit then
    begin
      SuppressibleMsgBox(Format('This folder path is too long: it has %d characters, and BarcodeID needs a folder path ' +
        'of at most %d characters so that no installed file has a path longer than Windows allows. Choose a shorter ' +
        'folder.', [Length(Dir), Limit]), mbError, MB_OK, IDOK);
      Result := False;
    end
    else if not FolderWritable(Dir) then
    begin
      SuppressibleMsgBox('BarcodeID cannot be installed in this folder: your account cannot write to it. Choose a ' +
        'folder in your own user folder, such as the one proposed at first.', mbError, MB_OK, IDOK);
      Result := False;
    end;
  end;
end;

procedure CurUninstallStepChanged(CurUninstallStep: TUninstallStep);
var
  Workspace: String;
begin
  if CurUninstallStep = usPostUninstall then
  begin
    Workspace := ExpandConstant('{localappdata}\BarcodeID\workspace');
    { Results and reference databases stay unless the user says otherwise; a silent uninstall keeps them. }
    if DirExists(Workspace) and (not UninstallSilent) then
      if MsgBox('Also delete your results and reference databases?', mbConfirmation, MB_YESNO or MB_DEFBUTTON2) = IDYES then
        DelTree(Workspace, True, True, True);
    RemoveDir(ExpandConstant('{localappdata}\BarcodeID'));
  end;
end;
