; Inno Setup script for LibreXRD (CI: iscc /DAppVersion=x.y.z packaging\windows\librexrd.iss)
; Installs the deployed folder dist\LibreXRD (LibreXRD, librexrd-cli, Qt) per user by default.
#ifndef AppVersion
  #define AppVersion "0.0.0"
#endif
#define MinWin "10.0.17763"
#define OutName "LibreXRD-" + AppVersion + "-Windows-x64-Setup"

[Setup]
; own id since 0.1.3: up to 0.1.2 it was LibreXPS's by mistake, and both went into one folder
AppId={{7796EEFA-EF99-44A3-B61F-58FD3B2624C9}
AppName=LibreXRD
AppVersion={#AppVersion}
AppPublisher=C. André Ohlin, Umeå University
AppPublisherURL=https://github.com/ohlincha/librexrd
DefaultDirName={autopf}\LibreXRD
DefaultGroupName=LibreXRD
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
MinVersion={#MinWin}
OutputDir=..\..\dist
OutputBaseFilename={#OutName}
SetupIconFile=..\..\resources\icon.ico
UninstallDisplayIcon={app}\LibreXRD.exe
LicenseFile=..\..\LICENSE
Compression=lzma2
SolidCompression=yes
WizardStyle=modern

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"

; what an older LibreXRD left in LibreXPS's folder
[InstallDelete]
Type: files; Name: "{autopf}\LibreXPS\LibreXRD.exe"
Type: files; Name: "{autopf}\LibreXPS\librexrd-cli.exe"

[Files]
Source: "..\..\dist\LibreXRD\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{group}\LibreXRD"; Filename: "{app}\LibreXRD.exe"
Name: "{autodesktop}\LibreXRD"; Filename: "{app}\LibreXRD.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\LibreXRD.exe"; Description: "Start LibreXRD"; Flags: nowait postinstall skipifsilent
