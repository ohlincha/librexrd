; Inno Setup script for LibreXRD (CI: iscc /DAppVersion=x.y.z packaging\windows\librexrd.iss)
; Installs the deployed folder dist\LibreXRD (LibreXRD, librexrd-cli, Qt) per user by default.
#ifndef AppVersion
  #define AppVersion "0.0.0"
#endif
#define MinWin "10.0.17763"
#define OutName "LibreXRD-" + AppVersion + "-Windows-x64-Setup"

[Setup]
AppId={{EE3F030C-6FC2-4E0D-ACCC-4B417919DC74}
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

[Files]
Source: "..\..\dist\LibreXRD\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{group}\LibreXRD"; Filename: "{app}\LibreXRD.exe"
Name: "{autodesktop}\LibreXRD"; Filename: "{app}\LibreXRD.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\LibreXRD.exe"; Description: "Start LibreXRD"; Flags: nowait postinstall skipifsilent
