; Inno Setup script: turns the PyInstaller folder into ReticoreStudio-Setup.exe
#define AppVersion GetEnv("STUDIO_VERSION")

[Setup]
AppId={{6B0E3C1A-52E4-4E4B-9C1E-2F7A0F3D9B11}
AppName=Reticore Studio
AppVersion={#AppVersion}
AppPublisher=Zakir Ullah
AppPublisherURL=https://github.com/zakir2022/reticore-studio
AppSupportURL=https://github.com/zakir2022/reticore-studio/issues
VersionInfoCompany=Zakir Ullah
VersionInfoProductName=Reticore Studio
VersionInfoCopyright=Copyright (c) 2026 Zakir Ullah
UninstallDisplayIcon={app}\ReticoreStudio.exe
DefaultDirName={autopf}\Reticore Studio
DefaultGroupName=Reticore Studio
OutputBaseFilename=ReticoreStudio-{#AppVersion}-Windows-Setup
SetupIconFile=icon.ico
Compression=lzma2
SolidCompression=yes
PrivilegesRequired=lowest
CloseApplications=force
PrivilegesRequiredOverridesAllowed=dialog
WizardStyle=modern

[Files]
Source: "..\dist\ReticoreStudio\*"; DestDir: "{app}"; Flags: recursesubdirs ignoreversion

[Icons]
Name: "{group}\Reticore Studio"; Filename: "{app}\ReticoreStudio.exe"
Name: "{group}\Reticore Studio (open in web browser)"; Filename: "{app}\ReticoreStudio.exe"; Parameters: "--browser"
Name: "{group}\Reticore Studio (troubleshooting console)"; Filename: "{app}\ReticoreStudio-debug.exe"; Parameters: "--debug"
Name: "{autodesktop}\Reticore Studio"; Filename: "{app}\ReticoreStudio.exe"; Tasks: desktopicon

[Tasks]
Name: "desktopicon"; Description: "Create a desktop shortcut"; Flags: checkedonce

[InstallDelete]
Type: filesandordirs; Name: "{app}\_internal"

[Run]
Filename: "{app}\ReticoreStudio.exe"; Description: "Start Reticore Studio"; Flags: nowait postinstall skipifsilent
