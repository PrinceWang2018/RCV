; Inno Setup script for the RCV Windows installer (built by packaging\build_windows.ps1).
;   Inputs: dist\RCV (PyInstaller one-folder build) and build\docs_html (python packaging\make_docs.py build\docs_html).
#ifndef AppVersion
  #define AppVersion "0.7.7"
#endif

[Setup]
AppId={{A7D1F3C2-5B8E-4F0A-9C61-2E4D7B9A0C35}
AppName=RCV - RNA Conformation Viewer
AppVersion={#AppVersion}
AppVerName=RCV {#AppVersion}
AppPublisher=Zixiang Wang
AppPublisherURL=https://www.rnaconfviewer.com/
AppSupportURL=https://github.com/PrinceWang2018/RCV/issues
AppContact=princewang2018@gmail.com
AppCopyright=Copyright (C) 2026 Zixiang Wang
VersionInfoVersion={#AppVersion}
VersionInfoDescription=RCV - RNA Conformation Viewer setup
DefaultDirName={autopf}\RCV
DefaultGroupName=RCV
OutputDir=..\..\dist\installer
OutputBaseFilename=RCV-{#AppVersion}-Windows-x64-Setup
SetupIconFile=..\icons\rcv.ico
UninstallDisplayIcon={app}\RCV.exe
UninstallDisplayName=RCV {#AppVersion} - RNA Conformation Viewer
LicenseFile=..\..\LICENSE
Compression=lzma2/ultra64
SolidCompression=yes
LZMAUseSeparateProcess=yes
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
PrivilegesRequiredOverridesAllowed=dialog
WizardStyle=modern
ChangesAssociations=yes
ShowLanguageDialog=auto

; The installer follows the Windows display language when a translation exists (RCV itself has its own
; language setting with more languages, including Chinese).
[Languages]
Name: "en"; MessagesFile: "compiler:Default.isl"
Name: "de"; MessagesFile: "compiler:Languages\German.isl"
Name: "es"; MessagesFile: "compiler:Languages\Spanish.isl"
Name: "fr"; MessagesFile: "compiler:Languages\French.isl"
Name: "it"; MessagesFile: "compiler:Languages\Italian.isl"
Name: "ja"; MessagesFile: "compiler:Languages\Japanese.isl"
Name: "ko"; MessagesFile: "compiler:Languages\Korean.isl"
Name: "ptbr"; MessagesFile: "compiler:Languages\BrazilianPortuguese.isl"
Name: "ru"; MessagesFile: "compiler:Languages\Russian.isl"

[CustomMessages]
en.FileTypes=File types:
en.AssocRcv=Open .rcv files with RCV
en.AssocStruct=Open structure files (.pdb, .cif, .mmcif, .ent) with RCV
en.UserGuide=RCV User Guide
en.Demo=RCV with demo ensembles
en.WhatsNew=What is new in RCV
en.PluginGuide=RCV Plugin Developer Guide
de.FileTypes=Dateitypen:
de.AssocRcv=.rcv-Dateien mit RCV öffnen
de.AssocStruct=Strukturdateien (.pdb, .cif, .mmcif, .ent) mit RCV öffnen
de.UserGuide=RCV-Benutzerhandbuch
de.Demo=RCV mit Demo-Ensembles
de.WhatsNew=Neu in RCV
de.PluginGuide=RCV-Plugin-Entwicklerhandbuch
es.FileTypes=Tipos de archivo:
es.AssocRcv=Abrir los archivos .rcv con RCV
es.AssocStruct=Abrir los archivos de estructura (.pdb, .cif, .mmcif, .ent) con RCV
es.UserGuide=Guía del usuario de RCV
es.Demo=RCV con conjuntos de demostración
es.WhatsNew=Novedades de RCV
es.PluginGuide=Guía para desarrollar complementos de RCV
fr.FileTypes=Types de fichiers :
fr.AssocRcv=Ouvrir les fichiers .rcv avec RCV
fr.AssocStruct=Ouvrir les fichiers de structure (.pdb, .cif, .mmcif, .ent) avec RCV
fr.UserGuide=Guide de l'utilisateur de RCV
fr.Demo=RCV avec les ensembles de démonstration
fr.WhatsNew=Nouveautés de RCV
fr.PluginGuide=Guide du développeur d'extensions RCV
it.FileTypes=Tipi di file:
it.AssocRcv=Apri i file .rcv con RCV
it.AssocStruct=Apri i file di struttura (.pdb, .cif, .mmcif, .ent) con RCV
it.UserGuide=Guida utente di RCV
it.Demo=RCV con gli ensemble dimostrativi
it.WhatsNew=Novità di RCV
it.PluginGuide=Guida per sviluppatori di plugin RCV
ja.FileTypes=ファイルの種類:
ja.AssocRcv=.rcv ファイルを RCV で開く
ja.AssocStruct=構造ファイル (.pdb, .cif, .mmcif, .ent) を RCV で開く
ja.UserGuide=RCV ユーザーガイド
ja.Demo=RCV（デモアンサンブル付き）
ja.WhatsNew=RCV の新機能
ja.PluginGuide=RCV プラグイン開発ガイド
ko.FileTypes=파일 형식:
ko.AssocRcv=.rcv 파일을 RCV로 열기
ko.AssocStruct=구조 파일(.pdb, .cif, .mmcif, .ent)을 RCV로 열기
ko.UserGuide=RCV 사용자 가이드
ko.Demo=RCV (데모 앙상블 포함)
ko.WhatsNew=RCV의 새로운 기능
ko.PluginGuide=RCV 플러그인 개발자 가이드
ptbr.FileTypes=Tipos de arquivo:
ptbr.AssocRcv=Abrir arquivos .rcv com o RCV
ptbr.AssocStruct=Abrir arquivos de estrutura (.pdb, .cif, .mmcif, .ent) com o RCV
ptbr.UserGuide=Guia do usuário do RCV
ptbr.Demo=RCV com conjuntos de demonstração
ptbr.WhatsNew=Novidades do RCV
ptbr.PluginGuide=Guia do desenvolvedor de plug-ins do RCV
ru.FileTypes=Типы файлов:
ru.AssocRcv=Открывать файлы .rcv в RCV
ru.AssocStruct=Открывать файлы структур (.pdb, .cif, .mmcif, .ent) в RCV
ru.UserGuide=Руководство пользователя RCV
ru.Demo=RCV с демонстрационными ансамблями
ru.WhatsNew=Что нового в RCV
ru.PluginGuide=Руководство разработчика плагинов RCV

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"
Name: "assoc"; Description: "{cm:AssocRcv}"; GroupDescription: "{cm:FileTypes}"
; structure files open in RCV by default as well (0.7.7); both boxes are ticked unless the user clears them
Name: "assocstruct"; Description: "{cm:AssocStruct}"; GroupDescription: "{cm:FileTypes}"

[Files]
Source: "..\..\dist\RCV\*"; DestDir: "{app}"; Flags: recursesubdirs createallsubdirs ignoreversion
; user guide, plugin guide and release notes as web pages (also inside RCV: Help menu)
Source: "..\..\build\docs_html\*"; DestDir: "{app}\docs"; Flags: recursesubdirs createallsubdirs ignoreversion
Source: "..\..\LICENSE"; DestDir: "{app}"; DestName: "LICENSE.txt"; Flags: ignoreversion
Source: "..\THIRD-PARTY-NOTICES.txt"; DestDir: "{app}"; Flags: ignoreversion

[InstallDelete]
Type: filesandordirs; Name: "{app}\_internal"
Type: filesandordirs; Name: "{app}\docs"

[Registry]
Root: HKA; Subkey: "Software\Classes\.rcv"; ValueType: string; ValueName: ""; ValueData: "RCV.Ensemble"; Flags: uninsdeletevalue; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\RCV.Ensemble"; ValueType: string; ValueName: ""; ValueData: "RCV conformational ensemble"; Flags: uninsdeletekey; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\RCV.Ensemble\DefaultIcon"; ValueType: string; ValueName: ""; ValueData: "{app}\RCV.exe,0"; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\RCV.Ensemble\shell\open\command"; ValueType: string; ValueName: ""; ValueData: """{app}\RCV.exe"" ""%1"""; Tasks: assoc
; Structure files (PDB, mmCIF): RCV becomes the program that opens them, unless the user has already chosen
; one in Windows ("Open with > Always"): that choice is kept by Windows and no installer can change it.
; RCV is also listed under "Open with" for these types. Removed again by the uninstaller.
Root: HKA; Subkey: "Software\Classes\RCV.Structure"; ValueType: string; ValueName: ""; ValueData: "RNA 3D structure"; Flags: uninsdeletekey; Tasks: assocstruct
Root: HKA; Subkey: "Software\Classes\RCV.Structure\DefaultIcon"; ValueType: string; ValueName: ""; ValueData: "{app}\RCV.exe,0"; Tasks: assocstruct
Root: HKA; Subkey: "Software\Classes\RCV.Structure\shell\open\command"; ValueType: string; ValueName: ""; ValueData: """{app}\RCV.exe"" ""%1"""; Tasks: assocstruct
Root: HKA; Subkey: "Software\Classes\.pdb"; ValueType: string; ValueName: ""; ValueData: "RCV.Structure"; Flags: uninsdeletevalue; Tasks: assocstruct
Root: HKA; Subkey: "Software\Classes\.pdb\OpenWithProgids"; ValueType: string; ValueName: "RCV.Structure"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assocstruct
Root: HKA; Subkey: "Software\Classes\.cif"; ValueType: string; ValueName: ""; ValueData: "RCV.Structure"; Flags: uninsdeletevalue; Tasks: assocstruct
Root: HKA; Subkey: "Software\Classes\.cif\OpenWithProgids"; ValueType: string; ValueName: "RCV.Structure"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assocstruct
Root: HKA; Subkey: "Software\Classes\.mmcif"; ValueType: string; ValueName: ""; ValueData: "RCV.Structure"; Flags: uninsdeletevalue; Tasks: assocstruct
Root: HKA; Subkey: "Software\Classes\.mmcif\OpenWithProgids"; ValueType: string; ValueName: "RCV.Structure"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assocstruct
Root: HKA; Subkey: "Software\Classes\.ent"; ValueType: string; ValueName: ""; ValueData: "RCV.Structure"; Flags: uninsdeletevalue; Tasks: assocstruct
Root: HKA; Subkey: "Software\Classes\.ent\OpenWithProgids"; ValueType: string; ValueName: "RCV.Structure"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assocstruct
; "Open with" list of Windows: the file types RCV reads, whatever the tasks above
Root: HKA; Subkey: "Software\Classes\Applications\RCV.exe"; ValueType: string; ValueName: "FriendlyAppName"; ValueData: "RCV - RNA Conformation Viewer"; Flags: uninsdeletekey
Root: HKA; Subkey: "Software\Classes\Applications\RCV.exe\shell\open\command"; ValueType: string; ValueName: ""; ValueData: """{app}\RCV.exe"" ""%1"""
Root: HKA; Subkey: "Software\Classes\Applications\RCV.exe\SupportedTypes"; ValueType: string; ValueName: ".rcv"; ValueData: ""
Root: HKA; Subkey: "Software\Classes\Applications\RCV.exe\SupportedTypes"; ValueType: string; ValueName: ".pdb"; ValueData: ""
Root: HKA; Subkey: "Software\Classes\Applications\RCV.exe\SupportedTypes"; ValueType: string; ValueName: ".cif"; ValueData: ""
Root: HKA; Subkey: "Software\Classes\Applications\RCV.exe\SupportedTypes"; ValueType: string; ValueName: ".mmcif"; ValueData: ""
Root: HKA; Subkey: "Software\Classes\Applications\RCV.exe\SupportedTypes"; ValueType: string; ValueName: ".ent"; ValueData: ""
Root: HKA; Subkey: "Software\Classes\Applications\RCV.exe\SupportedTypes"; ValueType: string; ValueName: ".zip"; ValueData: ""

[Icons]
Name: "{group}\RCV"; Filename: "{app}\RCV.exe"
Name: "{group}\{cm:Demo}"; Filename: "{app}\RCV.exe"; Parameters: "--demo"
Name: "{group}\{cm:UserGuide}"; Filename: "{app}\docs\index.html"
Name: "{group}\{cm:WhatsNew}"; Filename: "{app}\docs\changelog.html"
Name: "{group}\{cm:PluginGuide}"; Filename: "{app}\docs\plugins.html"
Name: "{group}\{cm:UninstallProgram,RCV}"; Filename: "{uninstallexe}"
Name: "{autodesktop}\RCV"; Filename: "{app}\RCV.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\RCV.exe"; Description: "{cm:LaunchProgram,RCV}"; Flags: nowait postinstall skipifsilent
Filename: "{app}\docs\index.html"; Description: "{cm:UserGuide}"; Flags: shellexec nowait postinstall skipifsilent unchecked
