# Building RCV (RNA Conformation Viewer) desktop installers

RCV ships as a self-contained desktop application: Python, the prediction engine (numpy, scipy,
ViennaRNA), the user interface and the demo data are bundled with PyInstaller, and the window is a native
web view (WebView2 on Windows, WKWebView on macOS) through pywebview; on Linux it is a Chrome, Chromium or Edge
app window (or the default browser). All computation runs on the user's computer; nothing is sent anywhere.

PyInstaller does not cross-compile: build the Windows installer on Windows, the macOS app on a Mac (Apple
Silicon and Intel need separate builds, or a CI runner of each kind) and the Linux packages on Linux.

| File | Purpose |
|---|---|
| `rcv_entry.py` | executable entry point (`freeze_support` first: the same executable runs the engine and its worker processes) |
| `rcv.spec` | PyInstaller recipe (one-folder build; `.app` bundle on macOS) |
| `requirements-desktop.txt` | build environment (Python 3.12, ViennaRNA 2.7.2 wheel, pywebview, PyInstaller, certifi for *Fetch from the PDB*, fontTools for embedding the figure font in PDFs) |
| `build_windows.ps1` | Windows: venv → PyInstaller → frozen-engine self-test → Inno Setup installer |
| `windows/RCV.iss` | Inno Setup script (Start-menu entry, optional desktop shortcut, file associations — `.rcv` and, since 0.7.7, the structure files `.pdb`, `.cif`, `.mmcif`, `.ent`; both ticked by default — uninstaller) |
| `windows/build_msix.ps1`, `windows/msix/` | Windows: MSIX package for the Microsoft Store (manifest template `AppxManifest.xml.in`, Store/tile icons in `Assets/` drawn by `make_assets.py`) |
| `macos/build_macos.sh` | macOS: venv → PyInstaller `.app` → self-test → `.dmg` with an *Applications* link and the user guide (optional signing and notarisation) |
| `linux/build_linux.sh` | Linux: venv → PyInstaller → self-test (engine, tools, server) → `.deb` (dpkg-deb) and `.rpm` (rpmbuild) |
| `linux/rcv-rpm.spec`, `linux/rcv.desktop`, `linux/rcv-mime.xml`, `linux/icons/` | RPM recipe, menu entry (with *RCV with demo ensembles* and *RCV User Guide*), the `.rcv` file type and the structure file types (PDB, mmCIF) that open in RCV, icons 16–512 px |
| `make_docs.py` | user guide, plugin guide and changelog as web pages (installers: Start menu / disk image; website: `--site`) |
| `THIRD-PARTY-NOTICES.txt` | licences and credits of the bundled software (ViennaRNA, Python, NumPy, SciPy, …), installed next to RCV |
| `../.github/workflows/installers.yml` | builds all installers on GitHub (Windows x64 and its MSIX package, macOS Apple Silicon, macOS Intel, Linux `.deb` and `.rpm`) and test-installs the Linux packages |
| `icons/` | `rcv.ico`, `rcv.icns` and a 1024 px `rcv.png` rendered from `src/rcv/static/img/icon.svg` |

## Windows (10/11, x64)

```powershell
winget install Python.Python.3.12
winget install JRSoftware.InnoSetup          # optional, for the Setup.exe
powershell -ExecutionPolicy Bypass -File packaging\build_windows.ps1
```

Output: `dist\RCV\RCV.exe` (portable folder) and
`dist\installer\RCV-<version>-Windows-x64-Setup.exe`. The Microsoft Edge WebView2 runtime is part of
Windows 11 and current Windows 10; on older systems install the Evergreen runtime from Microsoft. Without
pywebview/WebView2 the app falls back to an Edge app window.

Unsigned installers trigger a SmartScreen warning; sign `RCV.exe` and the installer with a
code-signing certificate (`signtool sign /fd sha256 /tr <timestamp-url> /td sha256 ...`) before distribution,
or point Windows users to the Microsoft Store build (below), which the Store signs. To keep antivirus heuristics
quiet the build avoids what they flag: no UPX compression (`upx=False`), a version resource in `RCV.exe`
(publisher, product, version), no update check or downloader (removed in 0.7.6) and no scripts run at install
time.

### Microsoft Store (MSIX)

The Store build is the same program as the Setup.exe, packaged as MSIX: Windows installs, updates and removes it
(clean uninstall, no administrator rights, no SmartScreen prompt), and the Store signs it.

```powershell
winget install Microsoft.WindowsSDK.10.0.26100            # MakeAppx, MakePri, SignTool
powershell -ExecutionPolicy Bypass -File packaging\build_windows.ps1 -SkipInstaller   # dist\RCV + help pages
powershell -File packaging\windows\build_msix.ps1 -IdentityName "ZixiangWang.RNAConformationViewer" `
  -Publisher "CN=CF353C42-758A-4560-9C99-F4FCCF2C9A2B" -PublisherDisplayName "Zixiang Wang"
```

Output: `dist\msix\RCV-<version>-Windows-x64.msix` (version `a.b.c.0`). The three values are on Partner Center ▸
the app ▸ *Product management ▸ Product identity* and must be copied exactly. On GitHub, set them as repository
variables `MSIX_IDENTITY_NAME`, `MSIX_PUBLISHER`, `MSIX_PUBLISHER_DISPLAY_NAME`; the workflow then puts the package
on the run page as the artifact `store-msix-x64` (it is not attached to the website release: an unsigned MSIX
installs only through the Store).

Submitting (Partner Center, *Apps and games ▸ New product ▸ MSIX or PWA app*):

1. Reserve the name (*RNA Conformation Viewer*; the package uses exactly this display name), then copy the product identity into the build as above.
2. *Packages*: upload the `.msix`. The manifest declares `runFullTrust` (a desktop program, like every Win32 app in
   the Store); Partner Center asks why: *RCV is a desktop application (Python + WebView2) that runs its prediction
   engine as a child process and reads and writes the user's structure files.*
3. *Store listing* (English; the package declares only `en-us`, so one listing is enough): description and
   screenshots (`docs/images/`), privacy policy URL (`https://www.rnaconfviewer.com/#privacy`: RCV collects no data).
4. *Age ratings* (IARC questionnaire: no user interaction, no data sharing) and *Pricing: free*.

Testing before submission: create a test certificate whose subject equals `-Publisher`, trust it in *Local
Machine ▸ Trusted People*, build with `-CertificatePfx test.pfx -CertificatePassword ...` and double-click the
`.msix`. Things that differ from the Setup.exe: the install folder (`C:\Program Files\WindowsApps\...`) is read-only
(RCV never writes there), and files the packaged RCV creates in `%APPDATA%\RCV` / `%LOCALAPPDATA%` are kept by
Windows in the package's own folder (removed with the app), so settings and plugins made by the Store copy are
not seen by a Setup.exe copy; projects in `Documents\RCV` are shared.

Run `python packaging/windows/msix/make_assets.py` (needs Pillow) only when the icon changes; the PNGs are kept
in the repository.

## macOS (14+, Apple Silicon or Intel)

```bash
brew install python@3.12        # or the python.org installer
bash packaging/macos/build_macos.sh
```

Output: `dist/RCV.app` and `dist/installer/RCV-<version>-macOS-<arch>.dmg`. For distribution
outside your own Macs, set `CODESIGN_ID` (Developer ID Application certificate) and `NOTARY_PROFILE`
(`xcrun notarytool store-credentials`) before running the script; unsigned apps must be opened with
right-click ▸ Open the first time.

The app needs **macOS 14 (Sonoma) or later**: on a macOS 15 build machine pip installs the NumPy and SciPy wheels
built for macOS 14 (`macosx_14_0`), and `rcv.spec` sets `LSMinimumSystemVersion` to match, so older systems show
a clear message instead of failing at start. (Supporting macOS 11–13 would need a build machine with macOS 13 or
the older OpenBLAS wheels.)

## Linux (x86_64: .deb and .rpm)

```bash
sudo apt install python3.12-venv rpm      # Debian/Ubuntu; rpm only for the .rpm
bash packaging/linux/build_linux.sh
```

Output: `dist/RCV/RCV` (portable folder), `dist/installer/RCV-<version>-Linux-amd64.deb` and
`RCV-<version>-Linux-x86_64.rpm`. Both install RCV to `/opt/rcv`, the command `/usr/bin/rcv`, a menu entry
(with the actions *RCV with demo ensembles* and *RCV User Guide*), icons, the `.rcv` file type and the user guide
in `/opt/rcv/docs` (licence files in `/usr/share/doc/rcv`). Install with `sudo apt install ./RCV-<version>-Linux-amd64.deb` or
`sudo dnf install ./RCV-<version>-Linux-x86_64.rpm`.

The bundle runs on systems whose glibc is at least as new as the build machine's, so build on an old
distribution: GitHub builds in a Debian 11 container (glibc 2.31), which covers Ubuntu 20.04+, Debian 11+,
Fedora 32+ and RHEL/Rocky/Alma 9+. pywebview is not bundled on Linux (its GTK/Qt web views are system
libraries): RCV opens in a Chrome, Chromium or Edge app window when one is installed, else in the default
browser, and quits when that window is closed.

## macOS without a Mac: GitHub Actions

`.github/workflows/installers.yml` builds the Windows installer, the macOS disk images for Apple Silicon
(`macos-15` runner) and Intel (`macos-15-intel`; GitHub keeps Intel Macs until autumn 2027) and the Linux
packages (Debian 11 container; then installed, run and removed on Ubuntu 20.04 and 24.04, Debian 12, Fedora,
AlmaLinux 9 and openSUSE Leap 16.0) on GitHub's machines. *Actions ▸ Build installers ▸ Run workflow* puts the installers on the run page as downloads; pushing
a version tag (`git tag v0.7.1 && git push origin v0.7.1`) also attaches them to the release of the website
repository when the secret `WEBSITE_RELEASE_TOKEN` (fine-grained token, *Contents: read and write* on
`PrinceWang2018/RNAconfViewer_website`) is set.

If a release failed before either repository published it, push the corrected workflow to a
branch named for the existing tag, for example `git push origin HEAD:refs/heads/rebuild/v0.7.9`.
The workflow builds and tests the tagged source with the updated CI configuration. It leaves the
tag in place and uses each repository’s release credentials to check for existing releases
before publishing. For a transient failure of the
same workflow, use the GitHub Actions rerun button instead.

## Where the installers are published

The download links of www.rnaconfviewer.com have the form
`https://www.rnaconfviewer.com/download/v<version>/<file>`. Cloudflare Pages serves at most 25 MiB per file and
the installers are larger (Windows ≈ 41 MiB), so the files live in a **GitHub release of the website repository**
(tag `v<version>`) and the website's `_redirects` file forwards the `/download/...` addresses there. GitHub counts
the downloads, which feeds the website's *Statistics* tab.

## What was verified

* ViennaRNA 2.7.2 publishes wheels for Windows x64 (cp312), macOS arm64, macOS x86_64 and Linux x86_64, so the
  engine's only compiled third-party dependency is installable on every target.
* **Windows 10 x64 (0.6.0, PyInstaller 6.22.3, Python 3.12.15, Inno Setup 6.7.3)**: the frozen app predicts
  2D structures with ViennaRNA and runs a full 3D prediction with worker processes (`RCV engine predict`),
  including a run name with non-ASCII characters on a Chinese (GBK) system; `RCV convert` / `RCV info` work;
  the bundled server passes the GUI scenarios for predictions and FASTA batches started in the app, exports,
  video, the user guide with its pictures, the window layout and all ten languages; the installer compiles
  (≈ 41 MiB), installs per user, runs and uninstalls without leftovers.
* **macOS 15 (GitHub runners, Apple Silicon and Intel)**: the `.app` passes the build's self-test (ViennaRNA
  2D prediction, `convert`, `info`) and the disk images are built (≈ 43 and 48 MB).
* **Linux (GitHub, Debian 11 container, glibc 2.31)**: the build's self-test passes before and after stripping;
  the `.deb` and `.rpm` (≈ 45 MB each) install, run (`--version`, ViennaRNA 2D prediction, `convert`, `info`)
  and uninstall cleanly on Ubuntu 20.04 and 24.04, Debian 12, Fedora, AlmaLinux 9 and openSUSE Leap 15.6. The
  same build passes all 42 GUI scenarios (`python tools/viewer_smoketest.py --app <unpacked>/opt/rcv/RCV`).
* Not yet verified: the macOS app on a real Mac (window, file dialogs), the pywebview window and its native
  Open/Save dialogs, the Linux menu entry on a desktop, double-clicking `.rcv` files, code signing.
* macOS: double-clicking an `.rcv`, PDB or mmCIF file in Finder starts RCV, but pywebview does not pass the file
  to the app (Apple-event handling); open it with File ▸ Open until that is added. Windows and Linux pass it on
  the command line.
* File associations (0.7.7): RCV opens `.rcv`, `.pdb`, `.ent`, `.cif` and `.mmcif` by default. Windows Setup: two
  ticked boxes (clear them to keep the current programs); a program the user chose before in Windows
  (*Open with ▸ Always*) stays, as Windows does not let an installer replace that choice, and RCV is then in the
  *Open with* list. Store package: Windows asks once per file type. Linux: `rcv.desktop` lists the types; RCV is
  the default where no other program is set for them (`xdg-mime default rcv.desktop chemical/x-pdb` sets it
  for one user). macOS: the bundle declares the types with rank *Default*. Not verified on real installs yet.
* `tools/viewer_smoketest.py --app PATH` runs the GUI scenarios against a built RCV program instead of the
  source, for checking an installer build.

## Notes for maintainers

* **Visual C++ runtime (Windows)**: PyInstaller copies `MSVCP140.dll` & co. from the first folder on PATH that
  has them — possibly an old copy from another program (a Java JDK on the build machine did this), which makes
  ViennaRNA fail with "DLL initialization routine failed". `rcv.spec` replaces such copies with the newer ones
  from `System32` and prints `RCV: using ...` when it does.
* **UTF-8 mode**: frozen apps ignore `PYTHON*` environment variables, so `rcv.spec` sets the interpreter
  options `-X utf8` and `-u`: files, the engine's progress pipe and the logs are UTF-8 and unbuffered whatever
  the Windows code page.

* The bundle includes `rcv/templates/` (plugin templates), `docs/PLUGINS.md` (shown by Plugins ▸ Plugin developer
  guide), the figure font `static/fonts/LiberationSans-*.ttf` with its licence (SIL OFL 1.1 — keep
  `LICENSE-OFL.txt` next to the fonts) and the fontTools modules used for PDF subsetting. Without fontTools PDFs
  fall back to the standard PDF fonts.
* The Edge/Chrome app window (used when pywebview is missing) runs with its own profile
  (`%LOCALAPPDATA%\RCV\window-profile`, `--class=RCV`), so the taskbar shows the RCV icon, not the browser's,
  and settings stored by the window are separate from the user's browser. Deleting that folder resets them.

* Frozen builds locate resources through `rcv.paths.resource_dir()` (`sys._MEIPASS/rcv`);
  the engine's parameters are loaded with `importlib.resources` from `rnafold3d/data`.
* Predictions started from the app run `RCV engine predict ...` as a child process
  (`rcv.paths.engine_command`), so the window stays responsive and cancelling kills the run.
* User data: settings, logs and plugins in `%APPDATA%\RCV` / `~/Library/Application Support/RCV` /
  `~/.local/share/rcv`;
  predictions in `Documents/RCV/projects` (changeable in the app).
