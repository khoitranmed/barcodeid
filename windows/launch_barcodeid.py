"""Start BarcodeID from the Windows package. BarcodeID.bat runs this file with the package's pythonw.exe and exits.

1. The first free port from 8501 to 8510 on 127.0.0.1 is taken for BarcodeID.
2. A small local page "Starting BarcodeID" (served on another port of 127.0.0.1) opens at once in an app window of
   Microsoft Edge, or of Google Chrome when Edge cannot show it, with its own profile under %LOCALAPPDATA%\\BarcodeID\\edge
   (or \\chrome); it turns into BarcodeID when the server answers.
3. Streamlit runs in this process. Closing that window stops BarcodeID.
4. Either an app window (Microsoft Edge, else Google Chrome) or, as a fallback, the default browser with a small
   BarcodeID window that shows the address, opens it again and stops BarcodeID (closing it stops BarcodeID); never
   both, and never a console window. While Edge runs on its profile the launcher
   waits for it, up to the start timeout; it falls back only without Edge, when Edge exits without opening the page, or
   at the timeout, and then first ends every Edge process of the profile before it tries Chrome the same way. After 5
   seconds without a window a small window (no buttons, no console) says that BarcodeID is starting, without naming a
   browser (it stays while the next browser is tried); it closes when the BarcodeID window opens.
A start that fails (no free port, no answer from the server within 60 seconds, the server stopping) is reported in a
Windows dialog; the details are in %LOCALAPPDATA%\\BarcodeID\\logs. Each open appends to barcodeid.log there (the
BarcodeID and Windows versions, the install folder, where each browser was looked for and what was found, the browser
used and its version, the steps of the start with their times and exit codes, why a path was left, the path that
opened BarcodeID). It never holds sequence names, sequence content, the names of uploaded files, or account names
other than as part of a folder path. Above 200 KB it becomes barcodeid.1.log (three files are kept). The messages of
the server go to barcodeid_<port>.log, rewritten at each open.

Databases, results and the registry go to %LOCALAPPDATA%\\BarcodeID\\workspace (BARCODEID_WORKSPACE); Python's byte code
goes to %LOCALAPPDATA%\\BarcodeID\\pycache (the package ships none). Nothing is written into the program folder.
`launch_barcodeid.py --precompile` (run by the installer) fills that pycache folder and exits. While BarcodeID runs it
holds the mutex "BarcodeIDRunning", which the installer checks before it replaces or removes the program.

For diagnostics: BARCODEID_EDGE (path of msedge.exe, or "none": no Edge), BARCODEID_CHROME (path of chrome.exe, or
"none": no Chrome), BARCODEID_EDGE_EXTRA_ARGS (more browser arguments), BARCODEID_START_TIMEOUT (seconds to wait for the
server, default 60)."""
import os
import sys

# Before any other import, and only when this file is run (BarcodeID.bat, the shortcuts, --precompile), not when it is
# imported: byte code is written under %LOCALAPPDATA%\BarcodeID\pycache, never beside the sources (the program folder
# may be read-only, and it must stay byte for byte as installed).
if __name__ == "__main__":
    sys.pycache_prefix = os.path.join(os.environ.get("LOCALAPPDATA")
                                      or os.path.join(os.path.expanduser("~"), "AppData", "Local"),
                                      "BarcodeID", "pycache")
    sys.dont_write_bytecode = False      # the embeddable Python (._pth file) starts with byte code writing off

import ctypes  # noqa: E402
import http.server  # noqa: E402
import json  # noqa: E402
import shlex  # noqa: E402
import socket  # noqa: E402
import subprocess  # noqa: E402
import threading  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import urllib.request  # noqa: E402
import webbrowser  # noqa: E402
from pathlib import Path  # noqa: E402

HOST = "127.0.0.1"
PORTS = range(8501, 8511)
PACKAGE = Path(__file__).resolve().parents[1]          # the app folder of the package
SRC = PACKAGE / "src"
ICON = Path(__file__).resolve().with_name("barcodeid.ico")
EDGE_NOTICE_S = 5            # no window after this long: a small window says that BarcodeID is starting
# Edge counts as gone once neither its process nor its profile lock has been seen for this long. An Edge that updates or
# restarts itself ends its first process and opens again after a few seconds; 20 s also covers a slow first start (a new
# computer, antivirus scanning) and stays well inside the start timeout of 60 s. The waiting window shows meanwhile.
EDGE_GONE_GRACE_S = 20.0
NO_WINDOW = 0x08000000       # CREATE_NO_WINDOW: the helper programs started here never show a console
SYSTEM32 = Path(os.environ.get("SystemRoot") or r"C:\Windows") / "System32"
POWERSHELL = SYSTEM32 / "WindowsPowerShell" / "v1.0" / "powershell.exe"
STARTED = time.monotonic()

_log_lock = threading.Lock()
_log_file = None
_log_tag = "launcher"
LOG_NAME = "barcodeid.log"
LOG_ROTATE_BYTES = 200 * 1024   # at an open, a barcodeid.log above this size becomes barcodeid.1.log
LOG_KEEP = 3                    # barcodeid.log, barcodeid.1.log, barcodeid.2.log
_stopping = threading.Event()


def data_dir() -> Path:
    """%LOCALAPPDATA%\\BarcodeID: workspace, logs and the Edge profiles of the app windows."""
    base = os.environ.get("LOCALAPPDATA") or str(Path.home() / "AppData" / "Local")
    return Path(base) / "BarcodeID"


def log(message: str) -> None:
    """One line of barcodeid.log: time, [launcher <port> pid <pid>], the message. Only the launcher writes here."""
    with _log_lock:
        if _log_file is not None:
            _log_file.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} [{_log_tag}] {message}\n")
            _log_file.flush()


def rotate_logs(folder: Path) -> None:
    """At an open: a barcodeid.log above LOG_ROTATE_BYTES becomes barcodeid.1.log, barcodeid.1.log becomes
    barcodeid.2.log, and the oldest goes. While another BarcodeID still writes to it, nothing moves (Windows refuses to
    rename an open file) and this open appends as well."""
    names = [folder / LOG_NAME] + [folder / f"barcodeid.{n}.log" for n in range(1, LOG_KEEP)]
    try:
        if names[0].stat().st_size <= LOG_ROTATE_BYTES:
            return
        names[0].replace(folder / "barcodeid.rotating.log")     # fails while another BarcodeID writes to it
    except OSError:
        return
    try:
        names[-1].unlink(missing_ok=True)
        for older, newer in zip(reversed(names[1:-1]), reversed(names[2:])):
            if older.exists():
                older.replace(newer)
    finally:
        (folder / "barcodeid.rotating.log").replace(names[1])


def open_log(folder: Path, port: int | None) -> Path:
    """barcodeid.log in `folder`, appended (after a rotation if it is too big); its lines carry the port and the pid,
    so two BarcodeIDs open at once stay apart."""
    global _log_file, _log_tag
    folder.mkdir(parents=True, exist_ok=True)
    rotate_logs(folder)
    _log_tag = f"launcher {port or '-'} pid {os.getpid()}"
    _log_file = open(folder / LOG_NAME, "a", encoding="utf-8", buffering=1)
    return folder / LOG_NAME


def windows_version() -> str:
    """For example "Windows 11 Home 24H2 (build 26100.4061)". The registry keeps "Windows 10" in the product name of
    Windows 11; the build number tells them apart."""
    values = {}
    try:
        import winreg
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"SOFTWARE\Microsoft\Windows NT\CurrentVersion") as key:
            for name in ("ProductName", "DisplayVersion", "CurrentBuildNumber", "UBR"):
                try:
                    values[name] = str(winreg.QueryValueEx(key, name)[0])
                except OSError:
                    pass
    except (ImportError, OSError):
        pass
    build = values.get("CurrentBuildNumber") or (str(sys.getwindowsversion().build)
                                                 if hasattr(sys, "getwindowsversion") else "unknown")
    product = values.get("ProductName", "Windows")
    if build.isdigit() and int(build) >= 22000:
        product = product.replace("Windows 10", "Windows 11")
    name = " ".join(v for v in (product, values.get("DisplayVersion", "")) if v)
    return f"{name} (build {build}" + (f".{values['UBR']}" if values.get("UBR") else "") + ")"


def file_version(path: str) -> str:
    """The file version of an executable from its version resource, for example "158.0.4370.61"; "unknown" without one."""
    try:
        version = ctypes.windll.version
        size = version.GetFileVersionInfoSizeW(str(path), None)
        if not size:
            return "unknown"
        data = ctypes.create_string_buffer(size)
        pointer, length = ctypes.c_void_p(), ctypes.c_uint()
        if not version.GetFileVersionInfoW(str(path), 0, size, data) or not version.VerQueryValueW(
                data, "\\", ctypes.byref(pointer), ctypes.byref(length)) or length.value < 52 or not pointer.value:
            return "unknown"
        info = (ctypes.c_uint32 * 13).from_address(pointer.value)     # VS_FIXEDFILEINFO
        if info[0] != 0xFEEF04BD:
            return "unknown"
        return f"{info[2] >> 16}.{info[2] & 0xFFFF}.{info[3] >> 16}.{info[3] & 0xFFFF}"
    except (OSError, AttributeError, ValueError):
        return "unknown"


def barcodeid_version() -> str:
    """VERSION of src/barcodeid/__init__.py, read as text (importing BarcodeID here would slow the start)."""
    import re
    try:
        found = re.search(r'^VERSION = "([^"]+)"', (SRC / "barcodeid" / "__init__.py").read_text(encoding="utf-8"), re.M)
    except OSError:
        found = None
    return found.group(1) if found else "unknown"


def log_session_start(port: int | None) -> None:
    """The first lines of an open: versions, install folder."""
    log(f"===== BarcodeID {barcodeid_version()} opens ({time.strftime('%Y-%m-%d %H:%M:%S %z')})")
    log(f"Windows: {windows_version()}")
    log(f"install folder: {PACKAGE.parent}")
    log(f"Python {sys.version.split()[0]}, port {port or 'none free'}")


def dialog(text: str) -> None:
    """A Windows error dialog with one sentence; the same text goes to the log."""
    log("ERROR: " + text)
    ctypes.windll.user32.MessageBoxW(None, text, "BarcodeID", 0x10 | 0x10000 | 0x40000)   # error icon, foreground, topmost


def port_is_free(port: int) -> bool:
    """Nothing answers on the port, and this process may listen on it."""
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as probe:
        probe.settimeout(0.5)
        if probe.connect_ex((HOST, port)) == 0:
            return False
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as probe:
        try:
            probe.bind((HOST, port))
        except OSError:
            return False
    return True


def browser_probes(env_var: str, folders: tuple[str, ...], exe: str) -> list[tuple[str, str]]:
    """Where a browser is looked for, in order, as (place, path or a note): the variable `env_var` if set ("none": not
    used), the install folders under Program Files (x86), Program Files and %LOCALAPPDATA% (an installation for this
    user only), then the App Paths entry in HKLM (64-bit and 32-bit view) and HKCU."""
    choice = os.environ.get(env_var, "").strip()
    if choice:
        return [(env_var, choice)]
    probes = [(var, str(Path(os.environ[var], *folders, exe))) for var in ("ProgramFiles(x86)", "ProgramFiles", "LOCALAPPDATA")
              if os.environ.get(var)]
    try:
        import winreg
        subkey = rf"SOFTWARE\Microsoft\Windows\CurrentVersion\App Paths\{exe}"
        read = getattr(winreg, "KEY_READ", 0x20019)
        for place, root, view in (("App Paths HKLM 64-bit", winreg.HKEY_LOCAL_MACHINE, 0x100),
                                  ("App Paths HKLM 32-bit", winreg.HKEY_LOCAL_MACHINE, 0x200),
                                  ("App Paths HKCU", winreg.HKEY_CURRENT_USER, 0)):
            try:
                with winreg.OpenKey(root, subkey, 0, read | view) as key:
                    probes.append((place, str(winreg.QueryValue(key, None)).strip('"')))
            except OSError:
                probes.append((place, "(no entry)"))
    except ImportError:
        pass
    return probes


def first_found(probes: list[tuple[str, str]]) -> str | None:
    """The first probed path that is a file; None when the variable said "none" or nothing was found."""
    if len(probes) == 1 and probes[0][1].lower() == "none":
        return None
    return next((path for _, path in probes if path and not path.startswith("(") and Path(path).is_file()), None)


EDGE_FOLDERS = ("Microsoft", "Edge", "Application")


def find_edge() -> str | None:
    """msedge.exe: BARCODEID_EDGE if set ("none": no Edge), else the standard install folders, else App Paths."""
    return first_found(browser_probes("BARCODEID_EDGE", EDGE_FOLDERS, "msedge.exe"))


CHROME_FOLDERS = ("Google", "Chrome", "Application")


def find_chrome() -> str | None:
    """chrome.exe: BARCODEID_CHROME if set ("none": no Chrome), else the standard install folders, else App Paths."""
    return first_found(browser_probes("BARCODEID_CHROME", CHROME_FOLDERS, "chrome.exe"))


#: The browsers that can show BarcodeID as an app window (no tabs, no address bar), in the order they are tried:
#: (short name, full name, executable, profile folder under %LOCALAPPDATA%\BarcodeID). After them: the default browser.
APP_BROWSERS = (("Edge", "Microsoft Edge", "msedge.exe", "edge"), ("Chrome", "Google Chrome", "chrome.exe", "chrome"))
PROBES = {"Edge": ("BARCODEID_EDGE", EDGE_FOLDERS), "Chrome": ("BARCODEID_CHROME", CHROME_FOLDERS)}


def probe_result(path: str) -> str:
    if path.startswith("("):
        return path
    if path.lower() == "none":
        return "none (this browser is not used)"
    return f"{path}: " + ("found" if Path(path).is_file() else "not found")


def app_browsers() -> list[tuple[str, str, str, str, str]]:
    """The app-window browsers found on this computer, in order: (short name, full name, exe, profile folder, path).
    Every place looked at goes to the log with its result."""
    found = []
    for short, full, exe, folder in APP_BROWSERS:
        probes = browser_probes(PROBES[short][0], PROBES[short][1], exe)
        for place, path in probes:
            log(f"{short} looked for in {place}: {probe_result(path)}")
        path = first_found(probes)
        if path:
            found.append((short, full, exe, folder, path))
    return found


PAGE_SIZE = (1280, 860)      # the page area the window should give, in device-independent pixels
EDGE_FRAME = (13, 35)        # measured: an Edge app window is this much wider and taller than its page area


def window_geometry(work_area: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    """(width, height, x, y) of the window: the page area of PAGE_SIZE when the work area (left, top, width, height)
    allows it, else the whole work area; centred in it. Edge does not shrink a window that is too large itself."""
    left, top, width, height = work_area
    w = min(PAGE_SIZE[0] + EDGE_FRAME[0], width)
    h = min(PAGE_SIZE[1] + EDGE_FRAME[1], height)
    return w, h, left + (width - w) // 2, top + (height - h) // 2


def primary_work_area() -> tuple[int, int, int, int]:
    """The work area (screen minus taskbar) of the main display. This process is not DPI aware, so Windows reports it
    in device-independent pixels, the unit of Edge's --window-size and --window-position."""
    from ctypes import wintypes
    rect = wintypes.RECT()
    if not ctypes.windll.user32.SystemParametersInfoW(0x30, 0, ctypes.byref(rect), 0):      # SPI_GETWORKAREA
        return 0, 0, PAGE_SIZE[0] + EDGE_FRAME[0], PAGE_SIZE[1] + EDGE_FRAME[1]
    return rect.left, rect.top, rect.right - rect.left, rect.bottom - rect.top


def edge_command(edge: str, url: str, profile: Path, geometry: tuple[int, int, int, int] | None = None) -> list[str]:
    """An app window (no tabs, no address bar) of Edge or Chrome on `url`, with its own profile and no first-run pages.
    Sync and extensions are off: Edge signs a new profile in with the Windows account, and synced extensions would open
    their own windows in it (and keep it running after the BarcodeID window is closed)."""
    w, h, x, y = geometry or window_geometry(primary_work_area())
    command = [edge, f"--app={url}", f"--user-data-dir={profile}", "--no-first-run", "--no-default-browser-check",
               "--disable-sync", "--disable-extensions", f"--window-size={w},{h}", f"--window-position={x},{y}"]
    extra = os.environ.get("BARCODEID_EDGE_EXTRA_ARGS", "").strip()
    return command + (shlex.split(extra, posix=False) if extra else [])


def profile_in_use(profile: Path) -> bool:
    """True while an Edge browser holds the profile: Chromium keeps <profile>\\lockfile open (not shared) while it runs
    and deletes it when it exits. Covers an Edge that restarts its main process."""
    lock = profile / "lockfile"
    if not lock.exists():
        return False
    try:
        os.close(os.open(lock, os.O_RDWR))
    except OSError:
        return True
    return False


def edge_decision(edge_found: bool, page_opened: bool, edge_running: bool, waited_s: float, timeout_s: float,
                  name: str = "Edge") -> str:
    """What the launcher does while it waits for the app window of one browser (`name`: Edge or Chrome): "window" (it
    opened the start page), "wait" (it is still starting), or "next: <reason>" (try the next path). The paths exclude
    each other: once the page is open there is no other path, and the next path starts only after this browser ended."""
    full = dict((s, f) for s, f, _, _ in APP_BROWSERS).get(name, name)
    if not edge_found:
        return f"next: no {full} found"
    if page_opened:
        return "window"
    if waited_s >= timeout_s:
        return f"next: {name} did not open the start page within {timeout_s:.0f} s"
    if not edge_running:
        return f"next: {name} exited without opening the start page"
    return "wait"


def edge_pids(profile: Path, exe: str = "msedge.exe") -> list[int]:
    """Process ids of every `exe` (msedge.exe, chrome.exe) whose command line names this profile folder."""
    script = ("Get-CimInstance Win32_Process -Filter (\"Name='\" + $env:BARCODEID_EXE + \"'\") | Where-Object { "
              "$_.CommandLine -and $_.CommandLine.Contains($env:BARCODEID_PROFILE) } | ForEach-Object { $_.ProcessId }")
    try:
        out = subprocess.run([str(POWERSHELL), "-NoProfile", "-NonInteractive", "-Command", script], capture_output=True,
                             text=True, timeout=60, creationflags=NO_WINDOW,
                             env=dict(os.environ, BARCODEID_PROFILE=str(profile), BARCODEID_EXE=exe)).stdout
    except (OSError, subprocess.SubprocessError) as e:
        log(f"could not list the {exe} processes of the profile: {e}")
        return []
    return [int(x) for x in out.split() if x.isdigit()]


def stop_edge(edge_process, profile: Path, exe: str = "msedge.exe") -> bool:
    """Ends the tree of the browser started for this profile and every other `exe` on the profile, then waits until
    the profile is free. True once no `exe` runs on it and its lock is not held."""
    pids = [edge_process.pid] if edge_process is not None and edge_process.poll() is None else []
    for pid in pids + edge_pids(profile, exe):
        subprocess.run([str(SYSTEM32 / "taskkill.exe"), "/F", "/T", "/PID", str(pid)], capture_output=True,
                       creationflags=NO_WINDOW)
    deadline = time.monotonic() + 15
    while time.monotonic() < deadline:
        if not profile_in_use(profile) and not edge_pids(profile, exe):
            return True
        time.sleep(0.5)
    return False


def notify(text: str, seconds: float = 90):
    """A small window with one sentence, in front, centred: no buttons, nothing to click, no console. The launcher
    closes it when the app window opens or the fallback starts; it closes itself after `seconds` in any case. (A tray
    notification was not used: Windows may not show it at all.)"""
    script = ("Add-Type -AssemblyName System.Windows.Forms, System.Drawing; "
              "Add-Type -Namespace BarcodeID -Name Dpi -MemberDefinition '[DllImport(\"user32.dll\")] public static extern "
              "bool SetProcessDPIAware();'; [void][BarcodeID.Dpi]::SetProcessDPIAware(); "
              "$f = New-Object System.Windows.Forms.Form; $f.Text = 'BarcodeID'; $f.FormBorderStyle = 'FixedDialog'; "
              "$f.ControlBox = $false; $f.StartPosition = 'CenterScreen'; $f.TopMost = $true; $f.AutoScaleMode = 'None'; "
              "$g = $f.CreateGraphics(); $k = $g.DpiX / 96; $g.Dispose(); "
              "$f.BackColor = [System.Drawing.Color]::White; $f.ClientSize = New-Object System.Drawing.Size ([int](460 * $k)), ([int](112 * $k)); "
              "if (Test-Path -LiteralPath $env:BARCODEID_ICON) { $f.Icon = New-Object System.Drawing.Icon $env:BARCODEID_ICON }; "
              "$l = New-Object System.Windows.Forms.Label; $l.Dock = 'Fill'; $l.Padding = New-Object System.Windows.Forms.Padding ([int](18 * $k)); "
              "$l.Font = New-Object System.Drawing.Font 'Segoe UI', 10; $l.Text = $env:BARCODEID_NOTE; $f.Controls.Add($l); "
              "$t = New-Object System.Windows.Forms.Timer; $t.Interval = [int]$env:BARCODEID_NOTE_MS; "
              "$t.Add_Tick({ $f.Close() }); $t.Start(); [System.Windows.Forms.Application]::Run($f)")
    try:
        return subprocess.Popen([str(POWERSHELL), "-NoProfile", "-NonInteractive", "-WindowStyle", "Hidden", "-Command", script],
                                creationflags=NO_WINDOW, env=dict(os.environ, BARCODEID_ICON=str(ICON), BARCODEID_NOTE=text,
                                                                  BARCODEID_NOTE_MS=str(int(seconds * 1000))))
    except OSError as e:
        log(f"no waiting window: {e}")
        return None


#: The waiting window. It stays while Edge, then Chrome, is tried, so it names no browser.
SLOW_WINDOW_NOTE = "BarcodeID is starting. The BarcodeID window is taking longer than usual to open; please wait."


def note_server_start(url: str) -> None:
    """Notes in the log when the server first answers; that may be before Edge opens its window."""
    def watch() -> None:
        while not _stopping.is_set():
            if server_answers(url):
                log(f"the server answered {time.monotonic() - STARTED:.1f} s after the start")
                return
            time.sleep(0.3)
    threading.Thread(target=watch, daemon=True).start()


_notifier = None


def keep_user_informed() -> None:
    """After EDGE_NOTICE_S without a window: the small waiting window, once, kept across the browsers tried."""
    global _notifier
    if _notifier is None and time.monotonic() - STARTED >= EDGE_NOTICE_S:
        _notifier = notify(SLOW_WINDOW_NOTE) or False
        log(f"no window {EDGE_NOTICE_S} s after the start: a small window says that BarcodeID is starting")


def close_notifier() -> None:
    if _notifier and _notifier.poll() is None:
        _notifier.terminate()


def wait_for_edge(edge_process, profile: Path, timeout_s: float, name: str = "Edge",
                  started: float | None = None) -> str | None:
    """Waits for the app window of one browser. None once it opened the start page; else why the next path is taken.
    `timeout_s` counts from `started` (this browser's start; by default the launcher's)."""
    started = STARTED if started is None else started
    gone_since = None
    while True:
        now = time.monotonic()
        alive = edge_process is not None and edge_process.poll() is None
        held = edge_process is not None and profile_in_use(profile)
        gone_since = None if (alive or held) else (gone_since if gone_since is not None else now)
        running = gone_since is None or now - gone_since < EDGE_GONE_GRACE_S
        decision = edge_decision(edge_process is not None, _page_opened.is_set(), running, now - started, timeout_s, name)
        if decision == "window":
            return None
        if decision != "wait":
            return decision.split(": ", 1)[1]
        keep_user_informed()
        time.sleep(0.1)


# ── the local page shown while the server starts ─────────────────────────────────────────────────────────────────
STATUS = {"state": "starting", "url": "", "message": "", "note": ""}
_page_opened = threading.Event()
#: Shown on the start page when no byte code is cached yet (the zip, first start). No number: it depends on the computer.
FIRST_START_NOTE = "The first start after unzipping takes longer; later starts take a few seconds."
WAIT_PAGE = """<!doctype html><html lang="en"><head><meta charset="utf-8"><title>BarcodeID</title>
<link rel="icon" href="/favicon.ico"><style>
html,body{height:100%;margin:0}body{display:flex;align-items:center;justify-content:center;background:#fff;
font:15px 'Segoe UI',system-ui,sans-serif;color:#1B1F24}.box{text-align:center}
.mark{width:56px;height:56px;border-radius:10px;background:#1D4E89;color:#fff;font:700 34px/56px 'Segoe UI',sans-serif;
margin:0 auto 18px}h1{font-size:18px;font-weight:600;margin:0 0 6px}p{margin:0;color:#5A6470}</style></head>
<body><div class="box"><div class="mark">B</div><h1 id="t">Starting BarcodeID&hellip;</h1>
<p id="m">This takes a few seconds.</p><p id="n" style="margin-top:10px"></p></div><script>
async function poll(){try{const s=await (await fetch('/status',{cache:'no-store'})).json();
if(s.note){document.getElementById('n').textContent=s.note}
if(s.state==='browser'){document.getElementById('t').textContent='BarcodeID opened in your web browser';
document.getElementById('m').textContent='You can close this window.';document.getElementById('n').textContent='';return}
if(s.state==='ready'){location.replace(s.url);return}
if(s.state==='failed'){document.getElementById('t').textContent='BarcodeID could not start';
document.getElementById('m').textContent=s.message;return}}catch(e){}setTimeout(poll,300)}poll();
</script></body></html>"""


class _WaitPage(http.server.BaseHTTPRequestHandler):
    def do_GET(self):  # noqa: N802
        if self.path.startswith("/status"):
            body, kind = json.dumps(STATUS).encode("utf-8"), "application/json"
        elif self.path == "/favicon.ico":
            body, kind = (ICON.read_bytes() if ICON.is_file() else b""), "image/x-icon"
        else:
            body, kind = WAIT_PAGE.encode("utf-8"), "text/html; charset=utf-8"
            if not _page_opened.is_set():
                _page_opened.set()
                log(f"the start page was opened {time.monotonic() - STARTED:.1f} s after the start"
                    + (" (after the fallback: it says that BarcodeID opened in the browser)" if STATUS["state"] == "browser" else ""))
        self.send_response(200)
        self.send_header("Content-Type", kind)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, *args) -> None:
        pass


def start_wait_page() -> str:
    server = http.server.ThreadingHTTPServer((HOST, 0), _WaitPage)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return f"http://{HOST}:{server.server_address[1]}/"


def server_answers(url: str) -> bool:
    try:
        with urllib.request.urlopen(url + "/_stcore/health", timeout=2) as response:
            return response.status == 200
    except OSError:
        return False


CONTROL_LINES = ("BarcodeID is running in your web browser.", "{url}", "Close this window to stop BarcodeID.")
CONTROL_BUTTONS = ("Open BarcodeID", "Stop BarcodeID")
#: Window style: a title bar with close and minimise buttons, no resizing frame and no maximise button.
CONTROL_STYLE = 0x00C00000 | 0x00080000 | 0x00020000 | 0x10000000      # WS_CAPTION | WS_SYSMENU | WS_MINIMIZEBOX | WS_VISIBLE
CONTROL_EXSTYLE = 0x00040000                                            # WS_EX_APPWINDOW: a button on the taskbar
CONTROL_LAYOUT = {"client": (412, 158), "lines": [(20, 16, 372, 24), (20, 42, 372, 24), (20, 68, 372, 24)],
                  "buttons": [(20, 106, 180, 34), (212, 106, 180, 34)]}      # device-independent pixels (96 dpi)


def control_window(url: str, on_stop, shown: threading.Event | None = None) -> None:
    """The small window of the default-browser path: three lines (BarcodeID runs in the browser, the address, closing
    stops it), "Open BarcodeID" (the address in the default browser again) and "Stop BarcodeID". Closing it or Stop calls
    `on_stop` (the server stops, nothing is asked). Win32 through ctypes, on the calling thread with its own message loop;
    that thread is aware of the DPI of each monitor, so the text stays sharp from 100 % to 200 %. It is shown without
    taking the focus from the browser that opens next; `shown` is set once it is on screen."""
    from ctypes import wintypes
    user32, gdi32, kernel32 = ctypes.windll.user32, ctypes.windll.gdi32, ctypes.windll.kernel32
    lresult = ctypes.c_ssize_t
    wndproc_t = ctypes.WINFUNCTYPE(lresult, wintypes.HWND, wintypes.UINT, wintypes.WPARAM, wintypes.LPARAM)

    class WNDCLASSEXW(ctypes.Structure):
        _fields_ = [("cbSize", wintypes.UINT), ("style", wintypes.UINT), ("lpfnWndProc", wndproc_t),
                    ("cbClsExtra", ctypes.c_int), ("cbWndExtra", ctypes.c_int), ("hInstance", wintypes.HINSTANCE),
                    ("hIcon", wintypes.HICON), ("hCursor", wintypes.HANDLE), ("hbrBackground", wintypes.HBRUSH),
                    ("lpszMenuName", wintypes.LPCWSTR), ("lpszClassName", wintypes.LPCWSTR), ("hIconSm", wintypes.HICON)]

    user32.SetThreadDpiAwarenessContext.restype = ctypes.c_void_p
    user32.SetThreadDpiAwarenessContext.argtypes = [ctypes.c_void_p]
    user32.SetThreadDpiAwarenessContext(ctypes.c_void_p(-4))           # per-monitor aware (v2), this thread only
    user32.DefWindowProcW.restype = lresult
    user32.DefWindowProcW.argtypes = [wintypes.HWND, wintypes.UINT, wintypes.WPARAM, wintypes.LPARAM]
    user32.CreateWindowExW.restype = wintypes.HWND
    user32.CreateWindowExW.argtypes = [wintypes.DWORD, wintypes.LPCWSTR, wintypes.LPCWSTR, wintypes.DWORD, ctypes.c_int,
                                       ctypes.c_int, ctypes.c_int, ctypes.c_int, wintypes.HWND, wintypes.HMENU,
                                       wintypes.HINSTANCE, wintypes.LPVOID]
    user32.SendMessageW.restype = lresult
    user32.SendMessageW.argtypes = [wintypes.HWND, wintypes.UINT, wintypes.WPARAM, wintypes.LPARAM]
    user32.LoadImageW.restype = wintypes.HANDLE
    user32.LoadImageW.argtypes = [wintypes.HINSTANCE, wintypes.LPCWSTR, wintypes.UINT, ctypes.c_int, ctypes.c_int, wintypes.UINT]
    user32.MoveWindow.argtypes = [wintypes.HWND, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, wintypes.BOOL]
    user32.SetWindowPos.argtypes = [wintypes.HWND, wintypes.HWND, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, wintypes.UINT]
    user32.GetDpiForWindow.argtypes = [wintypes.HWND]
    user32.AdjustWindowRectExForDpi.argtypes = [ctypes.POINTER(wintypes.RECT), wintypes.DWORD, wintypes.BOOL, wintypes.DWORD, wintypes.UINT]
    user32.SystemParametersInfoW.argtypes = [wintypes.UINT, wintypes.UINT, wintypes.LPVOID, wintypes.UINT]
    user32.DestroyWindow.argtypes = [wintypes.HWND]
    user32.ShowWindow.argtypes = [wintypes.HWND, ctypes.c_int]
    user32.GetMessageW.argtypes = [ctypes.POINTER(wintypes.MSG), wintypes.HWND, wintypes.UINT, wintypes.UINT]
    user32.TranslateMessage.argtypes = [ctypes.POINTER(wintypes.MSG)]
    user32.DispatchMessageW.argtypes = [ctypes.POINTER(wintypes.MSG)]
    user32.GetSysColorBrush.restype = wintypes.HBRUSH
    user32.LoadCursorW.restype = wintypes.HANDLE
    user32.LoadCursorW.argtypes = [wintypes.HINSTANCE, ctypes.c_void_p]
    gdi32.CreateFontW.restype = wintypes.HFONT
    gdi32.CreateFontW.argtypes = [ctypes.c_int] * 5 + [wintypes.DWORD] * 8 + [wintypes.LPCWSTR]
    gdi32.SetBkMode.argtypes = [wintypes.HDC, ctypes.c_int]
    gdi32.DeleteObject.argtypes = [wintypes.HGDIOBJ]
    kernel32.GetModuleHandleW.restype = wintypes.HMODULE

    state = {"font": None, "controls": []}
    instance = kernel32.GetModuleHandleW(None)
    white = user32.GetSysColorBrush(5)                                  # COLOR_WINDOW

    def layout(hwnd, dpi: int) -> None:
        scale = lambda v: int(round(v * dpi / 96))                      # noqa: E731
        font = gdi32.CreateFontW(-scale(10 * 96 // 72), 0, 0, 0, 400, 0, 0, 0, 1, 0, 0, 5, 0, "Segoe UI")
        boxes = CONTROL_LAYOUT["lines"] + CONTROL_LAYOUT["buttons"]
        for control, (x, y, w, h) in zip(state["controls"], boxes):
            user32.MoveWindow(control, scale(x), scale(y), scale(w), scale(h), True)
            user32.SendMessageW(control, 0x0030, font, 1)               # WM_SETFONT
        if state["font"]:
            gdi32.DeleteObject(state["font"])
        state["font"] = font
        for size, kind in ((32, 1), (16, 0)):                           # ICON_BIG, ICON_SMALL
            icon = user32.LoadImageW(None, str(ICON), 1, scale(size), scale(size), 0x10)   # IMAGE_ICON, LR_LOADFROMFILE
            if icon:
                user32.SendMessageW(hwnd, 0x0080, kind, icon)           # WM_SETICON

    def window_rect(dpi: int, centre=None):
        rect = wintypes.RECT(0, 0, *[int(round(v * dpi / 96)) for v in CONTROL_LAYOUT["client"]])
        user32.AdjustWindowRectExForDpi(ctypes.byref(rect), CONTROL_STYLE & ~0x10000000, False, CONTROL_EXSTYLE, dpi)
        w, h = rect.right - rect.left, rect.bottom - rect.top
        if centre is None:
            area = wintypes.RECT()
            user32.SystemParametersInfoW(0x30, 0, ctypes.byref(area), 0)  # SPI_GETWORKAREA, physical pixels here
            centre = ((area.left + area.right) // 2, (area.top + area.bottom) // 2)
        return centre[0] - w // 2, centre[1] - h // 2, w, h

    def proc(hwnd, msg, wparam, lparam):
        if msg == 0x0111:                                               # WM_COMMAND
            if wparam & 0xFFFF == 101:
                log("control window: Open BarcodeID")
                threading.Thread(target=webbrowser.open, args=(url,), daemon=True).start()
            elif wparam & 0xFFFF == 102:
                log("control window: Stop BarcodeID")
                user32.DestroyWindow(hwnd)
            return 0
        if msg == 0x0138:                                               # WM_CTLCOLORSTATIC: white, like the window
            gdi32.SetBkMode(wparam, 1)
            return white
        if msg == 0x02E0:                                               # WM_DPICHANGED: new monitor, new scale
            layout(hwnd, wparam & 0xFFFF)
            r = ctypes.cast(lparam, ctypes.POINTER(wintypes.RECT)).contents
            user32.SetWindowPos(hwnd, None, r.left, r.top, r.right - r.left, r.bottom - r.top, 0x0014)
            return 0
        if msg == 0x0002:                                               # WM_DESTROY (closed, or Stop)
            user32.PostQuitMessage(0)
            return 0
        return user32.DefWindowProcW(hwnd, msg, wparam, lparam)

    callback = wndproc_t(proc)
    klass = WNDCLASSEXW(ctypes.sizeof(WNDCLASSEXW), 0, callback, 0, 0, instance, None,
                        user32.LoadCursorW(None, ctypes.c_void_p(32512)), white, None, "BarcodeIDControl", None)
    user32.RegisterClassExW(ctypes.byref(klass))
    x, y, w, h = window_rect(user32.GetDpiForSystem())
    hwnd = user32.CreateWindowExW(CONTROL_EXSTYLE, "BarcodeIDControl", "BarcodeID", CONTROL_STYLE & ~0x10000000,
                                  x, y, w, h, None, None, instance, None)
    texts = [line.format(url=url) for line in CONTROL_LINES]
    for text in texts:                                                  # STATIC, left aligned, no prefix
        state["controls"].append(user32.CreateWindowExW(0, "STATIC", text, 0x50000000 | 0x80, 0, 0, 10, 10, hwnd, None,
                                                        instance, None))
    for number, label in zip((101, 102), CONTROL_BUTTONS):              # BS_PUSHBUTTON, tab stop
        state["controls"].append(user32.CreateWindowExW(0, "BUTTON", label, 0x50010000, 0, 0, 10, 10, hwnd,
                                                        wintypes.HMENU(number), instance, None))
    dpi = user32.GetDpiForWindow(hwnd)
    layout(hwnd, dpi)
    x, y, w, h = window_rect(dpi)
    user32.SetWindowPos(hwnd, None, x, y, w, h, 0x0014)                  # SWP_NOZORDER | SWP_NOACTIVATE
    user32.ShowWindow(hwnd, 4)                                          # SW_SHOWNOACTIVATE: the browser keeps the focus
    log(f"control window shown (dpi {dpi})")
    if shown is not None:
        shown.set()
    msg = wintypes.MSG()
    while user32.GetMessageW(ctypes.byref(msg), None, 0, 0) > 0:
        user32.TranslateMessage(ctypes.byref(msg))
        user32.DispatchMessageW(ctypes.byref(msg))
    on_stop()


def stop_from_control_window() -> None:
    log("the control window was closed; stopping; BarcodeID ends")
    os._exit(0)


def run_control_window(url: str, log_path: Path, shown: threading.Event) -> None:
    """The control window on its own thread. Without it nothing could stop BarcodeID, so a window that fails stops
    BarcodeID with the error dialog."""
    try:
        control_window(url, stop_from_control_window, shown)
    except Exception:  # noqa: BLE001 (never fail silently)
        log(traceback.format_exc())
        dialog(f"BarcodeID stopped because of an unexpected error. The details are in {log_path}.")
        os._exit(1)


def open_app_window(browsers, wait_url: str, data: Path, port: int, timeout_s: float):
    """Tries the app-window browsers in order. Returns (short name, process, profile, exe) of the one that opened the start
    page, or None. A browser that fails is ended with its whole process tree before the next one starts."""
    for short, full, exe, folder, path in browsers:
        profile = data / folder / f"port-{port}"           # one profile per port: a second BarcodeID gets its own window
        started = time.monotonic()
        try:
            process = subprocess.Popen(edge_command(path, wait_url, profile))
        except OSError as e:
            log(f"{full} did not start: {e}")
            continue
        log(f"{full} called {started - STARTED:.1f} s after the start: {path} (version {file_version(path)}) -> "
            f"{wait_url}, profile {profile}")
        reason = wait_for_edge(process, profile, timeout_s, short, started)
        if reason is None:
            return short, process, profile, exe
        log(f"next path: {reason}" + (f" (exit code {process.poll()})" if process.poll() is not None else ""))
        if not stop_edge(process, profile, exe):
            return "stuck", process, profile, exe
        log(f"every {exe} of the BarcodeID profile has ended; the profile is free")
    return None


def supervise(browsers, wait_url: str, data: Path, port: int, url: str, log_path: Path, timeout_s: float) -> None:
    try:
        note_server_start(url)
        chosen = open_app_window(browsers, wait_url, data, port, timeout_s)
        if chosen is not None and chosen[0] == "stuck":
            close_notifier()
            dialog("BarcodeID could not start: the browser did not close after it failed to open the BarcodeID window. "
                   f"The details are in {log_path}.")
            os._exit(1)
        if chosen is not None:
            short, process, profile, exe = chosen
            log(f"{short} app window open after {time.monotonic() - STARTED:.1f} s")
            log(f"final path: the {short} app window")
        else:
            # The default browser: a start page that still opens shows a sentence and never turns into the app.
            STATUS.update(state="browser")
            log("path: the default browser" + ("" if browsers else " (no app-window browser found)"))
            log("final path: the default browser with the small BarcodeID window")
            process = profile = exe = None
        close_notifier()
        if process is None:                          # the small BarcodeID window; closing it stops BarcodeID
            shown = threading.Event()
            threading.Thread(target=run_control_window, args=(url, log_path, shown), daemon=True).start()
            shown.wait(10)
        while True:
            if _stopping.is_set():
                return                               # the server stopped: main() reports it
            if process is not None and process.poll() is not None and not profile_in_use(profile):
                log("the window was closed before BarcodeID was ready; stopping")
                os._exit(0)
            if server_answers(url):                  # a fallback at the timeout still finds a server that is up
                break
            if time.monotonic() - STARTED > timeout_s * (len(browsers) + 1):
                STATUS.update(state="failed", message=f"The server did not answer within {timeout_s:.0f} seconds.")
                dialog(f"BarcodeID could not start: the server did not answer within {timeout_s:.0f} seconds. "
                       f"The details are in {log_path}.")
                if process is not None:
                    process.kill()
                os._exit(1)
            time.sleep(0.3)
        log(f"BarcodeID is running at {url} ({time.monotonic() - STARTED:.1f} s after the start)")
        if process is None:
            webbrowser.open(url)                     # the start page, if any, keeps saying "opened in your browser"
            return                                   # the BarcodeID window decides when BarcodeID stops
        STATUS.update(state="ready", url=url)
        code = process.wait()
        log(f"the first {exe} process ended (exit code {code})")
        while profile_in_use(profile):               # a browser that restarted itself still shows the window
            time.sleep(0.5)
        log("the BarcodeID window was closed; stopping; BarcodeID ends")
        os._exit(0)
    except Exception:  # noqa: BLE001 (never fail silently)
        log(traceback.format_exc())
        dialog(f"BarcodeID stopped because of an unexpected error. The details are in {log_path}.")
        os._exit(1)


def run_streamlit(port: int) -> int:
    os.chdir(SRC)
    sys.argv = ["streamlit", "run", str(SRC / "app.py"),
                f"--server.address={HOST}", f"--server.port={port}", "--server.headless=true",
                "--browser.gatherUsageStats=false", f"--browser.serverAddress={HOST}", f"--browser.serverPort={port}",
                "--server.fileWatcherType=none", "--server.runOnSave=false"]
    try:
        from streamlit.web import cli
        cli.main()
    except SystemExit as stop:
        return stop.code if isinstance(stop.code, int) else (0 if stop.code is None else 1)
    return 0


SITE = PACKAGE / "python" / "Lib" / "site-packages"
APP_MUTEX = "BarcodeIDRunning"     # held while BarcodeID runs; the installer (AppMutex) asks to close BarcodeID first
_mutex = None


def byte_code_cached() -> bool:
    """Whether the byte code of this installation is in the pycache folder already (Streamlit's as the sample)."""
    import importlib.util
    return Path(importlib.util.cache_from_source(str(SITE / "streamlit" / "__init__.py"))).is_file()


def precompile() -> int:
    """`launch_barcodeid.py --precompile` (the installer): byte code of the libraries and of BarcodeID into the pycache
    folder, so the first start compiles nothing. 0 when every file compiled."""
    import compileall
    ok = True
    for folder in (SITE, SRC):
        ok = bool(compileall.compile_dir(str(folder), quiet=1, workers=1)) and ok
    return 0 if ok else 1


def main() -> int:
    global _mutex
    _mutex = ctypes.windll.kernel32.CreateMutexW(None, False, APP_MUTEX)
    data = data_dir()
    if not byte_code_cached():
        STATUS["note"] = FIRST_START_NOTE
    port = next((p for p in PORTS if port_is_free(p)), None)
    log_path = data / "logs"                          # the dialogs point here: barcodeid.log and the server log
    open_log(log_path, port)
    log_session_start(port)
    if port is None:
        dialog(f"BarcodeID could not start: ports {PORTS[0]} to {PORTS[-1]} on this computer are all in use. "
               "Close a BarcodeID window you no longer need and start BarcodeID again.")
        return 1
    url = f"http://{HOST}:{port}"
    os.environ["BARCODEID_WORKSPACE"] = str(data / "workspace")
    # Streamlit's own messages go to barcodeid_<port>.log, never to barcodeid.log (pythonw writes nowhere else)
    server_log = open(log_path / f"barcodeid_{port}.log", "w", encoding="utf-8", buffering=1)
    os.dup2(server_log.fileno(), 1)
    os.dup2(server_log.fileno(), 2)
    sys.stdout = sys.stderr = server_log
    log(f"server messages: {log_path / f'barcodeid_{port}.log'}")
    try:
        timeout_s = float(os.environ.get("BARCODEID_START_TIMEOUT", "60"))
    except ValueError:
        timeout_s = 60.0
    wait_url = start_wait_page()
    browsers = app_browsers()                         # Edge, then Chrome, as app windows; else the default browser
    log("app-window browsers found: " + (", ".join(f"{b[1]} ({b[4]})" for b in browsers) or "none"))
    threading.Thread(target=supervise, args=(browsers, wait_url, data, port, url, log_path, timeout_s), daemon=True).start()
    code = run_streamlit(port)
    _stopping.set()
    log(f"the server stopped (exit code {code}); BarcodeID ends")
    if code or STATUS["state"] != "ready":            # a server that stops by itself is an error
        STATUS.update(state="failed", message="The server stopped.")
        dialog(f"BarcodeID stopped unexpectedly. The details are in {log_path}.")
    os._exit(1)


if __name__ == "__main__":
    if sys.argv[1:] == ["--precompile"]:
        sys.exit(precompile())
    try:
        sys.exit(main())
    except Exception:  # noqa: BLE001
        log(traceback.format_exc())
        dialog("BarcodeID could not start because of an unexpected error. The details are in "
               f"{data_dir() / 'logs'}.")
        sys.exit(1)
