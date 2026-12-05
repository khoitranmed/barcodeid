"""The runtime of BarcodeID v1.0 (D84-20).

streamlit is pinned to one release, the release of the locks: the interface is checked on exactly that version, so
src/requirements.txt, the extras of pyproject.toml and both lock files name the same release."""
from __future__ import annotations

import re
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "src"


def _pins(path: Path, name: str) -> list[str]:
    return re.findall(rf"^{name}==([0-9][^\s;\\]*)", path.read_text(encoding="utf-8"), re.M)


def test_streamlit_is_pinned_to_the_locked_release_everywhere():
    locked = _pins(SRC / "requirements.lock", "streamlit")
    assert len(locked) == 1, locked
    version = locked[0]
    assert _pins(SRC / "requirements-dev.lock", "streamlit") == [version]
    req = (SRC / "requirements.txt").read_text(encoding="utf-8").splitlines()
    assert [line for line in req if line.startswith("streamlit")] == [f"streamlit=={version}"]
    extras = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]["optional-dependencies"]
    named = [dep for deps in extras.values() for dep in deps if re.match(r"streamlit\b", dep)]
    assert named == [f"streamlit=={version}"], named


#: A statement that something runs on Python 3.9 ("Python 3.9", "3.9+", "3.9-3.13", ">=3.9").
PY39 = re.compile(r"python\s*v?3\.9(?!\d)|(?<![\d.])3\.9\s*\+|(?<![\d.])3\.9\s*[-–]\s*3\.\d|>=\s*3\.9(?!\d)", re.I)
TEXT_SUFFIXES = (".md", ".txt", ".toml", ".yml", ".yaml", ".bat", ".sh", ".ps1", ".ini", ".cfg")


def _public_text_files() -> list[str]:
    """Non-.py text files of the public layer: release/manifest_R.txt in the repository; every file in an exported
    tree (which has no release/ folder), except the Python of the Windows package."""
    manifest = ROOT / "release" / "manifest_R.txt"
    if manifest.is_file():
        rels = manifest.read_text(encoding="utf-8").splitlines()
    else:
        rels = [p.relative_to(ROOT).as_posix() for p in ROOT.rglob("*") if p.is_file()]
        rels = [r for r in rels if not r.startswith(("python/", ".git/"))]
    return sorted(r for r in rels if r.endswith(TEXT_SUFFIXES) or r.rsplit("/", 1)[-1] == "Dockerfile")


def test_no_public_text_says_the_web_interface_runs_on_python_3_9():
    """The pinned streamlit needs Python 3.10 or later; only the command line (numpy only) runs on 3.9. A line may
    name 3.9 only when it speaks of the command line, or as the requires-python of the core package."""
    hits = []
    for rel in _public_text_files():
        for i, line in enumerate((ROOT / rel).read_text(encoding="utf-8").splitlines(), 1):
            if not PY39.search(line):
                continue
            if "command line" in line.lower() or line.strip() == 'requires-python = ">=3.9"':
                continue
            hits.append(f"{rel}:{i}: {line.strip()}")
    assert hits == [], hits


def test_python_3_9_rule_cases():
    for text in ("Please install Python 3.9+", "(Python 3.9–3.13)", "Deploy on 3.9+.", "needs Python >=3.9"):
        assert PY39.search(text), text
    for text in ("Python 3.10 or later", "Python 3.11", "version 13.9+", "pandas 3.0.6"):
        assert not PY39.search(text), text


# ── the launcher of the Windows package (windows/BarcodeID.bat, windows/launch_barcodeid.py) ─────────────────────────

WINDOWS = ROOT / "windows"
PACKAGE_PYTHONW = '"%~dp0app\\python\\pythonw.exe"'


def test_the_batch_file_starts_the_package_pythonw_and_exits():
    bat = (WINDOWS / "BarcodeID.bat").read_text(encoding="utf-8")
    assert bat.isascii()
    lines = [line.strip() for line in bat.splitlines() if line.strip()]
    commands = [line for line in lines if not line.lower().startswith("rem ")]
    calls = [line for line in commands if re.search(r"(?i)\b(python|pythonw|py|pip)(\.exe)?\b", line)]
    assert calls and all(PACKAGE_PYTHONW in line for line in calls), calls
    assert f'start "" {PACKAGE_PYTHONW} "%~dp0app\\windows\\launch_barcodeid.py"' in commands
    assert commands[commands.index(f'start "" {PACKAGE_PYTHONW} "%~dp0app\\windows\\launch_barcodeid.py"') + 1] == "exit /b 0"
    assert not re.search(r"(?m)^\s*:", bat), "no labels: the file is stored with LF line endings"
    message = [line for line in commands if "MessageBox" in line]
    assert len(message) == 1 and "BarcodeID-v1.0-windows-x64.zip" in message[0] and "Releases page" in message[0]


def _launcher():
    import importlib.util
    spec = importlib.util.spec_from_file_location("launch_barcodeid", WINDOWS / "launch_barcodeid.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)                      # an import changes nothing in sys (pinned below)
    return module


def test_the_launcher_listens_on_127_0_0_1_only_and_tries_ports_8501_to_8510():
    launcher = _launcher()
    assert launcher.HOST == "127.0.0.1" and list(launcher.PORTS) == list(range(8501, 8511))
    text = (WINDOWS / "launch_barcodeid.py").read_text(encoding="utf-8").replace('f"', '"')
    for needle in ('"--server.address={HOST}"', '"--server.headless=true"', '"--browser.gatherUsageStats=false"',
                   "ThreadingHTTPServer((HOST, 0)", "cli.main()",
                   '"BarcodeID is running in your web browser."', '"{url}"',
                   '"Close this window to stop BarcodeID."'):         # the small BarcodeID window (D84-25 D1)
        assert needle in text, needle


def test_a_port_in_use_is_not_free():
    import socket
    launcher = _launcher()
    with socket.socket() as server:
        server.bind(("127.0.0.1", 0))
        server.listen(1)
        port = server.getsockname()[1]
        assert not launcher.port_is_free(port)
    assert launcher.port_is_free(port)


def test_the_launcher_writes_nothing_into_the_program_folder(monkeypatch, tmp_path):
    import ast
    tree = ast.parse((WINDOWS / "launch_barcodeid.py").read_text(encoding="utf-8"))
    body = [node for node in tree.body if not (isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant))]
    assert [ast.unparse(node) for node in body[:2]] == ["import os", "import sys"]
    run = body[2]                                     # only a run of the file, before any other import
    assert isinstance(run, ast.If) and ast.unparse(run.test) == "__name__ == '__main__'" and not run.orelse
    assert len(run.body) == 2
    prefix = ast.unparse(run.body[0])                 # D84-22 S1: byte code under %LOCALAPPDATA%\BarcodeID\pycache
    assert prefix.startswith("sys.pycache_prefix = ") and "'LOCALAPPDATA'" in prefix and "'BarcodeID', 'pycache'" in prefix
    assert ast.unparse(run.body[1]) == "sys.dont_write_bytecode = False"   # the embeddable Python starts with it True
    launcher = _launcher()
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path))
    assert launcher.data_dir() == tmp_path / "BarcodeID"
    text = (WINDOWS / "launch_barcodeid.py").read_text(encoding="utf-8")
    assert 'os.environ["BARCODEID_WORKSPACE"] = str(data / "workspace")' in text
    assert 'data / "logs"' in text and 'profile = data / folder / f"port-{port}"' in text   # edge\ or chrome\ (D84-25 D2)


def test_importing_the_launcher_writes_nothing_under_localappdata(monkeypatch, tmp_path):
    """Only a run of the launcher sends byte code to %LOCALAPPDATA%\\BarcodeID\\pycache; importing it (as the tests do)
    changes neither sys.pycache_prefix nor byte code writing, and creates nothing under %LOCALAPPDATA%."""
    import ast
    import sys
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path))
    before = (sys.pycache_prefix, sys.dont_write_bytecode)
    launcher = _launcher()
    assert (sys.pycache_prefix, sys.dont_write_bytecode) == before
    assert launcher.data_dir() == tmp_path / "BarcodeID"
    assert list(tmp_path.iterdir()) == []
    # a run executes the same first statements as __main__: the prefix goes under that LOCALAPPDATA
    tree = ast.parse((WINDOWS / "launch_barcodeid.py").read_text(encoding="utf-8"))
    body = [node for node in tree.body if not (isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant))]
    head = compile(ast.Module(body=body[:3], type_ignores=[]), "launch_barcodeid.py", "exec")
    try:
        exec(head, {"__name__": "__main__"})
        run = (sys.pycache_prefix, sys.dont_write_bytecode)
    finally:
        sys.pycache_prefix, sys.dont_write_bytecode = before
    assert run == (str(tmp_path / "BarcodeID" / "pycache"), False)
    assert list(tmp_path.iterdir()) == []


def test_edge_opens_an_app_window_when_found_and_the_default_browser_is_used_when_not(monkeypatch, tmp_path):
    import sys
    import types
    launcher = _launcher()
    edge = tmp_path / "Microsoft" / "Edge" / "Application" / "msedge.exe"
    edge.parent.mkdir(parents=True)
    edge.write_bytes(b"")
    no_registry = types.ModuleType("winreg")
    no_registry.HKEY_LOCAL_MACHINE, no_registry.HKEY_CURRENT_USER = 1, 2

    def _missing(*args):
        raise OSError("no key")
    no_registry.OpenKey = _missing
    monkeypatch.setitem(sys.modules, "winreg", no_registry)
    monkeypatch.delenv("BARCODEID_EDGE", raising=False)
    for var in ("ProgramFiles(x86)", "ProgramFiles", "LOCALAPPDATA"):
        monkeypatch.setenv(var, str(tmp_path / "nowhere"))
    assert launcher.find_edge() is None                                   # no Edge: the default browser
    monkeypatch.setenv("ProgramFiles(x86)", str(tmp_path))
    assert launcher.find_edge() == str(edge)                              # the standard install folder
    monkeypatch.setenv("BARCODEID_EDGE", "none")
    assert launcher.find_edge() is None
    monkeypatch.setenv("BARCODEID_EDGE", str(tmp_path / "missing.exe"))
    assert launcher.find_edge() is None
    monkeypatch.delenv("BARCODEID_EDGE_EXTRA_ARGS", raising=False)
    command = launcher.edge_command(str(edge), "http://127.0.0.1:50000/", tmp_path / "profile", (1293, 895, 10, 20))
    assert command[0] == str(edge) and "--app=http://127.0.0.1:50000/" in command
    assert "--window-size=1293,895" in command and "--window-position=10,20" in command
    for switch in (f"--user-data-dir={tmp_path / 'profile'}", "--no-first-run", "--disable-sync", "--disable-extensions"):
        assert switch in command, switch


def test_the_app_window_and_the_browser_never_open_both():
    """The launcher waits for its Edge as long as Edge runs on its profile (up to the start timeout) and falls back to
    the default browser only without Edge, when Edge exited without opening the start page, or at the timeout. The
    fallback first ends every Edge of the profile, and a start page that still opens never turns into the app."""
    launcher = _launcher()
    decide = launcher.edge_decision
    assert decide(False, False, False, 0, 60) == "next: no Microsoft Edge found"
    assert decide(False, False, False, 0, 60, "Chrome") == "next: no Google Chrome found"
    assert decide(True, True, True, 59, 60) == "window" and decide(True, True, False, 70, 60) == "window"
    assert decide(True, False, True, 40, 60) == "wait"                                   # a slow Edge is waited for
    assert decide(True, False, False, 3, 60) == "next: Edge exited without opening the start page"
    assert decide(True, False, True, 60, 60) == "next: Edge did not open the start page within 60 s"
    assert launcher.EDGE_NOTICE_S == 5 and not hasattr(launcher, "EDGE_WAIT_S")
    # D84-25 D3: an Edge that ends its first process (an update, a restart) is waited for 20 s before the next path
    assert launcher.EDGE_GONE_GRACE_S == 20
    text = (WINDOWS / "launch_barcodeid.py").read_text(encoding="utf-8")
    attempts = text[text.index("def open_app_window("):text.index("def supervise(")]
    # a browser that failed is ended (its whole tree, the profile free) before the next one is tried
    assert attempts.index("reason = wait_for_edge(") < attempts.index("stop_edge(process, profile, exe)") < attempts.index("return None")
    supervise = text[text.index("def supervise("):text.index("def run_streamlit(")]
    order = [supervise.index(s) for s in ("open_app_window(browsers, wait_url, data, port, timeout_s)",
                                          'STATUS.update(state="browser")', "webbrowser.open(url)",
                                          'STATUS.update(state="ready", url=url)')]
    assert order == sorted(order), order                  # app windows first; the default browser only after them
    page = launcher.WAIT_PAGE
    assert "if(s.state==='browser')" in page and page.index("s.state==='browser'") < page.index("s.state==='ready'")
    assert '"/F", "/T", "/PID"' in text and text.count("creationflags=NO_WINDOW") >= 3


def test_the_default_browser_path_shows_the_barcodeid_window_and_never_a_console():
    """D84-25 D1: no launcher path creates a console. The default-browser path shows a small window titled BarcodeID
    (three lines, "Open BarcodeID", "Stop BarcodeID"); closing it or Stop ends BarcodeID without a question. It is on
    the taskbar, cannot be resized, follows the DPI of its monitor and does not take the focus from the browser."""
    launcher = _launcher()
    text = (WINDOWS / "launch_barcodeid.py").read_text(encoding="utf-8")
    assert "AllocConsole" not in text and "CONOUT$" not in text and "show_console" not in text
    assert launcher.CONTROL_LINES == ("BarcodeID is running in your web browser.", "{url}",
                                      "Close this window to stop BarcodeID.")
    assert launcher.CONTROL_BUTTONS == ("Open BarcodeID", "Stop BarcodeID")
    style, ex_style = launcher.CONTROL_STYLE, launcher.CONTROL_EXSTYLE
    assert style & 0x00C00000 and style & 0x00080000 and style & 0x00020000     # title bar, close (X), minimise
    assert not style & 0x00040000 and not style & 0x00010000                   # no resizing frame, no maximise
    assert ex_style & 0x00040000                                               # a button on the taskbar
    window = text[text.index("def control_window("):text.index("def stop_from_control_window(")]
    assert '"BarcodeID", CONTROL_STYLE' in window and "str(ICON)" in window and "0x0080" in window   # title, icon B
    assert "SetThreadDpiAwarenessContext(ctypes.c_void_p(-4))" in window and "0x02E0" in window      # per-monitor DPI
    assert "user32.ShowWindow(hwnd, 4)" in window and "MessageBox" not in window   # no focus taken, nothing asked
    assert "webbrowser.open, args=(url,)" in window and "user32.DestroyWindow(hwnd)" in window      # Open, Stop
    assert window.index("while user32.GetMessageW(") < window.index("on_stop()")                    # closed: stop
    stop = text[text.index("def stop_from_control_window("):text.index("def run_control_window(")]
    assert "os._exit(0)" in stop
    supervise = text[text.index("def supervise("):text.index("def run_streamlit(")]
    order = [supervise.index(s) for s in ('STATUS.update(state="browser")', "target=run_control_window",
                                          "webbrowser.open(url)")]
    assert order == sorted(order), order                  # the window first, then the address in the browser

def test_the_waiting_window_names_no_browser():
    """The waiting window stays while Edge, then Chrome, is tried: its sentence names neither of them, and no other text
    of the launcher's windows or start page names a browser it may not be using."""
    import ast
    launcher = _launcher()
    assert launcher.SLOW_WINDOW_NOTE == ("BarcodeID is starting. The BarcodeID window is taking longer than usual to open; "
                                         "please wait.")
    assert not hasattr(launcher, "EDGE_SLOW_NOTE")
    text = (WINDOWS / "launch_barcodeid.py").read_text(encoding="utf-8")
    assert "notify(SLOW_WINDOW_NOTE)" in text and text.count("notify(") == 2      # the definition and this one call
    shown = [launcher.SLOW_WINDOW_NOTE, launcher.FIRST_START_NOTE, launcher.WAIT_PAGE, *launcher.CONTROL_LINES,
             *launcher.CONTROL_BUTTONS]
    for sentence in shown:
        assert "Edge" not in sentence and "Chrome" not in sentence, sentence
    for node in ast.walk(ast.parse(text)):                    # no other string shown to the user names "Microsoft Edge"
        if isinstance(node, ast.Call) and getattr(node.func, "id", "") in ("notify", "dialog"):
            for arg in ast.walk(node):
                if isinstance(arg, ast.Constant) and isinstance(arg.value, str):
                    assert "Microsoft Edge" not in arg.value, arg.value

def test_waiting_for_edge_ends_with_the_window_or_a_reason(monkeypatch, tmp_path):
    import time
    launcher = _launcher()
    monkeypatch.setattr(launcher, "notify", lambda text, seconds=0: None)      # no waiting window during the tests
    monkeypatch.setattr(launcher, "EDGE_GONE_GRACE_S", 1.0)                    # the 20 s grace, shortened for the test

    class Exited:
        pid = 0

        def poll(self):
            return 3

    class Running(Exited):
        def poll(self):
            return None

    start = time.monotonic()
    assert launcher.wait_for_edge(Exited(), tmp_path, 60) == "Edge exited without opening the start page"
    assert time.monotonic() - start < launcher.EDGE_GONE_GRACE_S + 2                     # no wait for the timeout
    assert launcher.wait_for_edge(None, tmp_path, 60) == "no Microsoft Edge found"
    assert launcher.wait_for_edge(Running(), tmp_path, 0) == "Edge did not open the start page within 0 s"
    launcher._page_opened.set()
    assert launcher.wait_for_edge(Running(), tmp_path, 60) is None
    assert launcher.wait_for_edge(Exited(), tmp_path, 60) is None                         # the page is open: the window


def test_edge_then_chrome_as_app_windows_then_the_default_browser(monkeypatch, tmp_path):
    """D84-25 D2: Microsoft Edge, then Google Chrome, each as an app window with its own profile folder; no other
    browser; without both, the default browser. BARCODEID_CHROME works like BARCODEID_EDGE."""
    launcher = _launcher()
    assert [(b[0], b[2], b[3]) for b in launcher.APP_BROWSERS] == [("Edge", "msedge.exe", "edge"), ("Chrome", "chrome.exe", "chrome")]
    edge, chrome = tmp_path / "msedge.exe", tmp_path / "chrome.exe"
    edge.write_bytes(b"")
    chrome.write_bytes(b"")
    monkeypatch.setenv("BARCODEID_EDGE", str(edge))
    monkeypatch.setenv("BARCODEID_CHROME", str(chrome))
    assert [(b[0], b[4]) for b in launcher.app_browsers()] == [("Edge", str(edge)), ("Chrome", str(chrome))]
    monkeypatch.setenv("BARCODEID_EDGE", "none")
    assert [b[0] for b in launcher.app_browsers()] == ["Chrome"]
    monkeypatch.setenv("BARCODEID_CHROME", "none")
    assert launcher.app_browsers() == []                                            # the default browser
    command = launcher.edge_command(str(chrome), "http://127.0.0.1:50000/", tmp_path / "chrome" / "port-8501", (1293, 895, 0, 0))
    assert command[0] == str(chrome) and "--app=http://127.0.0.1:50000/" in command
    assert f"--user-data-dir={tmp_path / 'chrome' / 'port-8501'}" in command


def test_edge_is_looked_for_in_the_install_folders_and_app_paths(monkeypatch, tmp_path):
    """D84-25 D3: the places probed for msedge.exe, in order, each reported for the log."""
    import sys
    import types
    launcher = _launcher()
    fake = types.ModuleType("winreg")
    fake.HKEY_LOCAL_MACHINE, fake.HKEY_CURRENT_USER = 1, 2
    opened = []

    class _Key:
        def __init__(self, *args):
            opened.append(args)
            if args[0] == 2:
                raise OSError("no key")

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False
    fake.OpenKey = _Key
    fake.QueryValue = lambda key, name: str(tmp_path / "AppPaths" / "msedge.exe")
    monkeypatch.setitem(sys.modules, "winreg", fake)
    monkeypatch.delenv("BARCODEID_EDGE", raising=False)
    for var in ("ProgramFiles(x86)", "ProgramFiles", "LOCALAPPDATA"):
        monkeypatch.setenv(var, str(tmp_path / var))
    probes = launcher.browser_probes("BARCODEID_EDGE", launcher.EDGE_FOLDERS, "msedge.exe")
    assert [place for place, _ in probes] == ["ProgramFiles(x86)", "ProgramFiles", "LOCALAPPDATA", "App Paths HKLM 64-bit",
                                              "App Paths HKLM 32-bit", "App Paths HKCU"]
    assert probes[2][1] == str(tmp_path / "LOCALAPPDATA" / "Microsoft" / "Edge" / "Application" / "msedge.exe")
    assert probes[-1][1] == "(no entry)" and [a[3] & 0x300 for a in opened] == [0x100, 0x200, 0]
    assert launcher.find_edge() is None                                              # none of them is a file
    user = tmp_path / "LOCALAPPDATA" / "Microsoft" / "Edge" / "Application"
    user.mkdir(parents=True)
    (user / "msedge.exe").write_bytes(b"")
    assert launcher.find_edge() == str(user / "msedge.exe")                          # an Edge installed for this user


def _close_log(launcher) -> None:
    if launcher._log_file is not None:
        launcher._log_file.close()
        launcher._log_file = None


def test_the_launcher_keeps_one_log_appended_and_rotated_at_200_kb(tmp_path):
    """D84-25 D4: %LOCALAPPDATA%\\BarcodeID\\logs\\barcodeid.log, appended at each open; above 200 KB it becomes
    barcodeid.1.log at the next open, barcodeid.1.log becomes barcodeid.2.log, and no more than three files are kept."""
    import os
    import re
    launcher = _launcher()
    assert (launcher.LOG_NAME, launcher.LOG_ROTATE_BYTES, launcher.LOG_KEEP) == ("barcodeid.log", 200 * 1024, 3)
    logs = tmp_path / "logs"
    for port, text in ((8501, "first open"), (8502, "second open")):
        assert launcher.open_log(logs, port) == logs / "barcodeid.log"
        launcher.log(text)
        _close_log(launcher)
    lines = (logs / "barcodeid.log").read_text(encoding="utf-8").splitlines()
    assert [re.sub(r"^\S+ \S+ \[launcher (\d+) pid \d+\] ", r"\1 ", line) for line in lines] == [
        "8501 first open", "8502 second open"]                                     # appended, port and pid on each line
    current = logs / "barcodeid.log"
    current.write_bytes(b"a" * (200 * 1024))
    launcher.rotate_logs(logs)
    assert sorted(f.name for f in logs.iterdir()) == ["barcodeid.log"]              # 200 KB exactly: no rotation
    current.write_bytes(b"b" * (200 * 1024 + 1))
    launcher.rotate_logs(logs)
    assert sorted(f.name for f in logs.iterdir()) == ["barcodeid.1.log"] and (logs / "barcodeid.1.log").read_bytes()[:1] == b"b"
    current.write_bytes(b"c" * (200 * 1024 + 1))
    launcher.rotate_logs(logs)
    current.write_bytes(b"d" * (200 * 1024 + 1))
    launcher.rotate_logs(logs)
    assert sorted(f.name for f in logs.iterdir()) == ["barcodeid.1.log", "barcodeid.2.log"]
    assert [(logs / n).read_bytes()[:1] for n in ("barcodeid.1.log", "barcodeid.2.log")] == [b"d", b"c"]   # "b" is gone
    launcher.open_log(logs, 8501)
    launcher.log("after the rotation")
    _close_log(launcher)
    assert current.read_text(encoding="utf-8").endswith("after the rotation\n") and len(list(logs.iterdir())) == 3
    if os.name == "nt":                                 # another BarcodeID still writing: nothing moves, both append
        current.write_bytes(b"e" * (200 * 1024 + 1))
        with open(current, "a", encoding="utf-8"):
            launcher.rotate_logs(logs)
        assert current.stat().st_size == 200 * 1024 + 1 and (logs / "barcodeid.1.log").read_bytes()[:1] == b"d"
    text = (WINDOWS / "launch_barcodeid.py").read_text(encoding="utf-8")
    assert 'log_path = data / "logs"' in text and "open_log(log_path, port)" in text


def test_the_log_records_the_start_and_never_sequence_content(monkeypatch, tmp_path):
    """D84-25 D4: each open writes the BarcodeID and Windows versions, the install folder, every place a browser was
    looked for with its result, the browser used with its file version, the steps with their exit codes, why a path
    was left and the final path. Only the launcher writes barcodeid.log; the server and the app never do, so no
    sequence name, sequence content or uploaded file name can reach it."""
    import re
    launcher = _launcher()
    chrome = tmp_path / "chrome.exe"
    chrome.write_bytes(b"")
    monkeypatch.setenv("BARCODEID_EDGE", "none")
    monkeypatch.setenv("BARCODEID_CHROME", str(chrome))
    launcher.open_log(tmp_path / "logs", 8501)
    launcher.log_session_start(8501)
    assert [b[0] for b in launcher.app_browsers()] == ["Chrome"]
    _close_log(launcher)
    log = (tmp_path / "logs" / "barcodeid.log").read_text(encoding="utf-8")
    assert all(re.match(r"^\d{4}-\d\d-\d\d \d\d:\d\d:\d\d \[launcher 8501 pid \d+\] ", line) for line in log.splitlines())
    for expected in ("===== BarcodeID 1.0 opens", "Windows: Windows", f"install folder: {launcher.PACKAGE.parent}",
                     "Edge looked for in BARCODEID_EDGE: none (this browser is not used)",
                     f"Chrome looked for in BARCODEID_CHROME: {chrome}: found"):
        assert expected in log, expected
    assert launcher.file_version(str(tmp_path / "missing.exe")) == "unknown"
    text = (WINDOWS / "launch_barcodeid.py").read_text(encoding="utf-8")
    for step in ("(version {file_version(path)})", "next path: {reason}", "(exit code {process.poll()})",
                 "final path: the {short} app window", "final path: the default browser", "the first {exe} process ended (exit code",
                 "the server stopped (exit code {code})"):
        assert step in text, step
    # the server's messages go to barcodeid_<port>.log, the launcher's lines only to barcodeid.log
    assert 'server_log = open(log_path / f"barcodeid_{port}.log", "w"' in text and "os.dup2(server_log.fileno(), 1)" in text
    assert "_log_file.fileno()" not in text
    assert not [f.name for f in SRC.rglob("*.py") if not any(part.startswith("tests") for part in f.relative_to(SRC).parts)
                and "barcodeid.log" in f.read_text(encoding="utf-8")]          # the app and the engine never name it
    # the example sequences: none of their names and none of their content in a log of an open
    fasta = (ROOT / "examples" / "smoke_queries.fasta").read_text(encoding="utf-8")
    names = re.findall(r"^>(\S+)", fasta, re.M)
    seqs = [s.replace("\n", "") for s in re.split(r"^>.*$", fasta, flags=re.M) if s.strip()]
    assert len(names) == 16 and len(seqs) == 16
    for name in names:
        assert name not in log and name.split("|")[0] not in log
    assert not any(seq[i:i + 12] in log for seq in seqs for i in range(0, len(seq) - 12, 12))

def test_a_profile_is_in_use_only_while_its_lockfile_is_held(tmp_path):
    launcher = _launcher()
    assert not launcher.profile_in_use(tmp_path)
    (tmp_path / "lockfile").write_bytes(b"")
    assert not launcher.profile_in_use(tmp_path)                          # left behind, not held


# ── the build script of the Windows package (windows/build_windows_bundle.ps1) and its README ─────────────────────────

def test_the_build_script_pins_the_python_package_and_installs_only_hashed_wheels():
    ps1 = (WINDOWS / "build_windows_bundle.ps1").read_text(encoding="utf-8")
    assert ps1.isascii()
    assert re.search(r"(?m)^\$PyZipName = 'python-3\.11\.\d+-embed-amd64\.zip'$", ps1)
    assert re.search(r"(?m)^\$PyZipSha256 = '[0-9a-f]{64}'$", ps1)
    for needle in ("'--require-hashes'", "'--only-binary=:all:'", "'--no-deps'", "'--target'", "'win_amd64'",
                   "'cp311'", "'src\\requirements.lock'", "$MaxRelativePath = 180", "'RELEASE_TREE.json'"):
        assert needle in ps1, needle
    assert "requirements-dev" not in ps1


def test_the_package_ships_no_byte_code():
    """D84-22 S1: no .pyc in the package; the launcher writes byte code under %LOCALAPPDATA%\\BarcodeID\\pycache."""
    ps1 = (WINDOWS / "build_windows_bundle.ps1").read_text(encoding="utf-8")
    assert "compileall" not in ps1
    assert "Fail '.pyc files must not be in the package'" in ps1


def test_the_package_root_holds_three_items_and_app_holds_only_run_time_files():
    """D84-21 G1: BarcodeID.bat, README.txt and app\\ at the root; app\\ gets the tree files the app needs at run time."""
    ps1 = (WINDOWS / "build_windows_bundle.ps1").read_text(encoding="utf-8")
    assert "($root -join '|') -ne 'app|BarcodeID.bat|README.txt'" in ps1
    block = ps1[ps1.index("$RunTimeFiles = @(") + len("$RunTimeFiles = @("):]
    patterns = re.findall(r"'([^']+)'", block[:block.index(")\n")])
    in_app = lambda rel: any(re.search(p, rel) for p in patterns)                      # noqa: E731
    for rel in ("LICENSE", "examples/smoke_queries.fasta", "src/app.py", "src/barcodeid_engine.py", "src/db_registry.py",
                "src/barcodeid/cli.py", "src/data/ref.fasta", "src/.streamlit/config.toml",
                "windows/launch_barcodeid.py", "windows/barcodeid.ico"):
        assert in_app(rel), rel
    for rel in (".gitattributes", ".gitignore", "README.md", "pyproject.toml", "setup.py", "environment.yml",
                "src/tests/test_release_runtime.py", "src/Dockerfile", "src/docker-compose.yml", "src/.dockerignore",
                "src/make_web_bundle.py", "src/requirements.lock", "windows/build_windows_bundle.ps1",
                "windows/make_icon.py", "windows/BarcodeID.bat", "windows/README.txt"):
        assert not in_app(rel), rel
    launcher = (WINDOWS / "launch_barcodeid.py").read_text(encoding="utf-8")
    assert "PACKAGE = Path(__file__).resolve().parents[1]" in launcher     # app\windows\ -> app\, beside src\


def test_the_package_readme_says_how_to_open_and_stop_and_what_it_does_on_the_network():
    text = (WINDOWS / "README.txt").read_text(encoding="utf-8")
    assert text.isascii()
    for needle in ("BarcodeID-v1.0-windows-x64.zip", "double-click BarcodeID.bat", "Close the BarcodeID window",
                   "It needs no network; your sequences are analysed on this computer",
                   "The BarcodeID window is provided by Microsoft Edge", "BarcodeID does not control this",
                   "Windows protected your PC",
                   "%LOCALAPPDATA%\\BarcodeID", "delete the folder %LOCALAPPDATA%\\BarcodeID", "default web browser",
                   "The full source code"):
        assert needle in text, needle
    readme = (ROOT / "README.md").read_text(encoding="utf-8") if (ROOT / "README.md").is_file() else ""
    if readme:                       # the repository and an exported tree (the package carries README.txt only)
        section = readme[readme.index("## Install BarcodeID on Windows"):readme.index("## For advanced users")]
        for needle in ("BarcodeID-v1.0-Setup.exe", "needs no administrator rights", "Start menu", "close its window",
                       "Uninstall", "### Without installing", "BarcodeID-v1.0-windows-x64.zip", "BarcodeID.bat",
                       "%LOCALAPPDATA%\\BarcodeID", "Windows protected your PC", "windows/build_windows_bundle.ps1",
                       "windows/BarcodeID.iss"):
            assert needle in section, needle
    for needle in ("BarcodeID-v1.0-Setup.exe", "Start menu", "Settings > Apps > Installed apps",
                   "asks whether to delete your results and reference databases"):
        assert needle in text, needle


def test_the_readmes_describe_edge_then_chrome_then_the_small_window_and_the_log():
    """D84-25 D5: both READMEs name the order (Edge, then Chrome, then the default browser with the small BarcodeID
    window), how that window stops BarcodeID, and barcodeid.log for support; no console is mentioned."""
    text = (WINDOWS / "README.txt").read_text(encoding="utf-8")
    for needle in ("Microsoft Edge without tabs or address bar, or Google Chrome in the same way",
                   "If neither Microsoft Edge nor Google Chrome can show that window", 'small window titled "BarcodeID"',
                   '"Open BarcodeID"', '"Stop BarcodeID"', "Closing that small window also stops BarcodeID",
                   "%LOCALAPPDATA%\\BarcodeID\\chrome", "its browser profiles",
                   "If you need help, send the file barcodeid.log from %LOCALAPPDATA%\\BarcodeID\\logs"):
        assert needle in text, needle
    assert text.index("Microsoft Edge without tabs") < text.index("or Google Chrome") < text.index("default web browser")
    texts = {"windows/README.txt": text}
    readme = (ROOT / "README.md").read_text(encoding="utf-8") if (ROOT / "README.md").is_file() else ""
    if readme:
        section = readme[readme.index("## Install BarcodeID on Windows"):readme.index("## For advanced users")]
        for needle in ("or Google Chrome in the same way", "a small window titled\n   BarcodeID shows its address",
                       "closing that small window stops BarcodeID", "`barcodeid.log`", "never your sequences"):
            assert needle in section, needle
        texts["README.md"] = section
    for name, body in texts.items():
        assert "console" not in body.lower() and "BarcodeID v1.0\"" not in body, name

# ── where the app writes (D84-21 G2): BARCODEID_WORKSPACE, or the program folder as before ──────────────────────────

def _paths_of_app(value: str | None) -> list[Path]:
    import os
    import subprocess
    import sys
    env = {k: v for k, v in os.environ.items() if k != "BARCODEID_WORKSPACE"}
    if value is not None:
        env["BARCODEID_WORKSPACE"] = value
    code = "import app\napp._registry()\nprint(app.WORKSPACE)\nprint(app.REGISTRY_PATH)\nprint(app.RESULTS_DIR)"
    proc = subprocess.run([sys.executable, "-c", code], cwd=str(SRC), env=env, capture_output=True, text=True,
                          encoding="utf-8", timeout=600)
    assert proc.returncode == 0, proc.stderr[-2000:]
    return [Path(line) for line in proc.stdout.strip().splitlines()[-3:]]


def test_without_the_variable_the_workspace_stays_in_the_program_folder():
    for value in (None, "", "   "):
        workspace, registry, results = _paths_of_app(value)
        assert workspace == SRC.resolve() / "workspace", value
        assert (registry, results) == (workspace / "registry.json", workspace / "results")


def test_barcodeid_workspace_moves_registry_and_results(tmp_path):
    target = tmp_path / "user data" / "workspace"
    workspace, registry, results = _paths_of_app(str(target))
    assert (workspace, registry, results) == (target, target / "registry.json", target / "results")
    assert registry.is_file(), "the app wrote its registry into BARCODEID_WORKSPACE"


# ── the icon of the Windows package (D84-21 G4) ─────────────────────────────────────────────────────────────────────

def test_the_icon_is_the_output_of_its_script_with_four_sizes():
    import importlib.util
    import struct
    spec = importlib.util.spec_from_file_location("make_icon", WINDOWS / "make_icon.py")
    make_icon = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(make_icon)
    ico = (WINDOWS / "barcodeid.ico").read_bytes()
    assert ico == make_icon.icon_bytes(), "windows/barcodeid.ico is not what windows/make_icon.py draws"
    reserved, kind, count = struct.unpack("<HHH", ico[:6])
    sizes = sorted(ico[6 + 16 * i] or 256 for i in range(count))
    assert (reserved, kind, sizes) == (0, 1, [16, 32, 48, 256])
    assert make_icon.BLUE == (0x1D, 0x4E, 0x89)
    centre = make_icon.render(16)[8][1]                 # a pixel of the square, left of the letter
    assert centre[:3] == make_icon.BLUE and centre[3] == 255


# ── the page title and icon (D84-22 S2) ─────────────────────────────────────────────────────────────────────────────

def test_the_page_is_titled_barcodeid_with_the_package_icon_when_it_is_there():
    import ast
    app = (SRC / "app.py").read_text(encoding="utf-8")
    tree = ast.parse(app)
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call) and ast.unparse(n.func) == "st.set_page_config"]
    assert len(calls) == 1
    kw = {k.arg: ast.unparse(k.value) for k in calls[0].keywords}
    assert kw["page_title"] == "'BarcodeID'"
    assert kw["page_icon"] == "str(_PAGE_ICON) if _PAGE_ICON.is_file() else None"
    assert "_PAGE_ICON = APP_DIR.parent / 'windows' / 'barcodeid.ico'" in [ast.unparse(n) for n in tree.body]
    assert (SRC.parent / "windows" / "barcodeid.ico").is_file()        # src/ and windows/ are siblings here too


# ── the results table and the window (D84-22 S3) ────────────────────────────────────────────────────────────────────

#: Measured in Edge on the results page at a 1200 px page (the narrowest of 1200, 1280, 1366 and 1440): the width inside
#: the table frame, the vertical scrollbar of the table, and the row-marker column for up to 2,000 rows (32 px up to
#: 100 rows, 36 px up to 1,000, 44 px beyond; a run takes at most 2,000 sequences).
INSIDE_FRAME_AT_1200 = 666
VERTICAL_SCROLLBAR = 10
ROW_MARKER_MAX = 44


def test_the_results_table_fits_its_frame_with_a_vertical_scrollbar_at_1200_px():
    import ast
    tree = ast.parse((SRC / "app.py").read_text(encoding="utf-8"))
    table = next(n for n in ast.walk(tree) if isinstance(n, ast.Call) and ast.unparse(n.func) == "st.dataframe"
                 and any(k.arg == "key" and ast.unparse(k.value) == "'results_table'" for k in n.keywords))
    config = next(k.value for k in table.keywords if k.arg == "column_config")
    widths = {}
    for name, column in zip(config.keys, config.values):
        width = [k.value for k in column.keywords if k.arg == "width"]
        widths[ast.literal_eval(name)] = ast.literal_eval(width[0]) if width else None
    assert list(widths) == ["Query", "Identification", "Level", "Confidence score", "K2P"]
    assert None not in widths.values(), widths                    # every column fixed, Identification included
    assert ROW_MARKER_MAX + sum(widths.values()) + VERTICAL_SCROLLBAR <= INSIDE_FRAME_AT_1200, widths
    assert "height=min(520, _ROW_H * (len(_tbl) + 1) + 2)" in ast.unparse(table)     # the 520 px cap is kept


def test_the_page_never_scrolls_sideways():
    """The 1 px rule under the top bar reaches the window edges without a box wider than the column: a width of 100vw
    counts the vertical scrollbar, so the page scrolled sideways by 5 px whenever it scrolled vertically. The fix is not
    a hidden horizontal overflow of the page."""
    app = (SRC / "app.py").read_text(encoding="utf-8")
    assert not re.search(r"width:\s*100vw", app)
    rule = app[app.index(".st-key-topbar::after {"):]
    rule = rule[:rule.index("}")]
    for needle in ("left: 0;", "width: 100%;", "box-shadow: 0 0 0 100vmax var(--line);", "clip-path: inset(0 -100vmax);"):
        assert needle in rule, needle
    assert not re.search(r"overflow-x:\s*(hidden|clip)", app)


def test_the_read_only_tables_show_no_floating_toolbar():
    """Streamlit's toolbar over a table (columns, download, search, full screen) is hidden on the results table and the
    read-only tables of Build database: its download gives another file than the CSV button, and it covered the row of
    filters. The mapping editor keeps its toolbar without the download button; its editing does not use the toolbar."""
    import ast
    app = (SRC / "app.py").read_text(encoding="utf-8")
    assert ('[data-testid="stElementContainer"]:not(.st-key-map_editor) [data-testid="stDataFrame"] > '
            '[data-testid="stElementToolbar"] { display: none; }') in app
    assert ('.st-key-map_editor [data-testid="stElementToolbarButton"]:has(button[aria-label="Download as CSV"]) '
            '{ display: none; }') in app
    tree = ast.parse(app)
    editors = [n for n in ast.walk(tree) if isinstance(n, ast.Call) and ast.unparse(n.func) == "st.data_editor"]
    assert [next(ast.literal_eval(k.value) for k in e.keywords if k.arg == "key") for e in editors] == ["map_editor"]
    table = next(n for n in ast.walk(tree) if isinstance(n, ast.Call) and ast.unparse(n.func) == "st.dataframe"
                 and any(k.arg == "key" and ast.unparse(k.value) == "'results_table'" for k in n.keywords))
    kw = {k.arg: ast.unparse(k.value) for k in table.keywords}
    assert kw["on_select"] == "'rerun'" and kw["selection_mode"] == "['single-row', 'single-cell']"   # a cell or its row


def test_the_window_gives_a_1280_px_page_when_the_screen_allows_and_never_leaves_the_work_area():
    launcher = _launcher()
    page_w, page_h = launcher.PAGE_SIZE
    frame_w, frame_h = launcher.EDGE_FRAME
    assert page_w >= 1280
    w, h, x, y = launcher.window_geometry((0, 0, 1920, 1040))                   # a large screen: the full page area
    assert (w - frame_w, h - frame_h) == (page_w, page_h) and (x, y) == ((1920 - w) // 2, (1040 - h) // 2)
    assert launcher.window_geometry((0, 0, 1280, 752)) == (1280, 752, 0, 0)    # 2560 x 1600 at 200 %: the work area
    w, h, x, y = launcher.window_geometry((-1366, 30, 1366, 728))              # a work area left of the main screen
    assert (w, h) == (1293, 728) and -1366 <= x and x + w <= 0 and 30 <= y and y + h <= 758


# ── what BarcodeID says about the network (D84-22 S4) ───────────────────────────────────────────────────────────────

ABSOLUTE_NETWORK_CLAIM = re.compile(r"runs offline|nothing leaves|leaves the machine|loads nothing from the network"
                                    r"|stays? on this computer", re.I)


def test_the_identify_page_says_where_sequences_are_analysed():
    app = (SRC / "app.py").read_text(encoding="utf-8")
    assert '_local = "" if PUBLIC_MODE else " Your sequences are analysed on this computer."' in app
    assert " Nothing leaves this computer." not in app


def test_the_public_server_notice_points_to_barcodeid_on_the_users_computer():
    """Shown only when BARCODEID_PUBLIC is set (a hosted instance); it makes no absolute claim about the network."""
    app = (SRC / "app.py").read_text(encoding="utf-8")
    notice = app[app.index("def _data_notice():"):]
    notice = notice[:notice.index("\n\n")]
    assert "    if not PUBLIC_MODE:\n        return\n" in notice
    assert ("'For unpublished or sensitive data, install BarcodeID and run it on your own '\n"
            "        'computer.</span>'") in notice
    assert not re.search(r"offline|nothing leaves", app, re.I)


def test_the_readmes_make_no_absolute_network_claim():
    texts = {"windows/README.txt": (WINDOWS / "README.txt").read_text(encoding="utf-8")}
    if (ROOT / "README.md").is_file():
        texts["README.md"] = (ROOT / "README.md").read_text(encoding="utf-8")
    hits = [(name, m.group(0)) for name, text in texts.items() for m in ABSOLUTE_NETWORK_CLAIM.finditer(text)]
    assert hits == [], hits


# ── the installer (D84-22 I): windows/BarcodeID.iss, built by build_windows_bundle.ps1 ─────────────────────────────

def _iss_sections() -> dict[str, list[str]]:
    sections, current = {}, None
    for line in (WINDOWS / "BarcodeID.iss").read_text(encoding="utf-8").splitlines():
        if re.match(r"^\[\w+\]$", line.strip()):
            current = line.strip()[1:-1]
            sections[current] = []
        elif current and line.strip() and not line.lstrip().startswith(";"):
            sections[current].append(line.strip())
    return sections


def test_the_installer_is_per_user_and_never_asks_for_administrator_rights():
    iss = (WINDOWS / "BarcodeID.iss").read_text(encoding="utf-8")
    assert iss.isascii()
    setup = dict(line.split("=", 1) for line in _iss_sections()["Setup"])
    assert setup["PrivilegesRequired"] == "lowest" and "PrivilegesRequiredOverridesAllowed" not in setup
    assert setup["DefaultDirName"] == "{autopf}\\BarcodeID"          # {autopf} is %LOCALAPPDATA%\Programs per user
    assert setup["AppId"] == "{{6C1F3B7E-2A94-4D5B-9E07-3B8D2C51A6F4}"   # fixed: Windows knows the app by it
    assert (setup["AppName"], setup["AppVersion"], setup["AppPublisher"], setup["UninstallDisplayName"]) == (
        "BarcodeID", "1.0", "Tran Tuan Khoi", "BarcodeID")
    assert (setup["OutputBaseFilename"], setup["Compression"], setup["SolidCompression"]) == (
        "BarcodeID-v1.0-Setup", "lzma2", "yes")
    for page in ("DisableWelcomePage", "DisableProgramGroupPage", "DisableReadyPage"):
        assert setup[page] == "yes", page
    assert setup["DisableDirPage"] == "auto" and setup["UsePreviousAppDir"] == "yes"   # D84-24 B3: first installation only
    launcher = _launcher()
    assert setup["AppMutex"] == launcher.APP_MUTEX
    assert "#if Ver != EncodeVer(7, 1, 1)" in iss


def test_the_installer_lets_the_user_choose_a_writable_folder_that_is_short_enough():
    """D84-24 B3: the folder page, without administrator rights; Next refuses a folder the user cannot write to, and a
    folder so long that an installed file (folder + 1 + F) or the byte code of a .py file (%LOCALAPPDATA% + 18 + folder
    - 2 + 1 + P + 13) would pass 259 characters. F and P are measured by the build script on the staged folder."""
    iss = (WINDOWS / "BarcodeID.iss").read_text(encoding="utf-8")
    sections = _iss_sections()
    setup = dict(line.split("=", 1) for line in sections["Setup"])
    assert setup["PrivilegesRequired"] == "lowest" and setup["DisableProgramGroupPage"] == "yes"
    # the folder page only at the first installation; a later one goes to the folder of the installation there is
    assert setup["DisableDirPage"] == "auto" and setup["UsePreviousAppDir"] == "yes"
    assert setup["DefaultDirName"] == "{autopf}\\BarcodeID"
    readme_txt = " ".join((WINDOWS / "README.txt").read_text(encoding="utf-8").split())
    assert "The installation folder is chosen at the first installation" in readme_txt
    assert "to change it, uninstall BarcodeID and install it again" in readme_txt
    if (ROOT / "README.md").is_file():
        readme = " ".join((ROOT / "README.md").read_text(encoding="utf-8").split())
        assert "folder you choose at the first installation" in readme and "A later installation goes to the same folder" in readme
    code = "\n".join(sections["Code"])
    for needle in ("MaxPathLength = 259;", "ByFile := MaxPathLength - 1 - {#MaxRelFile};",
                   "ByByteCode := MaxPathLength - Length(ExpandConstant('{localappdata}\\BarcodeID\\pycache')) + 2 - 1 - "
                   "{#MaxRelPy} - 13;",
                   "if CurPageID = wpSelectDir then", "if Length(Dir) > Limit then", "else if not FolderWritable(Dir) then",
                   "Result := False;", "your account cannot write to it", "This folder path is too long"):
        assert needle in code, needle
    assert "#ifndef MaxRelFile" in iss and "#ifndef MaxRelPy" in iss
    ps1 = (WINDOWS / "build_windows_bundle.ps1").read_text(encoding="utf-8")
    assert '"/DMaxRelFile=$maxRelFile" "/DMaxRelPy=$maxRelPy"' in ps1
    assert len(".cpython-311.pyc") - len(".py") == 13 and len("\\BarcodeID\\pycache") == 18

    def limit(localappdata_length: int, f: int = 108, p: int = 97) -> int:          # f, p: measured on the package
        return min(259 - 1 - f, 259 - (localappdata_length + 18) + 2 - 1 - p - 13)
    assert limit(len("C:\\Users\\") + 4 + len("\\AppData\\Local")) == 105                     # a 4-letter user name
    assert limit(len("C:\\Users\\") + 20 + len("\\AppData\\Local")) == 89                     # a 20-letter user name


def test_setup_and_the_uninstaller_never_run_at_the_same_time():
    """D84-24 B3 supplement: Setup holds the mutex BarcodeIDSetup (SetupMutex) and stops with one sentence while the
    uninstaller's mutex BarcodeIDUninstall exists; the uninstaller creates BarcodeIDUninstall at its start (held until its
    process ends) and stops with one sentence while Setup runs."""
    sections = _iss_sections()
    setup = dict(line.split("=", 1) for line in sections["Setup"])
    assert setup["SetupMutex"] == "BarcodeIDSetup" and setup["AppMutex"] == "BarcodeIDRunning"
    code = "\n".join(sections["Code"])
    for needle in ("SetupRunning = 'BarcodeIDSetup';", "UninstallRunning = 'BarcodeIDUninstall';",
                   "function InitializeSetup(): Boolean;", "if CheckForMutexes(UninstallRunning) then",
                   "'BarcodeID is still being removed. Close the uninstaller, then run Setup again.'",
                   "function InitializeUninstall(): Boolean;", "if CheckForMutexes(SetupRunning) then",
                   "'BarcodeID Setup is running. Close Setup, then uninstall BarcodeID again.'",
                   "CreateMutex(UninstallRunning);"):
        assert needle in code, needle
    setup_fn = code[code.index("function InitializeSetup(): Boolean;"):code.index("function InitializeUninstall(): Boolean;")]
    uninstall_fn = code[code.index("function InitializeUninstall(): Boolean;"):]
    uninstall_fn = uninstall_fn[:uninstall_fn.index("\nend;") + 5]
    assert "Result := False;" in setup_fn and "Result := False;" in uninstall_fn
    assert uninstall_fn.index("CheckForMutexes(SetupRunning)") < uninstall_fn.index("CreateMutex(UninstallRunning)")


def test_the_shortcuts_start_the_package_pythonw_with_the_launcher_and_the_icon():
    sections = _iss_sections()
    icons = sections["Icons"]
    assert len(icons) == 2 and icons[0].startswith('Name: "{autoprograms}\\BarcodeID"')
    assert icons[1].startswith('Name: "{autodesktop}\\BarcodeID"') and icons[1].endswith("Tasks: desktopicon")
    for line in icons:
        assert 'Filename: "{app}\\app\\python\\pythonw.exe"' in line
        assert 'Parameters: """{app}\\app\\windows\\launch_barcodeid.py"""' in line
        assert 'IconFilename: "{app}\\app\\windows\\barcodeid.ico"' in line
    assert sections["Tasks"] == ['Name: "desktopicon"; Description: "Create a desktop shortcut"']
    run = sections["Run"]
    assert '--precompile"' in run[0] and 'StatusMsg: "Preparing BarcodeID..."' in run[0] and "runhidden" in run[0]
    assert 'Description: "Launch BarcodeID"' in run[1] and "postinstall" in run[1]
    assert 'Type: filesandordirs; Name: "{localappdata}\\BarcodeID\\pycache"' in sections["InstallDelete"]
    for folder in ("edge", "chrome", "logs", "pycache"):
        assert f'Type: filesandordirs; Name: "{{localappdata}}\\BarcodeID\\{folder}"' in sections["UninstallDelete"]
    code = "\n".join(sections["Code"])
    assert "'Also delete your results and reference databases?'" in code and "MB_DEFBUTTON2" in code


def test_the_launcher_can_precompile_and_notes_a_slow_first_start():
    launcher = _launcher()
    assert callable(launcher.precompile) and launcher.SITE == launcher.PACKAGE / "python" / "Lib" / "site-packages"
    note = "The first start after unzipping takes longer; later starts take a few seconds."      # no number of seconds
    assert launcher.FIRST_START_NOTE == note
    readme_txt = " ".join((WINDOWS / "README.txt").read_text(encoding="utf-8").split())
    assert note in readme_txt
    texts = {"launcher": launcher.FIRST_START_NOTE, "windows/README.txt": readme_txt}
    if (ROOT / "README.md").is_file():
        readme = " ".join((ROOT / "README.md").read_text(encoding="utf-8").split())
        assert "The first start after unzipping takes longer; later starts take a few seconds." in readme
        texts["README.md"] = readme
    assert not [name for name, text in texts.items() if re.search(r"\d+ seconds", text)]
    text = (WINDOWS / "launch_barcodeid.py").read_text(encoding="utf-8")
    assert 'if sys.argv[1:] == ["--precompile"]:' in text and "CreateMutexW(None, False, APP_MUTEX)" in text


def test_the_build_script_pins_inno_setup_and_builds_both_files_from_one_folder():
    ps1 = (WINDOWS / "build_windows_bundle.ps1").read_text(encoding="utf-8")
    assert "$InnoVersion = '7.1.1'" in ps1 and "$InnoInstallerName = 'innosetup-7.1.1-x64.exe'" in ps1
    assert re.search(r"(?m)^\$InnoInstallerSha256 = '[0-9a-f]{64}'$", ps1)
    assert '"/DPackageDir=$stage"' in ps1 and "(Join-Path $Tree 'windows\\BarcodeID.iss')" in ps1
    assert ps1.index("# 10. Zip") < ps1.index("# 11. The installer") < ps1.index("Remove-Item -LiteralPath $stage")
