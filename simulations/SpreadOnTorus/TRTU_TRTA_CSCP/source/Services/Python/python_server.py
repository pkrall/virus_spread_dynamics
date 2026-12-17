"""Permanent server process for C++-PythonProxy.

Reads requests from stdin and answers on stdout:
  request:   <command>\t<arg1>\t<arg2>...
  response:  OK\t<result>   or   ERR\t<message>
stdout is reserved for the protocol, print() goes to stderr.

Diagnostics (environment, requests, replies, exceptions, hard crashes)
are written to LOG_PATH. Override with environment variable PYTHON_SERVER_LOG.
"""
# ---------------------------------------------------------------------------
# Logging - set up FIRST, before any import that might fail
# ---------------------------------------------------------------------------
import os
import sys
import datetime
import traceback

LOG_PATH = os.environ.get("PYTHON_SERVER_LOG", r"c:/temp/python_log.txt")


_LOG_OFF_VALUES = {"", "0", "off", "none", "null", "nul", "false", "no"}


def _open_log():
    if LOG_PATH.strip().lower() in _LOG_OFF_VALUES:
        return None                      # logging disabled
    try:
        folder = os.path.dirname(LOG_PATH)
        if folder:
            os.makedirs(folder, exist_ok=True)
        return open(LOG_PATH, "a", encoding="utf-8", buffering=1)
    except OSError:
        return None

_log_file = _open_log()


def log(msg: str) -> None:
    """Write one (possibly multi-line) entry to the log file and flush."""
    if _log_file is None:
        return
    ts = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S.%f")[:-3]
    try:
        _log_file.write(f"{ts} [pid {os.getpid()}] {msg}\n")
        _log_file.flush()
    except Exception:
        pass


def log_exception(context: str) -> None:
    log(f"EXCEPTION in {context}:\n{traceback.format_exc()}")


# Hard crashes (segfault, access violation in a C extension, Tcl/Tk abort ...)
try:
    import faulthandler
    if _log_file is not None:
        faulthandler.enable(file=_log_file, all_threads=True)
except Exception:
    log_exception("faulthandler.enable")


# Uncaught exceptions (main thread and other threads)
def _excepthook(exc_type, exc_value, exc_tb):
    log("UNCAUGHT EXCEPTION:\n" + "".join(traceback.format_exception(exc_type, exc_value, exc_tb)))
    if sys.__stderr__ is not None:
        sys.__excepthook__(exc_type, exc_value, exc_tb)


sys.excepthook = _excepthook

try:
    import threading

    def _thread_excepthook(args):
        log(f"UNCAUGHT EXCEPTION in thread {args.thread.name if args.thread else '?'}:\n"
            + "".join(traceback.format_exception(args.exc_type, args.exc_value, args.exc_traceback)))

    threading.excepthook = _thread_excepthook
except Exception:
    log_exception("threading.excepthook")


class _TeeToLog:
    """stderr replacement: writes to the original stream (if any) and to the log."""

    def __init__(self, original, tag: str):
        self._original = original
        self._tag = tag
        self._buffer = ""

    def write(self, text):
        if self._original is not None:
            try:
                self._original.write(text)
            except Exception:
                pass
        self._buffer += text
        while "\n" in self._buffer:
            line, self._buffer = self._buffer.split("\n", 1)
            log(f"[{self._tag}] {line}")
        return len(text)

    def flush(self):
        if self._original is not None:
            try:
                self._original.flush()
            except Exception:
                pass

    def isatty(self):
        return False

    @property
    def encoding(self):
        return getattr(self._original, "encoding", "utf-8")


def _describe_stream(name: str, stream) -> str:
    if stream is None:
        return f"{name}: None"
    try:
        fileno = stream.fileno()
    except Exception as e:
        fileno = f"n/a ({e.__class__.__name__})"
    try:
        tty = stream.isatty()
    except Exception:
        tty = "?"
    return f"{name}: {stream!r} fileno={fileno} isatty={tty} encoding={getattr(stream, 'encoding', '?')}"


def log_environment() -> None:
    lines = [
        "=" * 70,
        "python_server START",
        f"sys.executable: {sys.executable}",
        f"sys.version: {sys.version}",
        f"sys.argv: {sys.argv}",
        f"cwd: {os.getcwd()}",
        f"script: {os.path.abspath(__file__)}",
        f"sys.prefix: {sys.prefix}",
        f"sys.base_prefix: {sys.base_prefix}",
        "sys.path:",
        *[f"    {p}" for p in sys.path],
        _describe_stream("stdin ", sys.stdin),
        _describe_stream("stdout", sys.stdout),
        _describe_stream("stderr", sys.stderr),
        "environment (selection):",
    ]
    interesting = ("PATH", "PYTHONHOME", "PYTHONPATH", "PYTHONIOENCODING", "PYTHONUNBUFFERED",
                   "TCL_LIBRARY", "TK_LIBRARY", "MPLBACKEND", "MPLCONFIGDIR",
                   "QT_PLUGIN_PATH", "QT_QPA_PLATFORM_PLUGIN_PATH", "QTDIR",
                   "TEMP", "TMP", "USERPROFILE", "HOME", "VIRTUAL_ENV", "CONDA_PREFIX")
    for key in interesting:
        value = os.environ.get(key)
        if value is None:
            lines.append(f"    {key}: <not set>")
        elif key == "PATH":
            lines.append("    PATH:")
            lines.extend(f"        {p}" for p in value.split(os.pathsep))
        else:
            lines.append(f"    {key}: {value}")
    log("\n".join(lines))


log_environment()

# ---------------------------------------------------------------------------
# matplotlib / tkinter setup (logged step by step)
# ---------------------------------------------------------------------------
CAN_SHOW = False
try:
    import matplotlib
    log(f"matplotlib {matplotlib.__version__} imported from {matplotlib.__file__}")
except Exception:
    log_exception("import matplotlib")
    raise

try:
    import tkinter  # noqa: F401  (needed for windows on screen; part of the python.org installer)
    log(f"tkinter imported from {tkinter.__file__}, TkVersion={tkinter.TkVersion}")
    # Importing tkinter can succeed while Tcl itself can't initialise
    # (init.tcl not found, wrong TCL_LIBRARY ...). Test that here.
    _tcl = tkinter.Tcl()
    log(f"Tcl interpreter OK, tcl_library={_tcl.eval('info library')}")
    del _tcl
    matplotlib.use("TkAgg")   # with window
    CAN_SHOW = True
    log("matplotlib backend: TkAgg")
except Exception:
    log_exception("tkinter / Tcl initialisation")
    matplotlib.use("Agg")     # fallback: files only
    CAN_SHOW = False
    log("matplotlib backend: Agg (images are only saved, not shown)")
    print("tkinter not available: images are only saved, not shown", file=sys.stderr)

try:
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    log(f"pyplot imported, active backend: {matplotlib.get_backend()}")
except Exception:
    log_exception("import matplotlib.pyplot")
    raise


# ---------------------------------------------------------------------------
# Commands
# ---------------------------------------------------------------------------
def test_python_integration(x: str, y: str, show_seconds: str = "5") -> str:
    """calculate x*y, draw x-times-y-rectangle
    and show it on screen for show_seconds seconds (0 = don't show)."""
    log(f"test_python_integration(x={x!r}, y={y!r}, show_seconds={show_seconds!r})")
    x, y = int(x), int(y)
    area = x * y
    seconds = float(show_seconds)

    if not (area > 0 and seconds > 0):
        log(f"  no drawing requested, area={area}")
        return str(area)  # caller does not want drawing, just test multiplication

    fig, ax = plt.subplots(figsize=(5, 5))
    log("  figure created")
    ax.add_patch(Rectangle((0, 0), x, y, facecolor="#4C72B0", edgecolor="black"))
    margin = 0.1 * max(x, y, 1)
    ax.set_xlim(-margin, max(x, 0) + margin)
    ax.set_ylim(-margin, max(y, 0) + margin)
    ax.set_aspect("equal")
    ax.set_title(f"{x} x {y} = {area}")

    if CAN_SHOW:
        try:
            plt.show(block=False)  # open window
            log("  plt.show(block=False) done")
            plt.pause(seconds)     # draw
            log(f"  plt.pause({seconds}) done")
        finally:
            plt.close(fig)         # close
            log("  figure closed")
        return str(area)
    else:
        plt.close(fig)
        log("  CAN_SHOW is False -> returning 'fail'")
        return "fail"


def ping() -> str:
    return "pong"


COMMANDS = {
    "test_python_integration": test_python_integration,
    "ping": ping,
}


# ---------------------------------------------------------------------------
# Main loop
# ---------------------------------------------------------------------------
def escape(text: str) -> str:
    return text.replace("\\", "\\\\").replace("\t", "\\t").replace("\r", "").replace("\n", "\\n")


def main() -> None:
    protocol = sys.stdout
    if protocol is None:
        log("FATAL: sys.stdout is None - no protocol channel available")
        return
    if sys.stdin is None:
        log("FATAL: sys.stdin is None - no request channel available")
        return

    # print() goes to stderr (and into the log), so it cannot spoil the protocol
    sys.stderr = _TeeToLog(sys.stderr, "stderr")
    sys.stdout = sys.stderr

    log("entering request loop")
    count = 0
    try:
        for line in sys.stdin:
            line = line.rstrip("\r\n")
            log(f"<- {line!r}")
            if not line:
                continue
            command, *args = line.split("\t")
            if command == "quit":
                log("quit received")
                break
            count += 1
            try:
                func = COMMANDS.get(command)
                if func is None:
                    raise ValueError(f"unknown command: {command}")
                reply = "OK\t" + escape(str(func(*args)))
            except Exception:
                log_exception(f"command {command!r} args={args!r}")
                reply = "ERR\t" + escape(traceback.format_exc())
            log(f"-> {reply!r}")
            try:
                protocol.write(reply + "\n")
                protocol.flush()
            except Exception:
                log_exception("writing reply to stdout (pipe closed?)")
                break
        else:
            log("stdin reached EOF (caller closed the pipe)")
    except Exception:
        log_exception("main loop")
        raise
    finally:
        log(f"python_server STOP after {count} request(s)")


if __name__ == "__main__":
    try:
        main()
    except SystemExit:
        log("SystemExit")
        raise
    except BaseException:
        log_exception("__main__")
        raise