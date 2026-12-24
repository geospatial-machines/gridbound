"""Run a command under limits: memory of its whole process tree, run time, free disk space, and silence.

    python tools/run_capped.py --max-rss-gb 9 --max-hours 8 --min-free-gb 3 --max-silent-min 60 --watch /some/folder --log run.log -- python -m gridbound.rebuild ...

The command runs in its own process group. Every few seconds the resident memory of every process of the
group is added up, the free space of the volumes of the watched folders is read, and the clock is checked.
If a limit is passed, the whole group is stopped and the reason is written as the last line of the log.
Exit status: that of the command, or 91 (memory), 92 (time), 93 (disk), 94 (silence).

Silence: with --max-silent-min the run is stopped when its log has not grown for that many minutes. A run
that hangs at full use of a processor passes every other limit until the clock runs out. The limit must be
longer than the longest step that writes nothing (the rebuild writes once per region).

Worker processes are not limited here: the command must be told how many to use (the rebuild: --workers).
"""
import argparse
import os
import shutil
import signal
import subprocess
import sys
import time


def tree_rss_gb(pgid):
    out = subprocess.run(["ps", "-axo", "pgid=,rss="], capture_output=True, text=True).stdout
    kb = 0
    for line in out.splitlines():
        p = line.split()
        if len(p) == 2 and p[0] == str(pgid):
            kb += int(p[1])
    return kb / 1024.0 / 1024.0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--max-rss-gb", type=float, required=True)
    ap.add_argument("--max-hours", type=float, required=True)
    ap.add_argument("--min-free-gb", type=float, default=3.0)
    ap.add_argument("--max-silent-min", type=float, help="stop when the log has not grown for this many minutes")
    ap.add_argument("--watch", action="append", default=[], help="a folder whose volume must keep the free space (may be repeated)")
    ap.add_argument("--log", required=True)
    ap.add_argument("--every", type=float, default=5.0, help="seconds between checks")
    ap.add_argument("command", nargs=argparse.REMAINDER)
    a = ap.parse_args(argv)
    if not hasattr(os, "killpg"):
        ap.error("this needs ps and process groups, as macOS and Linux have them; Windows has not")
    cmd = a.command[1:] if a.command[:1] == ["--"] else a.command
    if not cmd:
        ap.error("no command")
    watch = a.watch or [os.getcwd(), os.path.dirname(os.path.abspath(a.log))]
    free = lambda: min(shutil.disk_usage(w).free for w in watch) / 2 ** 30
    if free() < a.min_free_gb:
        print(f"not started: {free():.1f} GB free, the floor is {a.min_free_gb:g} GB")
        return 93
    t0 = time.time()
    peak, low, why, code = 0.0, free(), None, None
    size, heard = -1, t0
    with open(a.log, "w", encoding="utf-8", newline="\n") as log:
        log.write(f"[run_capped] limits: memory {a.max_rss_gb:g} GB, time {a.max_hours:g} h, free disk {a.min_free_gb:g} GB"
                  + (f", silence {a.max_silent_min:g} min" if a.max_silent_min is not None else "") + f"; {' '.join(cmd)}\n")
        log.flush()
        proc = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
        while True:
            try:
                code = proc.wait(timeout=a.every)
                break
            except subprocess.TimeoutExpired:
                pass
            rss, fr, hours = tree_rss_gb(proc.pid), free(), (time.time() - t0) / 3600.0
            peak, low = max(peak, rss), min(low, fr)
            now_size = os.path.getsize(a.log)
            if now_size != size:
                size, heard = now_size, time.time()
            silent = (time.time() - heard) / 60.0
            if rss > a.max_rss_gb:
                why, code = f"memory: the process tree holds {rss:.1f} GB, the limit is {a.max_rss_gb:g} GB", 91
            elif hours > a.max_hours:
                why, code = f"time: {hours:.2f} h, the limit is {a.max_hours:g} h", 92
            elif fr < a.min_free_gb:
                why, code = f"disk: {fr:.1f} GB free, the floor is {a.min_free_gb:g} GB", 93
            elif a.max_silent_min is not None and silent > a.max_silent_min:
                why, code = f"silence: nothing written for {silent:.0f} min, the limit is {a.max_silent_min:g} min", 94
            if why:
                for sig in (signal.SIGTERM, signal.SIGKILL):
                    try:
                        os.killpg(proc.pid, sig)
                    except (ProcessLookupError, PermissionError):    # the group is gone, or holds only an ended process (macOS)
                        break
                    try:
                        proc.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        pass
                proc.wait()
                break
        tail = (f"[run_capped] STOPPED by the watchdog. {why}" if why else f"[run_capped] ended with status {code}")
        tail += f"; peak memory {peak:.1f} GB, least free disk {low:.1f} GB, {(time.time() - t0) / 60:.0f} min"
        log.write(tail + "\n")
    print(tail)
    return code


if __name__ == "__main__":
    sys.exit(main())
