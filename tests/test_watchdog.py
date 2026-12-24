"""The watchdog of long runs: a run that stops writing is stopped, and one that ends is left alone."""
import os
import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.skipif(os.name == "nt", reason="run_capped.py reads the memory with ps and stops a whole process group: Windows has neither")
TOOL = Path(__file__).resolve().parents[1] / "tools" / "run_capped.py"


def run(tmp_path, code, *limits):
    log = tmp_path / "run.log"
    p = subprocess.run([sys.executable, str(TOOL), "--max-rss-gb", "2", "--max-hours", "0.02", "--min-free-gb", "0", "--every", "0.5",
                        "--watch", str(tmp_path), *limits, "--log", str(log), "--", sys.executable, "-c", code],
                       capture_output=True, text=True, timeout=120)
    return p.returncode, log.read_text(encoding="utf-8")


def test_a_silent_run_is_stopped(tmp_path):
    code, log = run(tmp_path, "import time; print('started', flush=True); time.sleep(300)", "--max-silent-min", "0.03")
    assert code == 94 and "STOPPED by the watchdog. silence" in log and "started" in log


def test_a_run_that_writes_is_left_alone(tmp_path):
    code, log = run(tmp_path, "import time\nfor k in range(6):\n    print(k, flush=True); time.sleep(0.6)", "--max-silent-min", "0.03")
    assert code == 0 and "ended with status 0" in log


def test_without_the_limit_nothing_changes(tmp_path):
    code, log = run(tmp_path, "import time; time.sleep(3)")
    assert code == 0 and "silence" not in log
