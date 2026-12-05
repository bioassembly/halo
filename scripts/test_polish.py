import fcntl
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

from scripts import polish


@pytest.fixture
def checkout(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    subprocess.run(["git", "init", "-q"], check=True)
    Path(".gitignore").write_text(".state/\n")
    polish.STATE.mkdir(parents=True)
    product = Path("product.txt")
    product.write_text("broken")
    subprocess.run(["git", "add", ".gitignore", product], check=True)

    def check(folder):
        if product.read_text() == "broken":
            return "The diagram cannot open the source."
        images = folder / "images"
        images.mkdir(exist_ok=True)
        for name in polish.IMAGES:
            (images / name).write_bytes(b"fixture")

    monkeypatch.setattr(polish, "checks", check)
    return product


def report(key, issue=""):
    return dict(candidate=key, desktop="Legible arrows", phone="Figure fits",
                relationships="Record opens", copy="Named source", finding=issue)


def test_loop_repairs_checks_and_review_then_stops(checkout, monkeypatch):
    # Exercise the real Codex invocation and result parsing without a model call.
    cli = polish.STATE / "codex"
    cli.write_text('''#!/usr/bin/env python3
import json, sys
from pathlib import Path
args = sys.argv[1:]
mode = args[args.index("-s") + 1]
assert args[:3] == ["-a", "never", "exec"] and args[-1] == "-"
prompt = sys.stdin.read()
product = Path("product.txt")
with Path(".state/calls").open("a") as log:
    print(mode, file=log)
if mode == "workspace-write":
    assert "Fix this HALO" in prompt
    product.write_text("unclear" if product.read_text() == "broken" else "fixed")
else:
    assert mode == "read-only"
    out = Path(args[args.index("-o") + 1])
    attached = sorted(Path(args[i + 1]) for i, arg in enumerate(args) if arg == "-i")
    assert attached == sorted((out.parent / "images").glob("*.png"))
    assert out.parent.name in prompt
    schema = json.loads(Path(args[args.index("--output-schema") + 1]).read_text())
    result = {key: "inspected" for key in schema["required"]}
    result.update(candidate=out.parent.name, finding="Ambiguous label" if product.read_text() == "unclear" else "")
    out.write_text(json.dumps(result))
''')
    cli.chmod(0o755)
    monkeypatch.setenv("PATH", f"{polish.STATE.resolve()}{os.pathsep}{os.environ['PATH']}")
    assert polish.run() == 0
    assert json.loads(polish.STATUS.read_text())["phase"] == "ready"
    subprocess.run(["git", "add", checkout], check=True)
    assert polish.run() == 0
    assert Path(".state/calls").read_text().splitlines() == [
        "workspace-write", "read-only", "workspace-write", "read-only"]


def test_attended_review_is_bound_to_successfully_checked_files(checkout):
    saved = Path(".state/review.json")
    saved.write_text(json.dumps(report(polish.candidate())))
    assert polish.run(check_only=True) == 1
    with pytest.raises(ValueError, match="successful"):
        polish.run(review_file=saved)
    checkout.write_text("fixed")
    assert polish.run(check_only=True) == 0
    with pytest.raises(ValueError, match="another candidate"):
        polish.run(review_file=saved)
    saved.write_text(json.dumps(report(polish.candidate(), "Clipped legend on phone")))
    assert polish.run(review_file=saved) == 1
    assert json.loads(polish.STATUS.read_text())["phase"] == "needs repair"


def test_new_captures_require_a_new_review(checkout):
    checkout.write_text("fixed")
    assert polish.run(check_only=True) == 0
    key = polish.candidate()
    saved = Path(".state/attended.json")
    saved.write_text(json.dumps(report(key)))
    assert polish.run(review_file=saved) == 0
    assert polish.run(check_only=True) == 0
    assert json.loads(polish.STATUS.read_text())["phase"] == "awaiting review"
    assert (polish.STATE / key / "previous-review.json").is_file()
    assert not (polish.STATE / key / "review.json").exists()


def test_interrupted_review_resumes_and_no_change_stops(checkout, monkeypatch):
    checkout.write_text("unclear")

    def unavailable(*args):
        raise OSError("CLI unavailable")

    monkeypatch.setattr(polish, "codex", unavailable)
    with pytest.raises(OSError, match="CLI unavailable"):
        polish.run()
    assert json.loads(polish.STATUS.read_text())["phase"] == "awaiting review"
    monkeypatch.setattr(polish, "checks", lambda folder: pytest.fail("Repeated successful checks"))
    monkeypatch.setattr(polish, "review", lambda key, folder, brief: report(key, "Ambiguous label"))
    monkeypatch.setattr(polish, "codex", lambda *args: None)
    with pytest.raises(ValueError, match="no change"):
        polish.run()
    assert json.loads(polish.STATUS.read_text())["phase"] == "needs repair"


def test_cycle_and_concurrent_runs_stop(checkout, monkeypatch):
    def alternate(folder, mode, prompt):
        checkout.write_text("unclear" if checkout.read_text() == "broken" else "broken")

    monkeypatch.setattr(polish, "codex", alternate)
    monkeypatch.setattr(polish, "review", lambda key, folder, brief: report(key, "Ambiguous label"))
    with pytest.raises(ValueError, match="already checked"):
        polish.run()
    assert json.loads(polish.STATUS.read_text())["phase"] == "needs repair"
    monkeypatch.setattr(sys, "argv", ["polish.py"])
    with (polish.STATE / "lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        with pytest.raises(ValueError, match="already active"):
            polish.main()


def test_focused_run_checks_goals_even_after_general_review(checkout, monkeypatch):
    checkout.write_text("fixed")
    brief = "All connection rows are visible."
    review_keys = []
    repairs = []

    def codex(folder, mode, prompt, options=()):
        if mode == "review":
            review_keys.append(folder.name)
            goal_missing = brief in prompt and checkout.read_text() != "complete"
            issue = "Show all connections" if goal_missing else ""
            Path(options[options.index("-o") + 1]).write_text(json.dumps(report(folder.name, issue)))
        else:
            repairs.append(prompt)
            checkout.write_text("complete")

    monkeypatch.setattr(polish, "codex", codex)
    assert polish.run() == 0
    assert polish.run(brief=brief) == 0
    assert polish.run(brief=brief) == 0
    assert len(set(review_keys)) == 3
    assert len(repairs) == 1
    assert brief in repairs[0] and "Show all connections" in repairs[0]
