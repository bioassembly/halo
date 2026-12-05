"""Run HALO's local check, review and repair loop from the repository root."""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

STATE = Path(".state/polish")
STATUS = STATE / "status.json"
CHECKS = [
    ["make", "test"],
    [".venv/bin/ruff", "check", "backend", "scripts/polish.py", "scripts/test_polish.py"],
    ["make", "pages"],
    ["node", "frontend/pw-pages-smoke.cjs"],
]
IMAGES = [f"{size}-{view}.png" for size in ("desktop", "phone")
          for view in ("pathway", "telomerase", "atlas", "members", "reactome", "reaction-search", "reaction-location",
                       "pair", "assays", "senescence")]
FIELDS = ("candidate", "desktop", "phone", "relationships", "copy", "finding")


def candidate(brief=""):
    """Hash working files, so a commit of reviewed bytes preserves the result."""
    names = subprocess.check_output(["git", "ls-files", "-co", "--exclude-standard", "-z"]).split(b"\0")
    digest = hashlib.sha256()
    if brief:
        digest.update(b"brief\0" + hashlib.sha256(brief.encode()).digest())
    for name in sorted(set(names) - {b""}):
        path = Path(os.fsdecode(name))
        if path.is_symlink():
            content, kind = os.fsencode(os.readlink(path)), b"L"
        elif path.is_file():
            content, kind = path.read_bytes(), b"X" if os.access(path, os.X_OK) else b"F"
        else:
            continue
        digest.update(kind + name + b"\0" + hashlib.sha256(content).digest())
    return digest.hexdigest()


def write_json(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    tmp.replace(path)


def status(key, phase, **details):
    write_json(STATUS, {"candidate": key, "phase": phase, **details})
    print(f"{key[:12]}  {phase}", flush=True)


def checks(folder):
    env = {**os.environ, "HALO_POLISH_IMAGES": str((folder / "images").resolve())}
    env.pop("HALO_PAGES_URL", None)
    for name in IMAGES:
        (folder / "images" / name).unlink(missing_ok=True)
    with (folder / "checks.log").open("w", encoding="utf-8") as log:
        for command in CHECKS:
            name = " ".join(command)
            print(name, flush=True)
            print(f"\n$ {name}", file=log, flush=True)
            if subprocess.run(command, env=env, stdout=log, stderr=subprocess.STDOUT).returncode:
                return f"{name} failed. See {folder / 'checks.log'}."
    if not all((folder / "images" / name).is_file() for name in IMAGES):
        return f"The browser check did not capture all review images in {folder / 'images'}."
    return None


def codex(folder, mode, prompt, options=()):
    log = folder / f"{mode}.log"
    access = "read-only" if mode == "review" else "workspace-write"
    command = ["codex", "-a", "never", "exec", "-s", access, "--ephemeral", *options, "-"]
    print(f"Running Codex {mode}. Log at {log}", flush=True)
    with log.open("w", encoding="utf-8") as stream:
        result = subprocess.run(command, input=prompt, text=True, stdout=stream, stderr=subprocess.STDOUT)
    if result.returncode:
        raise ValueError(f"Codex {mode} exited with {result.returncode}. See {log}. Resume with make polish.")


def review(key, folder, brief=""):
    schema = {"type": "object", "additionalProperties": False, "required": list(FIELDS),
              "properties": {field: {"type": "string"} for field in FIELDS}}
    schema_path, output = folder / "schema.json", folder / "review-output.json"
    write_json(schema_path, schema)
    output.unlink(missing_ok=True)
    options = ["--output-schema", str(schema_path), "-o", str(output)]
    for image in IMAGES:
        options.extend(["-i", str(folder / "images" / image)])
    codex(folder, "review", f"""Review HALO candidate {key} for its next release.
Read the release polish section of CONTRIBUTING.md and {folder}/checks.log.
Inspect the desktop and phone views of the reaction search, the selected symbol in its original diagram, the mTOR and telomerase excerpts, full and filtered gene networks, a gene pair, filtered assays and senescence observations.
Trace a graph selection to its cited record using the tested routes and the code.
In desktop, phone, relationships and copy, record concrete observations about this candidate.
In finding, give the most consequential reproducible remaining defect, its route and expected behavior.
Use an empty string for finding when the stated criteria pass. A wording change must resolve
a specific ambiguity or a needless instruction. Include the exact candidate.
Use local reads only. Do not edit files or contact external services.
{brief_instructions(brief)}""", options)
    return json.loads(output.read_text(encoding="utf-8"))


def finding(report, key):
    if not isinstance(report, dict) or set(report) != set(FIELDS):
        raise ValueError(f"Review requires these fields: {', '.join(FIELDS)}.")
    if not all(isinstance(value, str) for value in report.values()) or report["candidate"] != key:
        raise ValueError("Review belongs to another candidate or contains an invalid field.")
    if any(not report[field].strip() for field in FIELDS[1:-1]):
        raise ValueError("Record a concrete observation in each review field.")
    return report["finding"].strip()


def brief_instructions(brief):
    if not brief:
        return ""
    return f"""Use the following brief as the definition of done for this run.
Verify the acceptance criteria in the current code and applicable browser checks.
If an outcome is missing, record the first unmet criterion and a concrete next change
in finding. Passing existing checks alone does not complete the brief.

{brief}"""


def run(check_only=False, review_file=None, brief=""):
    seen = set()
    while True:
        key = candidate(brief)
        if key in seen:
            status(key, "needs repair", finding="A repair returned to a candidate already checked in this run.")
            raise ValueError("A repair returned to an already checked candidate. Inspect the latest repair log.")
        seen.add(key)
        folder = STATE / key
        folder.mkdir(parents=True, exist_ok=True)
        passed, report_path = folder / "passed", folder / "review.json"
        has_checks = passed.exists() and all((folder / "images" / name).is_file() for name in IMAGES)
        if review_file and not has_checks:
            raise ValueError("This working tree needs a successful make polish-check before a review can be recorded.")
        issue = None
        if check_only or not has_checks:
            status(key, "checking")
            passed.unlink(missing_ok=True)
            if report_path.exists():
                report_path.replace(folder / "previous-review.json")
            issue = checks(folder)
            if candidate(brief) != key:
                raise ValueError("Files changed during checks. Resume with make polish to check the current tree.")
            if not issue:
                passed.touch()
        if issue:
            status(key, "checks failed", finding=issue)
            print(issue, flush=True)
            if check_only:
                return 1
        else:
            if review_file:
                report = json.loads(review_file.read_text(encoding="utf-8"))
            elif report_path.is_file():
                report = json.loads(report_path.read_text(encoding="utf-8"))
            else:
                status(key, "awaiting review")
                if check_only:
                    return 0
                report = review(key, folder, brief)
            issue = finding(report, key)
            if candidate(brief) != key:
                raise ValueError("Files changed during review. Resume with make polish to check the current tree.")
            if review_file or not report_path.exists():
                write_json(report_path, report)
            status(key, "needs repair" if issue else "ready", review=str(report_path), finding=issue)
            if not issue:
                return 0
            print(issue, flush=True)
            if check_only or review_file:
                return 1
        codex(folder, "repair", f"""Fix this HALO release finding in the current checkout:
{issue}
Read CONTRIBUTING.md and the relevant checks in {folder}. Reproduce the problem,
make the smallest useful change and verify it. Preserve existing user edits,
source attribution, scientific meaning and test coverage. Leave Git history,
release versions and publication to the maintainer. Work locally.
The parent process rebuilds and reviews the result. Do not invoke the polish loop.
Use the brief below to constrain the change. Keep its acceptance criteria intact.

{brief}""")
        if candidate(brief) == key:
            status(key, "needs repair", finding=issue)
            raise ValueError(f"Repair made no change to the candidate. See {folder / 'repair.log'}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check-only", action="store_true", help="run checks and capture figures")
    mode.add_argument("--status", action="store_true", help="show the state of the current working tree")
    mode.add_argument("--review", type=Path, help="record an attended review for a checked candidate")
    parser.add_argument("--brief", type=Path, help="use a project brief to guide review and repair")
    args = parser.parse_args()
    brief = args.brief.read_text(encoding="utf-8").strip() if args.brief else ""
    if args.brief and not brief:
        parser.error("--brief must contain the desired outcomes and acceptance criteria")
    if args.status:
        state = json.loads(STATUS.read_text()) if STATUS.exists() else {}
        if state.get("candidate") != (key := candidate(brief)):
            state = {"candidate": key, "phase": "unchecked"}
        state["running"] = False
        if (STATE / "lock").is_file():
            with (STATE / "lock").open() as lock:
                try:
                    fcntl.flock(lock, fcntl.LOCK_SH | fcntl.LOCK_NB)
                except BlockingIOError:
                    state["running"] = True
        if state["phase"] == "checking" and not state["running"]:
            state["phase"] = "check interrupted"
        print(json.dumps(state, indent=2))
        return 0
    STATE.mkdir(parents=True, exist_ok=True)
    with (STATE / "lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError("A polish run is already active in this checkout.") from None
        return run(args.check_only, args.review, brief)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(str(error))
