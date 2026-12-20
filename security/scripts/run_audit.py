"""Run optional static-analysis tools and a local heuristic secret scan."""
import json
import shutil
import subprocess  # nosec B404 - fixed internal scanner commands only
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REPORT = ROOT / "security" / "reports" / "security_audit.json"
sys.path.insert(0, str(ROOT))
from security.scanners.audit_utils import find_secret_like_patterns  # noqa: E402


def run_tool(command: list[str]) -> dict:
    if shutil.which(command[0]) is None:
        return {"command": command, "status": "not-installed"}
    # command is assembled only from fixed literals in main(); no user input is executed.
    result = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, check=False)  # nosec B603
    return {"command": command, "status": "passed" if result.returncode == 0 else "findings-or-error",
            "returncode": result.returncode, "stdout": result.stdout[-12000:], "stderr": result.stderr[-4000:]}


def main() -> int:
    results = {
        "bandit": run_tool(["bandit", "-q", "-r", "src", "security"]),
        "ruff": run_tool(["ruff", "check", "src", "security"]),
        "pip_audit": run_tool(["pip-audit", "-r", "requirements.txt"]) if (ROOT / "requirements.txt").exists() else {"status": "skipped-no-requirements"},
        "secret_like_patterns": find_secret_like_patterns(ROOT),
    }
    REPORT.parent.mkdir(parents=True, exist_ok=True)
    REPORT.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"Audit report written to {REPORT.relative_to(ROOT)}")
    return 1 if results["secret_like_patterns"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
