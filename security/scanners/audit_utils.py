"""Small, conservative repository audit helpers."""
import hashlib
import re
from pathlib import Path

_PATTERNS = [
    re.compile(r"(?i)\bapi[_-]?key\s*[:=]\s*['\"][^'\"]{8,}"),
    re.compile(r"-----BEGIN (?:RSA |EC |OPENSSH )?PRIVATE KEY-----"),
    re.compile(r"(?i)\baws_secret_access_key\s*[:=]\s*['\"][^'\"]+"),
]


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def find_secret_like_patterns(root: str | Path, max_bytes: int = 1_000_000) -> list[dict]:
    """Return file/line locations only; never return the matched secret value."""
    findings = []
    base = Path(root)
    for path in base.rglob("*"):
        if not path.is_file() or any(part in {".git", ".venv", "venv", "__pycache__"} for part in path.parts):
            continue
        try:
            if path.stat().st_size > max_bytes:
                continue
            content = path.read_text(encoding="utf-8", errors="ignore")
        except OSError:
            continue
        for number, line in enumerate(content.splitlines(), start=1):
            if any(pattern.search(line) for pattern in _PATTERNS):
                findings.append({"file": str(path.relative_to(base)), "line": number, "type": "secret-like-pattern"})
    return findings
