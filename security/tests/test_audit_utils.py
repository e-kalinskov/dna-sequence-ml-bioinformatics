from security.scanners.audit_utils import find_secret_like_patterns, sha256_file


def test_sha256_file(tmp_path):
    path = tmp_path / "data.txt"
    path.write_text("abc", encoding="utf-8")
    assert sha256_file(path) == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"


def test_secret_scan_does_not_return_value(tmp_path):
    (tmp_path / "sample.py").write_text('api_key = "abcdefgh12345678"\n', encoding="utf-8")
    findings = find_secret_like_patterns(tmp_path)
    assert len(findings) == 1
    assert "abcdefgh12345678" not in str(findings)
