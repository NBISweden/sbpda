import base64, json, subprocess, sys
import pytest
from fastapi.testclient import TestClient
from phenocycler_qc.auth import Users, set_user, remove_user
from phenocycler_qc.web import create_app

NAME = "qc.example.org"


def basic(user, password):
    return {"Authorization": "Basic " + base64.b64encode(f"{user}:{password}".encode()).decode()}


def test_users_file(tmp_path):
    f = tmp_path / "users.json"
    set_user(f, "spu", "correct horse")
    stored = json.loads(f.read_text(encoding="utf-8"))
    assert "correct horse" not in f.read_text(encoding="utf-8") and set(stored["spu"]) == {
        "salt",
        "hash",
        "iterations",
    }
    users = Users(f)
    assert users.check(basic("spu", "correct horse")["Authorization"]) == "spu"
    assert users.check(basic("spu", "correct horse")["Authorization"]) == "spu"  # cached path
    assert users.check(basic("spu", "wrong password")["Authorization"]) is None
    assert users.check(basic("nobody", "correct horse")["Authorization"]) is None
    assert users.check("Basic !!!") is None and users.check(None) is None
    for name, pw in [("bad name", "longenough"), ("ok", "short")]:
        with pytest.raises(ValueError):
            set_user(f, name, pw)
    # Changes are picked up without a restart, including removal of a cached login.
    set_user(f, "anna", "another secret")
    assert users.check(basic("anna", "another secret")["Authorization"]) == "anna"
    remove_user(f, "spu")
    assert users.check(basic("spu", "correct horse")["Authorization"]) is None
    with pytest.raises(ValueError):
        Users(tmp_path / "missing.json")


def test_shared_password(tmp_path):
    from phenocycler_qc.auth import SHARED

    f = tmp_path / "users.json"
    set_user(f, SHARED, "team secret 1")
    set_user(f, "admin", "admin secret")
    users = Users(f)
    # Any user name works with the shared password; the typed name is what gets recorded.
    assert users.check(basic("Anna B", "team secret 1")["Authorization"]) == "Anna B"
    assert users.check(basic("", "team secret 1")["Authorization"]) == "anonymous"
    assert users.check(basic("Anna B", "wrong")["Authorization"]) is None
    # Named accounts keep their own password, and the shared one also works for them.
    assert users.check(basic("admin", "admin secret")["Authorization"]) == "admin"
    assert users.check(basic("admin", "team secret 1")["Authorization"]) == "admin"
    remove_user(f, SHARED)
    assert users.check(basic("Anna B", "team secret 1")["Authorization"]) is None


def test_login_required_for_every_route(tmp_path):
    f = tmp_path / "users.json"
    set_user(f, "spu", "correct horse")
    app = create_app(tmp_path, tmp_path / "runs", 8765, NAME, f)
    c = TestClient(app, base_url=f"http://{NAME}:8765")
    for path in ["/", "/api/config", "/api/runs", "/api/files", "/downstream"]:
        r = c.get(path)
        assert r.status_code == 401 and r.headers["www-authenticate"].startswith("Basic")
    assert c.get("/api/config", headers=basic("spu", "wrong password")).status_code == 401
    # Wrong host is refused before the login challenge, so no password is ever sent there.
    by_ip = TestClient(app, base_url="http://192.0.2.10:8765").get("/api/config")
    assert by_ip.status_code == 400 and "www-authenticate" not in by_ip.headers
    ok = basic("spu", "correct horse")
    cfg = c.get("/api/config", headers=ok).json()
    assert cfg["login"] is True and cfg["user"] == "spu"
    assert c.get("/", headers=ok).status_code == 200
    # Login does not replace the token/origin guard on state-changing requests.
    assert c.post("/api/runs", headers=ok, json={}).status_code == 403
    h = {**ok, "X-QC-Token": cfg["token"], "Origin": f"http://{NAME}:8765"}
    assert c.post("/api/runs", headers=h, json={"roi_count": 0}).status_code == 422


def test_public_serve_requires_users(tmp_path):
    p = subprocess.run(
        [sys.executable, "-m", "phenocycler_qc.cli", "serve", "--public-name", NAME, "--root", str(tmp_path)],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert p.returncode != 0 and "--users" in p.stderr
