"""T30d: the Calibration Assistant on ONE port (make_server_2). The review servers and the files server keep their own
random ports on 127.0.0.1; the main port forwards /review/<key>/ and /files/<token>/ to them. Campaign HTML is served
with a sandbox CSP (opaque origin); the spot-check tick works from it (Origin "null", CORS preflight).

    .venv/bin/python -I -m pytest -p no:cacheprovider -q tools/test_calibrate_rig_app_oneport.py
"""
import csv
import http.client
import json
import socket
import sys
import threading
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))

import calibrate_rig_app as app_mod  # noqa: E402
import calibrate_rig_spotcheck as sc  # noqa: E402
import prelabel_runner as pr  # noqa: E402
import test_calibrate_rig_app as base  # noqa: E402
from test_calibrate_rig_app import FAKE_AI, Client, needs_ffmpeg, recordings  # noqa: E402,F401


def start(app, **kw):
    server = app_mod.make_server_2(app, 0, **kw)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return server


def stop(app, server):
    app.close_reviews()
    server.shutdown()
    server.server_close()


@pytest.fixture
def served1(tmp_path, monkeypatch):
    monkeypatch.setenv("CALIBRATION_ASSISTANT_HOME", str(tmp_path / "home"))
    monkeypatch.setenv("CALIBRATION_ASSISTANT_ERROR_LOG", str(tmp_path / "app_errors.log"))
    monkeypatch.setattr(pr, "detect_all", lambda registry=None: FAKE_AI)
    app = app_mod.App(home=tmp_path / "home", demo=True)
    server = start(app)
    yield Client(server, app)
    stop(app, server)


def call(host, port, method, path, body=None, headers=None):
    """status, headers (lower-case names), body"""
    conn = http.client.HTTPConnection(host, port, timeout=30)
    try:
        conn.request(method, path, body=body, headers=headers or {})
        r = conn.getresponse()
        return r.status, {k.lower(): v for k, v in r.getheaders()}, r.read()
    finally:
        conn.close()


def main_port(c):
    return int(c.base.rsplit(":", 1)[1])


def session_dir(tmp_path):
    from PIL import Image
    d = tmp_path / "session"
    (d / "frames").mkdir(parents=True)
    img = d / "frames" / "f0.png"
    Image.new("RGB", (64, 48), (9, 9, 9)).save(img)
    with open(d / "frames.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["frame_id", "image_path", "video_file", "frame_pts_s", "width", "height"])
        w.writeheader()
        w.writerow({"frame_id": "f0", "image_path": str(img), "video_file": "a.mp4", "frame_pts_s": 1, "width": 64,
                    "height": 48})
    return d


def campaign_files(c, tmp_path, monkeypatch):
    """A campaign work folder with a report and a spot-check gallery; work_dir('cid1') points at it."""
    wd = tmp_path / "work"
    (wd / "report").mkdir(parents=True)
    (wd / "report" / "index.html").write_text("<p>report</p>" + "x" * 3_000_000)       # ~3 MB: streamed
    d = wd / "smoke" / "run1" / "spotcheck"
    d.mkdir(parents=True)
    (d / "spotcheck.json").write_text(json.dumps({"picks": [{"id": "m:1", "in_picture": True}]}))
    (d / "index.html").write_text("<p>gallery</p>")
    (wd.parent / "secret.txt").write_text("outside")
    monkeypatch.setattr(c.app, "work_dir", lambda cid: wd if cid == "cid1" else (_ for _ in ()).throw(
        app_mod.AppError("no such campaign", status=404)))
    return wd, d


# ---------------------------------------------------------------- servers and URLs

def test_internal_servers_bind_loopback_only(served1, tmp_path):
    app = served1.app
    files = app.files_port_2
    assert app.one_port and app.files_base == "" and app.files_port is None and files
    assert not app.reviews
    d = session_dir(tmp_path)
    url = app._review_server_2(d, "Ana")
    assert url.startswith("/review/") and url.endswith("/") and ":" not in url
    assert app._review_server_2(d, "Bo") == url                  # one server, one address per session
    (server, handler), = app.reviews.values()
    assert server.server_address[0] == "127.0.0.1" and handler.reviewer == "Bo"
    # a campaign file URL is a path on the main port
    wd = tmp_path / "w"
    (wd / "report").mkdir(parents=True)
    (wd / "report" / "index.html").write_text("x")
    assert app.file_url("cid1", wd, wd / "report" / "index.html") == f"/files/{app.file_token}/cid1/report/index.html"


# ---------------------------------------------------------------- review pages through /review/<key>/

def test_review_through_the_main_port(served1, tmp_path):
    app, port = served1.app, main_port(served1)
    d = session_dir(tmp_path)
    url = app._review_server_2(d, "Ana")
    code, h, page = call("127.0.0.1", port, "GET", url)
    assert code == 200 and b"api/items" in page and h["x-content-type-options"] == "nosniff"
    assert b"fetch('/" not in page                                                       # relative fetches only
    code, _, items = call("127.0.0.1", port, "GET", url + "api/items")
    assert code == 200 and json.loads(items)["items"][0]["frame_id"] == "f0"
    code, h, png = call("127.0.0.1", port, "GET", url + "full/f0")
    assert code == 200 and h["content-type"] == "image/png" and png[:4] == b"\x89PNG"
    code, h, _ = call("127.0.0.1", port, "HEAD", url + "full/f0")
    assert code == 200 and int(h["content-length"]) == len(png)
    code, h, _ = call("127.0.0.1", port, "GET", url[:-1])                                 # no trailing slash
    assert code == 301 and h["location"] == url
    body = json.dumps({"decisions": {"f0": {"vis": "absent", "medium": "unknown"}}}).encode()
    js = {"Content-Type": "application/json"}
    assert call("127.0.0.1", port, "POST", url + "api/save", body, {**js, "Origin": "http://evil.example"})[0] == 403
    assert call("127.0.0.1", port, "POST", url + "api/save", body, {"Content-Type": "text/plain"})[0] == 403
    assert call("127.0.0.1", port, "POST", url + "api/save", body,
                {**js, "Origin": f"http://localhost:{port}"})[0] == 200
    assert json.loads((d / "review_work" / "review_state.json").read_text())["decisions"]["f0"]["vis"] == "absent"
    # the key is the pass; a bad Host is refused before anything is forwarded
    code, _, msg = call("127.0.0.1", port, "GET", "/review/not-a-key/")
    assert code == 404 and b"open the review again" in msg
    assert call("127.0.0.1", port, "GET", url, headers={"Host": "evil.example"})[0] == 403
    # the internal server is gone: a plain 502, not a hang
    (server, _), = app.reviews.values()
    server.shutdown()
    server.server_close()
    code, h, msg = call("127.0.0.1", port, "GET", url + "api/items")
    assert code == 502 and h["content-type"].startswith("text/plain") and b"no longer open" in msg
    app.close_reviews()
    assert call("127.0.0.1", port, "GET", url)[0] == 404


def test_open_review_hands_out_a_path(served1, tmp_path, monkeypatch):
    app = served1.app
    d = session_dir(tmp_path)
    monkeypatch.setattr(app, "_view", lambda wd, busy: None)
    monkeypatch.setattr(app, "work_dir", lambda cid: tmp_path)
    monkeypatch.setattr(app, "_target", lambda c, s: {"session_dir": str(d)})
    monkeypatch.setattr(app.cr, "campaign_busy", lambda *a: False)
    r = app.open_review("cid1", str(d), "Ana")
    assert r["url"].startswith("/review/") and not r["demo"]


# ---------------------------------------------------------------- campaign files: sandboxed, same port

def test_files_are_sandboxed(served1, tmp_path, monkeypatch):
    app, port = served1.app, main_port(served1)
    wd, _ = campaign_files(served1, tmp_path, monkeypatch)
    ft = app.file_token
    code, h, body = call("127.0.0.1", port, "GET", f"/files/{ft}/cid1/report/index.html")
    assert code == 200 and body.startswith(b"<p>report</p>") and len(body) == 3_000_013
    csp = h["content-security-policy"]
    assert csp.startswith("sandbox allow-scripts allow-popups allow-forms allow-downloads;")
    assert "allow-same-origin" not in csp and f"frame-ancestors 'self' http://127.0.0.1:{port}" in csp
    assert h["x-content-type-options"] == "nosniff" and h["cache-control"] == "no-store"
    assert "access-control-allow-origin" not in h
    code, h, _ = call("127.0.0.1", port, "HEAD", f"/files/{ft}/cid1/report/index.html")
    assert code == 200 and "sandbox" in h["content-security-policy"]
    # the sandboxed page's own fetch (answers.json) has Origin "null"
    code, h, _ = call("127.0.0.1", port, "GET", f"/files/{ft}/cid1/report/index.html", headers={"Origin": "null"})
    assert code == 200 and h["access-control-allow-origin"] == "null"
    # unchanged protections
    assert call("127.0.0.1", port, "GET", f"/files/{app.token}/cid1/report/index.html")[0] == 403   # app token: no
    assert call("127.0.0.1", port, "GET", f"/files/{ft}/cid1/..%2F..%2Fsecret.txt")[0] == 404
    assert call("127.0.0.1", port, "GET", f"/files/{ft}/cid1/report/index.html", headers={"Host": "evil.example"})[0] == 403
    # the app page itself is not sandboxed
    code, h, _ = call("127.0.0.1", port, "GET", "/")
    assert code == 200 and "sandbox" not in h.get("content-security-policy", "")


def test_spotcheck_tick_from_the_sandboxed_gallery(served1, tmp_path, monkeypatch):
    app, port = served1.app, main_port(served1)
    _, d = campaign_files(served1, tmp_path, monkeypatch)
    pre = {"Origin": "null", "Access-Control-Request-Method": "POST",
           "Access-Control-Request-Headers": "content-type,x-ca-token"}
    code, h, _ = call("127.0.0.1", port, "OPTIONS", "/api/spotcheck/answer", headers=pre)
    assert code == 204 and h["access-control-allow-origin"] == "null" and "X-CA-Token" in h["access-control-allow-headers"]
    assert call("127.0.0.1", port, "OPTIONS", "/api/new", headers=pre)[0] == 403                 # that route only
    assert call("127.0.0.1", port, "OPTIONS", "/api/spotcheck/answer",
                headers={**pre, "Origin": "http://evil.example"})[0] == 403
    body = json.dumps({"id": "cid1", "folder": "smoke/run1/spotcheck", "pick": "m:1", "answer": "yes"}).encode()
    tick = {"Origin": "null", "Content-Type": "application/json", "X-CA-Token": app.file_token}
    code, h, out = call("127.0.0.1", port, "POST", "/api/spotcheck/answer", body, tick)
    assert code == 200 and h["access-control-allow-origin"] == "null" and json.loads(out)["ok"]
    assert sc.load_answers(d) == {"m:1": "yes"}
    # the file token opens nothing else; the app's own tick (app token) still works
    assert call("127.0.0.1", port, "POST", "/api/new", b"{}", tick)[0] == 403
    assert call("127.0.0.1", port, "GET", "/api/home", headers={"X-CA-Token": app.file_token})[0] == 403
    r = served1.post("/api/spotcheck/answer", {"id": "cid1", "folder": "smoke/run1/spotcheck", "pick": "m:1", "answer": "no"})
    assert r["ok"] and sc.load_answers(d) == {"m:1": "no"}


def test_gallery_script_posts_to_the_main_port_path():
    """The existing galleries post to /api/spotcheck/answer on the page's own server: that is now the main port."""
    assert 'fetch("/api/spotcheck/answer"' in sc._SCRIPT and 'location.pathname.startsWith("/files/")' in sc._SCRIPT


# ---------------------------------------------------------------- the whole simulated flow on one port

@needs_ffmpeg
def test_full_flow_one_port(served1, recordings):  # noqa: F811
    base.test_full_flow(served1, recordings)


# ---------------------------------------------------------------- another computer: only the main port

def lan_ip():
    ips = app_mod.lan_addresses()
    return ips[0] if ips else None


@pytest.mark.skipif(lan_ip() is None, reason="this computer has no network address")
def test_remote_only_the_main_port_is_reachable(tmp_path, monkeypatch):
    monkeypatch.setattr(pr, "detect_all", lambda registry=None: FAKE_AI)
    app = app_mod.App(home=tmp_path / "home", demo=True)
    server = start(app, host="0.0.0.0")
    ip, port = lan_ip(), server.server_address[1]
    try:
        wd, _ = campaign_files(Client(server, app), tmp_path, monkeypatch)
        url = app._review_server_2(session_dir(tmp_path), "Ana")
        (review, _), = app.reviews.values()
        host = {"Host": f"{ip}:{port}"}
        assert call(ip, port, "GET", "/", headers=host)[0] == 403                                   # page needs the key
        assert call(ip, port, "GET", f"/?key={app.token}", headers=host)[0] == 200
        # no --allow-host: any name works (a router's DNS name, a forwarded port of another number), with the key
        assert call(ip, port, "GET", f"/?key={app.token}", headers={"Host": "dolphin.example.org:9999"})[0] == 200
        code, _, page = call(ip, port, "GET", url, headers=host)
        assert code == 200 and b"api/items" in page
        assert call(ip, port, "GET", url + "api/items", headers=host)[0] == 200
        assert call(ip, port, "POST", url + "api/save",
                    json.dumps({"decisions": {"f0": {"vis": "absent", "medium": "unknown"}}}).encode(),
                    {**host, "Content-Type": "application/json", "Origin": f"http://{ip}:{port}"})[0] == 200
        code, h, _ = call(ip, port, "GET", f"/files/{app.file_token}/cid1/report/index.html", headers=host)
        assert code == 200 and "sandbox" in h["content-security-policy"] and f"http://{ip}:{port}" in h["content-security-policy"]
        for internal in (app.files_port_2, review.server_address[1]):                              # not on the network
            with pytest.raises(OSError):
                socket.create_connection((ip, internal), timeout=3).close()
    finally:
        stop(app, server)


# ---------------------------------------------------------------- host names: open by default, locked by --allow-host

def remote_app(tmp_path, monkeypatch, **kw):
    monkeypatch.setattr(pr, "detect_all", lambda registry=None: FAKE_AI)
    app = app_mod.App(home=tmp_path / "home", demo=True)
    return app, start(app, host="0.0.0.0", **kw)


def test_any_host_name_by_default(tmp_path, monkeypatch):
    app, server = remote_app(tmp_path, monkeypatch)
    port = server.server_address[1]
    try:
        assert app.any_host
        key = f"/?key={app.token}"
        for name in ("dolphin.example.org:9999", "dolphin.example.org", f"192.168.7.7:{port}", "[fe80::1]:8080"):
            assert call("127.0.0.1", port, "GET", key, headers={"Host": name})[0] == 200, name
        for bad in ("", "a b:1", "<x>:1"):
            assert call("127.0.0.1", port, "GET", key, headers={"Host": bad})[0] == 403, bad
        # the page holds the token: under any name but 127.0.0.1/localhost it needs the key, even from this computer
        # (a web page that points its own DNS name here must not get the token)
        code, _, msg = call("127.0.0.1", port, "GET", "/", headers={"Host": "rebind.example:%d" % port})
        assert code == 403 and b"?key=" in msg
        assert call("127.0.0.1", port, "GET", "/", headers={"Host": f"localhost:{port}"})[0] == 200
        # the API still needs the app token under any name
        h = {"Host": "dolphin.example.org:9999"}
        assert call("127.0.0.1", port, "GET", "/api/home", headers=h)[0] == 403
        assert call("127.0.0.1", port, "GET", "/api/home", headers={**h, "X-CA-Token": app.token})[0] == 200
        # a review save must come from the page's own address
        url = app._review_server_2(session_dir(tmp_path), "Ana")
        body = json.dumps({"decisions": {"f0": {"vis": "absent", "medium": "unknown"}}}).encode()
        js = {**h, "Content-Type": "application/json"}
        assert call("127.0.0.1", port, "POST", url + "api/save", body, {**js, "Origin": "http://dolphin.example.org:9999"})[0] == 200
        assert call("127.0.0.1", port, "POST", url + "api/save", body, {**js, "Origin": "http://evil.example"})[0] == 403
    finally:
        stop(app, server)


def test_allow_host_locks_the_names(tmp_path, monkeypatch):
    app, server = remote_app(tmp_path, monkeypatch, allow_hosts=["Reviewer-PC.lan"])
    port = server.server_address[1]
    try:
        assert not app.any_host and app.allowed_names == {"127.0.0.1", "localhost", "reviewer-pc.lan"}
        key = f"/?key={app.token}"
        assert call("127.0.0.1", port, "GET", key, headers={"Host": f"reviewer-pc.lan:{port}"})[0] == 200
        assert call("127.0.0.1", port, "GET", "/", headers={"Host": f"localhost:{port}"})[0] == 200     # this computer
        code, _, msg = call("127.0.0.1", port, "GET", key, headers={"Host": f"192.168.7.7:{port}"})
        assert code == 403 and b"--allow-host" in msg                     # a LAN address not listed: refused, says why
        assert call("127.0.0.1", port, "GET", key, headers={"Host": "reviewer-pc.lan:9999"})[0] == 403   # other port
    finally:
        stop(app, server)


def test_loopback_only_by_default(served1):
    port = main_port(served1)
    assert not served1.app.any_host and not served1.app.remote
    code, _, msg = call("127.0.0.1", port, "GET", f"/?key={served1.app.token}", headers={"Host": "dolphin.example.org:9999"})
    assert code == 403 and b"--host 0.0.0.0" in msg
