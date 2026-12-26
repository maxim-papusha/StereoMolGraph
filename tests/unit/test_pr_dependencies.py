"""Offline regression tests for the metadata-only PR dependency workflow."""

from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from urllib.error import HTTPError

import pytest

ROOT = Path(__file__).resolve().parents[2]
spec = spec_from_file_location(
    "dependencies", ROOT / ".github/scripts/pr_dependencies.py"
)
deps = module_from_spec(spec)
spec.loader.exec_module(deps)


def pr(n, parents="", **overrides):
    return {
        "number": n,
        "title": f"Change {n}",
        "body": f"Notes\n\n<!-- dependencies: {parents} -->",
        "state": "open",
        "head": {"sha": str(n) * 40},
        **overrides,
    }


def snapshot(*pulls):
    closed = {p["number"]: p for p in pulls if p["state"] == "closed"}
    return deps.Graph((p for p in pulls if p["state"] == "open"), closed.get)


def test_merge_order():
    isotope, allene, fp = pr(60), pr(61, "60"), pr(72, "60, 61")
    g = snapshot(isotope, allene, fp)
    assert g.results[72] == ("pending", "Waiting for 2 dependencies")
    assert "P61 --> P72" in g.description(72)
    isotope.update(state="closed", merged_at="2026-01-01")
    g = snapshot(isotope, allene, fp)
    assert g.results[72] == ("pending", "Waiting for 1 dependency")
    assert "| #60 Change 60 | Merged |" in g.description(72)
    allene["state"] = "closed"
    assert snapshot(isotope, allene, fp).results[72][0] == "failure"
    allene.update(state="open", draft=True)
    assert snapshot(isotope, allene, fp).results[72][0] == "pending"
    allene.update(state="closed", merged_at="2026-01-02")
    assert snapshot(isotope, allene, fp).results[72] == (
        "success",
        "All dependencies merged",
    )


def test_cycles_and_missing_dependencies_are_local():
    g = snapshot(pr(1, "2"), pr(2, "1"), pr(3, "1"), pr(4, "4"), pr(5, "99"), pr(6))
    for n in (1, 2, 3, 4):
        assert g.results[n] == ("failure", "Dependency cycle")
    assert g.results[5][0] == "failure"
    assert "Missing PR" in g.description(5)
    assert g.results[6][0] == "success"


@pytest.mark.parametrize(
    "body",
    [
        "<!-- dependencies: 2 -->\n<!-- dependencies: 3 -->",
        "<!-- dependencies: 2, bad -->",
        "<!-- dependencies: 0 -->",
        deps.START,
        deps.END,
        deps.END + deps.START,
        deps.START + deps.EMPTY + deps.END,
        deps.START * 2 + deps.END,
    ],
)
def test_bad_input_is_never_overwritten(body):
    g = snapshot(pr(1, body=body))
    assert g.results[1][0] == "failure"
    assert g.description(1) == body


def test_preserve_text_and_line_endings():
    prefix = "A β\r\n<!-- dependencies: 2, 2 -->\r\n"
    suffix = "\r\nRemaining notes  \r\n"
    a = pr(1, body=prefix + deps.START + "old" + deps.END + suffix)
    b = pr(2, title='"] --> X["bad | @user\n```\n<script>')
    body = snapshot(a, b).description(1)
    assert body.startswith(prefix + deps.START)
    assert body.endswith(deps.END + suffix)
    assert "\n" not in body.replace("\r\n", "")
    assert " --> X" not in body and "@user" not in body and "<script>" not in body
    assert body.count("P2 --> P1") == 1
    a["body"] = body
    assert snapshot(a, b).description(1) == body


def test_refresh_writes_only_changes(monkeypatch):
    pulls = {1: pr(1, body=None), 2: pr(2, "1")}
    issue = {"body": f"Intro\n{deps.START}\nold\n{deps.END}", "state": "closed"}
    statuses = {}
    writes = []

    def fake(path, method="GET", **changes):
        if method != "GET":
            writes.append(path)
        if path.startswith("pulls?"):
            return [p.copy() for p in pulls.values() if p["state"] == "open"]
        if path.startswith("commits/"):
            return {"statuses": statuses.get(path.split("/")[1], [])}
        if path.startswith("statuses/"):
            statuses[path.split("/")[1]] = [changes]
            return
        if path.startswith("pulls/"):
            obj = pulls[int(path.split("/")[1])]
        else:
            assert path == f"issues/{deps.TRACKER}"
            obj = issue
        obj.update(changes)
        return obj.copy()

    monkeypatch.setattr(deps, "api", fake)
    monkeypatch.setenv("GITHUB_REPOSITORY", "test/example")
    deps.refresh()
    assert deps.EMPTY in pulls[1]["body"]
    assert issue["state"] == "open" and "P1 --> P2" in issue["body"]
    assert statuses["2" * 40][0]["state"] == "pending"
    writes.clear()
    deps.refresh()
    assert writes == []
    pulls[1].update(state="closed", merged_at="2026-01-01")
    deps.refresh()
    assert "All dependencies merged" in pulls[2]["body"]
    assert statuses["2" * 40][0]["state"] == "success"
    assert "pulls/1" not in writes
    pulls[2]["head"]["sha"] = "a" * 40
    writes.clear()
    deps.refresh()
    assert writes == ["statuses/" + "a" * 40]


def test_distinguish_missing_pr_from_api_error(monkeypatch):
    def fail(_):
        raise HTTPError("https://example.org", code, "failed", None, None)

    monkeypatch.setattr(deps, "api", fail)
    code = 404
    assert deps.lookup(12) is None
    code = 403
    with pytest.raises(HTTPError):
        deps.lookup(12)


def test_empty_graph_and_tracker_guard():
    g = snapshot()
    assert "No open pull requests" in g.tracker(deps.START + deps.END)
    with pytest.raises(ValueError):
        g.tracker("Unrelated issue")


def test_short_label_does_not_replace_table_title():
    g = snapshot(pr(1, body="<!-- graph-label: Subgraph matching -->"), pr(2, "1"))
    assert "#1 Subgraph matching" in g.diagram()
    assert "| #1 Change 1 | Open |" in g.description(2)
    assert "@" not in deps.graph_label(pr(3, body="<!-- graph-label: @user ] -->"))


def test_no_overwrite_of_concurrent_edit(monkeypatch):
    a = pr(1)
    monkeypatch.setattr(deps, "open_pulls", lambda: [a])
    monkeypatch.setattr(deps, "update_status", lambda *_: None)
    body = snapshot(a).tracker(deps.START + deps.END)

    def fake(path, method="GET", **changes):
        assert method == "GET"
        if path == "pulls/1":
            return pr(1, body="New human edit")
        return {"body": body, "state": "open"}

    monkeypatch.setattr(deps, "api", fake)
    with pytest.raises(RuntimeError, match="PR changed"):
        deps.refresh()
