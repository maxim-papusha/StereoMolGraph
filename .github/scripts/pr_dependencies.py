"""Maintain StereoMolGraph's merge order using PR metadata only."""

import json
import os
import re
from collections import defaultdict
from graphlib import CycleError, TopologicalSorter
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

TRACKER = 90
CONTEXT = "PR dependencies"
START = "<!-- dependency-status:start -->"
END = "<!-- dependency-status:end -->"
EMPTY = "<!-- dependencies: -->"
DECLARATION = re.compile(r"<!-- dependencies: *([0-9, ]*) *-->")
COLORS = {
    "current": "#bfdbfe",
    "merged": "#bbf7d0",
    "waiting": "#fde68a",
    "other": "#e5e7eb",
    "error": "#fecaca",
}


def check_markers(body):
    if START not in body and END not in body:
        return False
    if (
        body.count(START) != 1
        or body.count(END) != 1
        or body.find(START) > body.find(END)
    ):
        raise ValueError("Check dependency status markers")
    return True


def declarations(body):
    """Read one standalone comment. Reject ambiguous markers before writing."""
    if check_markers(body):
        section = body.split(START)[1].split(END)[0]
        if "<!-- dependencies" in section:
            raise ValueError("Move the dependency declaration outside the status block")
    lines = [
        line.strip()
        for line in body.splitlines()
        if line.lstrip().lower().startswith("<!-- dependencies")
    ]
    if not lines:
        return None
    match = DECLARATION.fullmatch(lines[0])
    if len(lines) != 1 or not match:
        raise ValueError("Use one dependencies comment with comma-separated PR numbers")
    raw = match.group(1).strip()
    if not raw:
        return []
    parts = [s.strip() for s in raw.split(",")]
    if len(parts) > 25 or any(not re.fullmatch(r"[1-9][0-9]{0,8}", s) for s in parts):
        raise ValueError("Use up to 25 positive PR numbers separated by commas")
    return list(dict.fromkeys(map(int, parts)))


def replace_block(body, section):
    """Preserve everything outside the two markers, including line endings."""
    newline = "\r\n" if "\r\n" in body else "\n"
    block = newline.join([START, *section.splitlines(), END])
    if not check_markers(body):
        return body + (newline * 2 if body else "") + block
    return body.split(START)[0] + block + body.split(END)[1]


def plain(text):
    # Only plain text can enter Mermaid and the tracker's Markdown table.
    words = re.sub(r"[^a-zA-Z0-9+ -]", " ", text).split()
    return " ".join(words)[:90] or "Pull request"


def title(pr):
    return plain(pr.get("title", ""))


def graph_label(pr):
    match = re.search(
        r"^<!-- graph-label: ([^\r\n]{1,42}) -->\r?$", pr.get("body") or "", re.M
    )
    if match:
        return plain(match[1])
    label = title(pr)
    if len(label) > 42:
        label = label[:42].rsplit(" ", 1)[0] + "..."
    return label


def ancestors(n, edges):
    seen = set()
    todo = [n]
    while todo:
        node = todo.pop()
        if node not in seen:
            seen.add(node)
            todo.extend(edges.get(node, []))
    return seen


class Graph:
    """Snapshot of all open PRs and direct references to closed or missing PRs."""

    def __init__(self, pulls, lookup):
        self.prs = {pr["number"]: pr for pr in pulls}
        self.edges = {}
        self.errors = {}
        self.undeclared = set()
        for n, pr in self.prs.items():
            try:
                deps = declarations(pr.get("body") or "")
                if deps is None:
                    self.undeclared.add(n)
                self.edges[n] = deps or []
            except ValueError as exc:
                self.errors[n] = str(exc)
                self.edges[n] = []
        for n in sorted(
            {d for deps in self.edges.values() for d in deps} - self.prs.keys()
        ):
            self.prs[n] = lookup(n) or {}
        self.results = {n: self.result(n) for n in self.edges}

    def state(self, n):
        pr = self.prs[n]
        if pr.get("merged_at"):
            return "Merged"
        if pr.get("state") == "closed":
            return "Closed without merging"
        if pr.get("state") == "open":
            return "Draft" if pr.get("draft") else "Open"
        return "Missing PR"

    def result(self, n):
        upstream = ancestors(n, self.edges)
        try:
            TopologicalSorter({i: self.edges.get(i, []) for i in upstream}).prepare()
        except CycleError:
            return "failure", "Dependency cycle"
        for i in sorted(upstream):
            if i in self.errors:
                return "failure", f"#{i} · {self.errors[i]}"
            if self.state(i) in ("Closed without merging", "Missing PR"):
                return "failure", f"#{i} · {self.state(i)}"
        waiting = sum(self.state(i) != "Merged" for i in self.edges[n])
        if waiting:
            noun = "dependency" if waiting == 1 else "dependencies"
            return "pending", f"Waiting for {waiting} {noun}"
        if self.edges[n]:
            return "success", "All dependencies merged"
        return "success", "No declared dependencies"

    def diagram(self, focus=None):
        upstream = set(self.prs) if focus is None else ancestors(focus, self.edges)
        nodes = upstream.copy()
        if focus is not None:
            nodes.update(n for n, deps in self.edges.items() if focus in deps)
        lines = ["```mermaid", "flowchart TD"]
        styles = set()
        for n in sorted(nodes):
            state = self.state(n)
            if n == focus:
                style = "current"
            elif state == "Merged":
                style = "merged"
            elif (
                state not in ("Open", "Draft")
                or self.results.get(n, ("",))[0] == "failure"
            ):
                style = "error"
            elif focus is None and self.results.get(n, ("",))[0] == "success":
                style = "other"
            elif n in upstream:
                style = "waiting"
            else:
                style = "other"
            styles.add(style)
            label = graph_label(self.prs[n])
            lines.append(f'    P{n}["#{n} {label}"]:::{style}')
        for n in sorted(nodes):
            for d in self.edges.get(n, []):
                if d in nodes:
                    lines.append(f"    P{d} --> P{n}")
        for style in sorted(styles):
            lines.append(
                f"    classDef {style} fill:{COLORS[style]},"
                "stroke:#475569,color:#111827"
            )
        return "\n".join([*lines, "```"])

    def description(self, n):
        body = self.prs[n].get("body") or ""
        if n in self.errors:
            return body
        if n in self.undeclared:
            nl = "\r\n" if "\r\n" in body else "\n"
            body += (nl * 2 if body else "") + EMPTY
        lines = [
            "## Dependencies",
            "",
            f"**{self.results[n][1]}** · Full graph in #{TRACKER}",
        ]
        if self.edges[n]:
            lines.extend(["", "| Prerequisite | State |", "| --- | --- |"])
            for d in self.edges[n]:
                lines.append(f"| #{d} {title(self.prs[d])} | {self.state(d)} |")
        lines.extend(["", self.diagram(n)])
        return replace_block(body, "\n".join(lines))

    def tracker(self, body):
        if START not in body:
            raise ValueError("Missing tracker marker")
        lines = ["## Merge order", ""]
        if not self.edges:
            lines.append("No open pull requests.")
        else:
            lines.extend(
                [
                    self.diagram(),
                    "",
                    "Gray PRs have no outstanding dependencies. Yellow PRs are "
                    "waiting, green PRs have merged and red indicates a problem.",
                    "",
                    "| Pull request | State | Waits for | Dependency status |",
                    "| --- | --- | --- | --- |",
                ]
            )
            for n in sorted(self.edges):
                deps = ", ".join(
                    f"#{i}" for i in self.edges[n] if self.state(i) != "Merged"
                )
                lines.append(
                    f"| #{n} {title(self.prs[n])} | {self.state(n)} "
                    f"| {deps or '—'} | {self.results[n][1]} |"
                )
        return replace_block(body, "\n".join(lines))


def api(path, method="GET", **fields):
    url = f"https://api.github.com/repos/{os.environ['GITHUB_REPOSITORY']}/{path}"
    request = Request(
        url,
        method=method,
        headers={
            "Authorization": f"Bearer {os.environ['GH_TOKEN']}",
            "Accept": "application/vnd.github+json",
            "Content-Type": "application/json",
        },
        data=json.dumps(fields).encode() if fields else None,
    )
    with urlopen(request, timeout=30) as response:
        return json.load(response)


def open_pulls():
    page = 1
    while True:
        batch = api(f"pulls?state=open&per_page=100&page={page}")
        yield from batch
        if len(batch) < 100:
            return
        page += 1


def lookup(n):
    try:
        return api(f"pulls/{n}")
    except HTTPError as exc:
        if exc.code != 404:
            raise
        return None


def update_status(sha, results):
    # A commit status is shared by every PR using this head. Be conservative.
    priority = {"success": 0, "pending": 1, "failure": 2}
    state, message = max(results, key=lambda pair: priority[pair[0]])
    current = api(f"commits/{sha}/status?per_page=100")["statuses"]
    if any(
        s["context"] == CONTEXT and s["state"] == state and s["description"] == message
        for s in current
    ):
        return
    repo = os.environ["GITHUB_REPOSITORY"]
    api(
        f"statuses/{sha}",
        "POST",
        context=CONTEXT,
        state=state,
        description=message,
        target_url=f"https://github.com/{repo}/issues/{TRACKER}",
    )


def refresh():
    graph = Graph(open_pulls(), lookup)
    failures = []
    statuses = defaultdict(list)
    for n in graph.edges:
        pr = graph.prs[n]
        statuses[pr["head"]["sha"]].append(graph.results[n])
        body = graph.description(n)
        if body == (pr.get("body") or ""):
            continue
        try:
            # Do not overwrite an edit made after the initial list request.
            live = api(f"pulls/{n}")
            if (
                live["state"] != "open"
                or live["body"] != pr["body"]
                or live["head"]["sha"] != pr["head"]["sha"]
            ):
                raise ValueError("PR changed during refresh")
            api(f"pulls/{n}", "PATCH", body=body)
        except (URLError, TimeoutError, ValueError) as exc:
            failures.append(f"PR #{n} · {exc}")

    for sha, results in statuses.items():
        try:
            update_status(sha, results)
        except (URLError, TimeoutError, ValueError) as exc:
            failures.append(f"Status for {sha} · {exc}")

    tracker = api(f"issues/{TRACKER}")
    body = graph.tracker(tracker["body"] or "")
    if body != tracker["body"] or tracker["state"] != "open":
        api(f"issues/{TRACKER}", "PATCH", body=body, state="open")
    if failures:
        raise RuntimeError("\n".join(failures))


if __name__ == "__main__":
    refresh()
