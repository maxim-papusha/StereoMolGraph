"""Maintain StereoMolGraph's merge order using PR metadata only."""

import json
import os
import re
import time
from collections import defaultdict
from graphlib import CycleError, TopologicalSorter
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

TRACKER = 90
CONTEXT = "PR dependencies"
BOT = "github-actions[bot]"
DECLARATION = re.compile(r"<!-- dependencies:([0-9, ]*)-->")
COLORS = {
    "success": "#dbeafe",
    "merged": "#bbf7d0",
    "pending": "#fef3c7",
    "failure": "#fecaca",
}


def declarations(body):
    """Read one standalone dependency declaration."""
    lines = [
        line.strip()
        for line in body.splitlines()
        if line.lstrip().lower().startswith("<!-- dependencies")
    ]
    if not lines:
        return []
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


def title(pr, *, mermaid=False):
    """Shorten graph labels before escaping markup. Keep full titles in Markdown."""
    text = " ".join(pr.get("title", "").split()) or "Pull request"
    if mermaid and len(text) > 32:
        phrase = re.split(r" (?:and|as|for|to|with) ", text, maxsplit=1)[0]
        text = phrase if 16 <= len(phrase) <= 32 else text[:32].rsplit(" ", 1)[0] + "…"
    prefix = "#" if mermaid else "&#"
    return "".join(
        char if char.isalnum() or char in " +.,:()-/…" else f"{prefix}{ord(char)};"
        for char in text
    )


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
        for n, pr in self.prs.items():
            try:
                self.edges[n] = declarations(pr.get("body") or "")
            except ValueError as exc:
                self.errors[n] = str(exc)
                self.edges[n] = []
        self.dependents = defaultdict(list)
        for n in sorted(self.edges):
            for d in self.edges[n]:
                self.dependents[d].append(n)
        for n in sorted(self.dependents.keys() - self.prs.keys()):
            self.prs[n] = lookup(n) or {}
        self.waits = {
            n: [d for d in deps if self.state(d) != "Merged"]
            for n, deps in self.edges.items()
        }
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
        waiting = len(self.waits[n])
        if waiting:
            noun = "dependency" if waiting == 1 else "dependencies"
            return "pending", f"Waiting for {waiting} {noun}"
        if self.edges[n]:
            return "success", "All dependencies merged"
        return "success", "No declared dependencies"

    def merge_order(self):
        """Show prerequisites first, then any PRs stalled by cycles."""
        sorter = TopologicalSorter(self.waits)
        try:
            sorter.prepare()
        except CycleError:
            pass  # get_ready still returns the unaffected part of the graph.
        order = []
        while sorter.is_active():
            ready = sorter.get_ready()
            order.extend(sorted(n for n in ready if n in self.edges))
            sorter.done(*ready)
        return order + sorted(self.edges.keys() - set(order))

    def diagram(self):
        lines = ["```mermaid", "flowchart LR"]
        nodes = self.dependents.keys() | {n for n, deps in self.edges.items() if deps}
        # Keep the layout stable across refreshes regardless of GitHub's list order.
        for n in sorted(nodes, reverse=True):
            state = self.state(n)
            if n in self.results:
                style = self.results[n][0]
            elif state in ("Open", "Draft"):
                style = "pending"
            else:
                style = "merged" if state == "Merged" else "failure"
            label = title(self.prs[n], mermaid=True)
            if state != "Open":
                label += f" · {state}"
            lines.append(f'    P{n}["#{n} {label}"]:::{style}')
        for n in sorted(self.edges, reverse=True):
            for d in self.edges[n]:
                lines.append(f"    P{d} --> P{n}")
        for style, color in COLORS.items():
            lines.append(
                f"    classDef {style} fill:{color},stroke:#475569,color:#111827"
            )
        return "\n".join([*lines, "```"])

    def pr_comment(self, n):
        lines = [f"**{CONTEXT}** · {self.results[n][1]} · Full graph in #{TRACKER}"]
        if self.edges[n]:
            deps = ", ".join(f"#{d} ({self.state(d)})" for d in self.edges[n])
            lines.append(f"Prerequisites · {deps}")
        if n in self.dependents:
            lines.append(
                "Required by · " + ", ".join(f"#{d}" for d in self.dependents[n])
            )
        return "  \n".join(lines)

    def tracker_comment(self):
        lines = ["## Merge order", ""]
        if not self.edges:
            return "\n".join([*lines, "No open pull requests."])

        order = self.merge_order()
        # GitHub expands PR numbers into full titles inside Markdown lists.
        summary = []
        for n in order:
            status, message = self.results[n]
            if status == "failure":
                summary.append(f"**Blocked** · #{n} · {self.errors.get(n, message)}")
            elif status == "success":
                label = "No open prerequisites"
                if self.state(n) == "Draft":
                    label += " (draft)"
                clears = [
                    f"#{d}" for d in self.dependents.get(n, []) if self.waits[d] == [n]
                ]
                note = f" · Unblocks {', '.join(clears)}" if clears else ""
                summary.append(f"**{label}** · #{n} {title(self.prs[n])}{note}")
        lines.append("  \n".join(summary))

        if self.dependents:
            lines.extend(
                [
                    "",
                    self.diagram(),
                    "",
                    "Blue means unblocked, yellow means waiting, green means merged "
                    "and red indicates a problem.",
                ]
            )
        lines.extend(
            [
                "",
                "<details>",
                "<summary>All pull requests and prerequisites</summary>",
                "",
                "| Pull request | State | Waits for |",
                "| --- | --- | --- |",
            ]
        )
        for n in order:
            deps = ", ".join(f"#{d}" for d in self.waits[n])
            lines.append(
                f"| #{n} {title(self.prs[n])} | {self.state(n)} | {deps or '—'} |"
            )
        return "\n".join([*lines, "", "</details>"])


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


def items(path):
    """Iterate through GitHub list endpoints, including long discussions."""
    page = 1
    while True:
        batch = api(f"{path}?per_page=100&page={page}")
        yield from batch
        if len(batch) < 100:
            return
        page += 1


def lookup(n):
    """Retry temporary lookup failures and reserve None for a 404."""
    for attempt in range(3):
        try:
            return api(f"pulls/{n}")
        except HTTPError as exc:
            if exc.code == 404:
                return None
            if attempt == 2 or exc.code not in (408, 500, 502, 503, 504):
                raise
        except (URLError, TimeoutError, ConnectionError):
            if attempt == 2:
                raise
        time.sleep(attempt + 1)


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


def publish_comment(number, content):
    """Only update this workflow's own comment in this discussion."""
    path = f"issues/{number}/comments"
    marker = f"<!-- stereomolgraph:pr-dependencies:{number} -->"
    body = f"{marker}\n{content}"
    for comment in items(path):
        author = comment.get("user") or {}
        if author.get("login") != BOT or author.get("type") != "Bot":
            continue
        current = (comment.get("body") or "").replace("\r\n", "\n")
        if current.partition("\n")[0] != marker:
            continue
        if current != body:
            api(f"issues/comments/{comment['id']}", "PATCH", body=body)
        return
    api(path, "POST", body=body)


def refresh():
    graph = Graph(items("pulls"), lookup)  # GitHub lists open PRs by default.
    failures = []
    statuses = defaultdict(list)
    for n in graph.edges:
        pr = graph.prs[n]
        statuses[pr["head"]["sha"]].append(graph.results[n])
        try:
            publish_comment(n, graph.pr_comment(n))
        except (URLError, TimeoutError, ValueError) as exc:
            failures.append(f"PR #{n} · {exc}")

    for sha, results in statuses.items():
        try:
            update_status(sha, results)
        except (URLError, TimeoutError, ValueError) as exc:
            failures.append(f"Status for {sha} · {exc}")

    path = f"issues/{TRACKER}"
    if api(path)["state"] != "open":
        api(path, "PATCH", state="open")
    publish_comment(TRACKER, graph.tracker_comment())
    if failures:
        raise RuntimeError("\n".join(failures))


if __name__ == "__main__":
    refresh()
