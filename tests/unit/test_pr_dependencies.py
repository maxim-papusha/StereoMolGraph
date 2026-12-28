from pathlib import Path
from runpy import run_path

import pytest


@pytest.mark.parametrize("draft", [False, True])
def test_open_prerequisite_found_by_lookup_is_pending(draft):
    script = Path(__file__).parents[2] / ".github/scripts/pr_dependencies.py"
    graph = run_path(str(script))["Graph"](
        [{"number": 1, "state": "open", "body": "<!-- dependencies: 2 -->"}],
        lambda n: {"number": n, "state": "open", "draft": draft},
    )
    node = next(line for line in graph.diagram().splitlines() if "P2[" in line)
    assert node.endswith(":::pending")
