"""The example in docs/python.md runs as written."""

from __future__ import annotations

import re

from conftest import REPO


def test_docs_example_runs(tmp_path, monkeypatch):
    text = (REPO / "docs" / "python.md").read_text()
    blocks = re.findall(r"```python\n(.*?)```", text, flags=re.S)
    assert len(blocks) == 1
    monkeypatch.chdir(tmp_path)
    exec(compile(blocks[0], "docs/python.md", "exec"), {"__name__": "__docs__"})
    assert (tmp_path / "bundle" / "figures" / "curves.html").is_file()
