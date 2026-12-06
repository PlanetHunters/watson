"""The documents show how to call watson. This fails when a document passes an argument that the call does not have.

The README, AGENTS.md and the pages of docs/ are read for the blocks of Python that call ``Watson(...)`` and
``.vetting(...)``; every call has to fit the signature. A document that was true when it was written and
stopped being true when the code changed is found here, and not by the user who copies it.
"""
import ast
import inspect
import pathlib
import re

import pytest

from watson.watson import Watson

pytestmark = pytest.mark.smoke

ROOT = pathlib.Path(__file__).resolve().parents[2]
DOCUMENTS = [ROOT / "README.md", ROOT / "AGENTS.md"] + sorted((ROOT / "docs").rglob("*.md")) \
    + sorted((ROOT / "docs").rglob("*.rst"))
RST_BLOCK = re.compile(r"\.\. code-block:: python\n(?:\s*:[a-z-]+:.*\n)*\n((?:[ \t]+.*\n|\n)+)")


def fenced_blocks(text):
    """The blocks between ``` lines whose language is python or none. A line-by-line reader: a regular expression with an optional
    language takes the closing fence of a block for the opening of the next one."""
    block, language = None, None
    for line in text.splitlines():
        if line.strip().startswith("```"):
            if block is None:
                block, language = [], line.strip()[3:].strip().lower()
            else:
                if language in ("", "python", "py"):
                    yield "\n".join(block)
                block = None
        elif block is not None:
            block.append(line)


def python_blocks(text):
    yield from fenced_blocks(text)
    for block in RST_BLOCK.findall(text):
        indent = min((len(l) - len(l.lstrip()) for l in block.splitlines() if l.strip()), default=0)
        yield "\n".join(line[indent:] for line in block.splitlines())


def calls_in(document):
    for block in python_blocks(document.read_text(errors="ignore")):
        try:
            tree = ast.parse(block)
        except SyntaxError:
            continue  # a block with placeholders is not a call that can be checked
        for node in ast.walk(tree):
            if isinstance(node, ast.Call):
                name = node.func.attr if isinstance(node.func, ast.Attribute) else getattr(node.func, "id", None)
                if name in ("Watson", "vetting"):
                    yield name, node


def test_the_documented_calls_bind_to_the_real_signature():
    """
    Every documented call has to fit the signature: no argument that does not exist, none missing, none too many. The values
    are not checked, only how the call binds, which is what a user copying the example runs into first.
    """
    signatures = {"Watson": inspect.signature(Watson.__init__), "vetting": inspect.signature(Watson.vetting)}
    wrong = []
    for document in DOCUMENTS:
        for name, call in calls_in(document):
            if any(isinstance(argument, ast.Starred) for argument in call.args) \
                    or any(keyword.arg is None for keyword in call.keywords):
                continue  # *args or **kwargs in the example: it cannot be bound without running it
            try:
                signatures[name].bind(None, *[None] * len(call.args), **{k.arg: None for k in call.keywords})
            except TypeError as error:
                wrong.append(f"{document.relative_to(ROOT)} (line {call.lineno} of its code block) {name}(...): {error}")
    assert not wrong, "documented calls that do not fit: " + "; ".join(wrong)


def test_the_documents_that_are_checked_show_at_least_one_call():
    """If the parser stops finding the calls, the test above passes for the wrong reason."""
    assert sum(1 for document in DOCUMENTS for _ in calls_in(document)) >= 2
