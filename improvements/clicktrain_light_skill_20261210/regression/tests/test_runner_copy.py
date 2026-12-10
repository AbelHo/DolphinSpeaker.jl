"""The copy of the skill's scripts used by the full-dataset runner (src/python/clicktrain/) must equal the skill's."""
import filecmp
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SKILL = os.path.normpath(os.path.join(HERE, "..", "..", "clicktrain-annotation"))
COPY = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "src", "python", "clicktrain"))
PARTS = ("scripts", os.path.join("assets", "presets"), os.path.join("assets", "params.example.toml"))


def files(root, part):
    p = os.path.join(root, part)
    if os.path.isfile(p):
        return [part]
    out = []
    for d, dirs, fs in os.walk(p):
        dirs[:] = [x for x in dirs if x != "__pycache__"]
        out += [os.path.relpath(os.path.join(d, f), root) for f in fs if not f.endswith(".pyc")]
    return sorted(out)


def test_runner_copy_equals_skill():
    assert os.path.isdir(COPY), f"{COPY} is missing"
    for part in PARTS:
        a, b = files(SKILL, part), files(COPY, part)
        assert a == b, f"{part}: files differ: only in the skill {sorted(set(a) - set(b))}, only in the copy {sorted(set(b) - set(a))}"
        diff = [f for f in a if not filecmp.cmp(os.path.join(SKILL, f), os.path.join(COPY, f), shallow=False)]
        assert not diff, f"src/python/clicktrain differs from the skill in {diff}: copy the skill's files again"
