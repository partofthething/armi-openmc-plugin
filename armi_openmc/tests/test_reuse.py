"""Reusing a statepoint whose model is unchanged (globalFlux.solve), without running OpenMC."""

from types import SimpleNamespace

from armi_openmc import globalFlux, runner
from armi_openmc.options import OpenMCOptions


def _model(text):
    def export(path):
        # as OpenMC does: a path that does not end in .xml is a folder
        assert str(path).endswith(".xml"), path
        with open(path, "w") as f:
            f.write(text)

    return SimpleNamespace(model=SimpleNamespace(export_to_model_xml=export), multigroup=None)


def _solve(monkeypatch, tmp_path, text):
    runs = []
    monkeypatch.setattr(
        runner, "run", lambda options, workdir, **kw: runs.append(workdir) or "new.h5"
    )
    monkeypatch.setattr(runner, "lastStatepoint", lambda workdir: "old.h5")
    monkeypatch.setattr(globalFlux, "CoreResults", lambda model, statepoint: statepoint)
    statepoint = globalFlux.solve(_model(text), OpenMCOptions(reuseStatepoint=True), str(tmp_path))
    return statepoint, runs


def test_anUnchangedModelIsReusedAndItsFileLeftAlone(monkeypatch, tmp_path):
    model = tmp_path / "model.xml"
    model.write_text("<model/>")
    before = model.stat()
    statepoint, runs = _solve(monkeypatch, tmp_path, "<model/>")
    assert statepoint == "old.h5" and not runs
    assert model.stat().st_ino == before.st_ino and model.stat().st_mtime_ns == before.st_mtime_ns
    assert [p.name for p in tmp_path.iterdir()] == ["model.xml"]


def test_aChangedModelReplacesTheFileAndRuns(monkeypatch, tmp_path):
    (tmp_path / "model.xml").write_text("<model/>")
    statepoint, runs = _solve(monkeypatch, tmp_path, "<model changed='yes'/>")
    assert statepoint == "new.h5" and runs == [str(tmp_path)]
    assert (tmp_path / "model.xml").read_text() == "<model changed='yes'/>"
    assert [p.name for p in tmp_path.iterdir()] == ["model.xml"]


def test_askingWhetherARunIsReusableChangesNothing(monkeypatch, tmp_path):
    monkeypatch.setattr(runner, "lastStatepoint", lambda workdir: "old.h5")
    assert globalFlux.reusableStatepoint(_model("<model/>"), str(tmp_path)) is None
    (tmp_path / "model.xml").write_text("<model/>")
    assert globalFlux.reusableStatepoint(_model("<model/>"), str(tmp_path)) == "old.h5"
    assert globalFlux.reusableStatepoint(_model("<model changed='yes'/>"), str(tmp_path)) is None
    assert (tmp_path / "model.xml").read_text() == "<model/>"
    assert [p.name for p in tmp_path.iterdir()] == ["model.xml"]
