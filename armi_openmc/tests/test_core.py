"""Whole-core models of the example reactors (built, not run)."""

import openmc
import pytest
from armi.reactor.flags import Flags

from armi_openmc.core import CoreModelBuilder
from armi_openmc.tests.conftest import needsData


@needsData
def test_c5g7QuarterStaysAQuarter(c5g7, options):
    model = CoreModelBuilder(c5g7.core, options).build()
    assert model.cut
    assert model.domainFraction == 0.25
    assert len(model.blockCells) == 36
    assert set(model.copies.values()) == {1}
    root = next(iter(model.model.geometry.root_universe.cells.values()))
    assert isinstance(root.fill, openmc.RectLattice)
    assert root.fill.shape == (3, 3)


@needsData
def test_c5g7CanUnfold(c5g7, options):
    options.symmetry = "full"
    model = CoreModelBuilder(c5g7.core, options).build()
    assert not model.cut
    assert max(model.copies.values()) == 4


@needsData
def test_c5g7Slice(c5g7, options):
    options.axialSlice = 30.0
    model = CoreModelBuilder(c5g7.core, options).build()
    assert len(model.blockCells) == 9


@needsData
def test_fftfFullHexCore(fftf, options):
    options.heterogeneousFlags = ["fuel"]
    model = CoreModelBuilder(fftf.core, options).build()
    assert not model.cut
    root = next(iter(model.model.geometry.root_universe.cells.values()))
    assert isinstance(root.fill, openmc.HexLattice)
    assert root.fill.orientation == "y"
    het = [b for b, m in model.blockModels.items() if m.heterogeneous and m.pinLattice is not None]
    assert het and all(b.hasFlags(Flags.FUEL) for b in het)


@needsData
def test_thirdCoreHexUnfolds(options):
    from armi.testing import loadTestReactor

    _o, r = loadTestReactor()  # the third-core sodium hex reactor
    options.blockModel = "homogenized"
    model = CoreModelBuilder(r.core, options).build()
    assert not model.cut
    copies = {b.parent.spatialLocator.getRingPos(): n for b, n in model.copies.items()}
    assert copies[(1, 1)] == 1
    assert all(n == 3 for (ring, _), n in copies.items() if ring > 1)


@needsData
def test_emptyPositionsHoldTheOuterFill(fftf, options):
    """Lattice positions without an assembly are what lies outside the assemblies, not void."""
    options.blockModel = "homogenized"
    options.outerFill = "Outer Radial Shield"
    model = CoreModelBuilder(fftf.core, options).build()
    root = next(iter(model.model.geometry.root_universe.cells.values()))
    universes = [u for ring in root.fill.universes for u in ring]
    assert not any(u.name == "void" for u in universes)
    assert any(u.name == "outer fill" for u in universes)
    assert root.fill.outer.name == "outer fill"


@needsData
def test_cartesianCoreInACylinder(c5g7, options):
    """A square lattice inside a larger cylinder, the space between filled (a pool, a drum)."""
    import pytest

    options.symmetry = "full"
    options.blockModel = "homogenized"
    options.coreRadius = 200.0
    fill = next(iter(c5g7.core.iterBlocks())).getType()
    options.outerFill = fill
    model = CoreModelBuilder(c5g7.core, options).build()
    root = next(iter(model.model.geometry.root_universe.cells.values()))
    cylinders = [s for s in root.region.get_surfaces().values() if isinstance(s, openmc.ZCylinder)]
    assert [c.r for c in cylinders] == [200.0]
    assert root.fill.outer.name == "outer fill"
    options.coreRadius = 10.0
    with pytest.raises(ValueError, match="cuts through"):
        CoreModelBuilder(c5g7.core, options).build()


@needsData
def test_aModelIsTheSameFileHoweverManyWereBuiltBeforeIt(c5g7, options, tmp_path):
    """reuseStatepoint compares model files, so OpenMC's object numbers must not carry over."""
    first, second = tmp_path / "first.xml", tmp_path / "second.xml"
    CoreModelBuilder(c5g7.core, options).build().model.export_to_model_xml(first)
    CoreModelBuilder(c5g7.core, options).build()
    CoreModelBuilder(c5g7.core, options).build().model.export_to_model_xml(second)
    assert first.read_text() == second.read_text()


def _withDensities(component, densities):
    """A context that holds ``component`` at ``densities`` and then puts it back."""
    import contextlib

    @contextlib.contextmanager
    def state():
        before = component.getNumberDensities()
        component.setNumberDensities(densities)
        try:
            yield
        finally:
            component.setNumberDensities(before)

    return state()


def _splitFirstFuelBlock(core, fraction=0.25):
    """The first block holding fuel, and axial parts that take its largest component without
    actinides out below ``fraction`` of the block's height and put it at twice its density
    above."""
    from armi.nucDirectory import nuclideBases

    def hasActinides(c):
        return any(nuclideBases.byName[n].z > 89 for n in c.getNumberDensities())

    b = next(b for b in core.iterBlocks() if any(hasActinides(c) for c in b))
    coolant = max(
        (c for c in b if c.getNumberDensities() and not hasActinides(c)), key=lambda c: c.getArea()
    )
    split = b.p.zbottom + fraction * (b.p.ztop - b.p.zbottom)
    doubled = {n: 2.0 * d for n, d in coolant.getNumberDensities().items()}
    parts = [(split, _withDensities(coolant, {})), (b.p.ztop, _withDensities(coolant, doubled))]
    return b, coolant, split, parts


@needsData
def test_aBlockInAxialPartsIsOneCellFilledWithAStack(c5g7, options):
    """Each part is the block built in its state, below or above a new plane; the block keeps its
    one cell, so it is tallied as it was."""
    whole = CoreModelBuilder(c5g7.core, options).build()
    b, coolant, split, parts = _splitFirstFuelBlock(c5g7.core)
    before = coolant.getNumberDensities()
    model = CoreModelBuilder(
        c5g7.core, options, axialParts=lambda block: parts if block is b else None
    ).build()

    assert coolant.getNumberDensities() == before
    assert len(model.blockCells) == len(whole.blockCells)
    stack = model.blockCells[b].fill
    assert stack.name.endswith("parts")
    lower, upper = stack.cells.values()
    assert [s.z0 for s in lower.region.get_surfaces().values()] == [split]
    assert [s.z0 for s in upper.region.get_surfaces().values()] == [split]
    assert model.blockModels[b].fissionableCells
    assert model.blockModels[b].pinLattice is None

    def materials(cell):
        return {m.name for m in cell.fill.get_all_materials().values()}

    # Built from the block in each state: one part holds the coolant at twice its density, the
    # other has none of it, and neither is the block as it was.
    assert materials(lower) != materials(upper)
    planes = {s.z0 for s in model.model.geometry.get_all_surfaces().values() if s.type == "z-plane"}
    wholePlanes = {
        s.z0 for s in whole.model.geometry.get_all_surfaces().values() if s.type == "z-plane"
    }
    assert planes - wholePlanes == {split}


@needsData
def test_aSliceThroughABlockInPartsTakesThePartItCrosses(c5g7, options):
    b, _coolant, split, parts = _splitFirstFuelBlock(c5g7.core, fraction=0.75)
    options.axialSlice = 0.5 * (b.p.zbottom + split)
    entered = []

    def recording(k, state):
        import contextlib

        @contextlib.contextmanager
        def wrapped():
            entered.append(k)
            with state:
                yield

        return wrapped()

    recorded = [(top, recording(k, state)) for k, (top, state) in enumerate(parts)]
    model = CoreModelBuilder(
        c5g7.core, options, axialParts=lambda block: recorded if block is b else None
    ).build()
    assert entered == [0]
    assert not model.blockCells[b].fill.name.endswith("parts")


@needsData
def test_axialPartsMustSpanTheBlock(c5g7, options):
    b, _coolant, split, parts = _splitFirstFuelBlock(c5g7.core)
    for wrong in ([(split, parts[0][1])], [(b.p.ztop, parts[0][1]), (split, parts[1][1])]):
        with pytest.raises(ValueError, match="axial parts"):
            CoreModelBuilder(
                c5g7.core, options, axialParts=lambda block, w=wrong: w if block is b else None
            ).build()
