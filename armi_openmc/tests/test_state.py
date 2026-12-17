"""Cross sections at the state a block carries."""

import pytest
from armi.reactor.flags import Flags

from armi_openmc.blocks import BlockBuilder
from armi_openmc.materials import MaterialFactory, NuclideMapper
from armi_openmc.state import componentState
from armi_openmc.tests.conftest import crossSections, needsData

KELVIN = 273.15


def _fuelBlock(r):
    return next(b for b in r.core.iterBlocks() if b.getComponent(Flags.FUEL, quiet=True))


def _coolant(b):
    return next(c for c in b if c.hasFlags(Flags.COOLANT))


def _clear(b):
    for name in ("THeffectiveFuelTemp", "THcoolantTempAvg", "THcoolantDensity"):
        b.p[name] = 0.0 if name == "THeffectiveFuelTemp" else None


def test_aBlockWithNoStateKeepsItsComponents(c5g7):
    b = _fuelBlock(c5g7)
    _clear(b)
    for c in b:
        densities, temperature = componentState(b, c)
        assert temperature == c.temperatureInC
        assert densities == c.getNumberDensities()


def test_theBlockStateSetsTemperaturesAndTheCoolantDensity(fftf):
    b = _fuelBlock(fftf)
    coolant = _coolant(b)
    try:
        b.p.THeffectiveFuelTemp = 600.0
        b.p.THcoolantTempAvg = 280.0
        b.p.THcoolantDensity = 0.5 * coolant.density()
        for c in b:
            _densities, temperature = componentState(b, c)
            fuel = c.hasFlags(Flags.FUEL) and not c.hasFlags(Flags.GAP)
            assert temperature == (600.0 if fuel else 280.0)
        densities, _ = componentState(b, coolant)
        for nuc, n in coolant.getNumberDensities().items():
            assert densities[nuc] == pytest.approx(0.5 * n)
    finally:
        _clear(b)


@needsData
def test_theMaterialsTheBuilderMakesCarryTheState(c5g7):
    b = _fuelBlock(c5g7)
    try:
        b.p.THeffectiveFuelTemp = 600.0
        b.p.THcoolantTempAvg = 280.0
        factory = MaterialFactory(NuclideMapper(crossSections()))
        BlockBuilder(factory).build(b)
        temperatures = {
            factory.owners[m.id].hasFlags(Flags.FUEL): m.temperature
            for m in factory.materials
            if m.id in factory.owners
        }
        assert temperatures[True] == pytest.approx(600.0 + KELVIN)
        assert temperatures[False] == pytest.approx(280.0 + KELVIN)
    finally:
        _clear(b)
