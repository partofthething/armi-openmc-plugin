"""
The state a block's cross sections are taken at.

ARMI keeps the thermal-hydraulic state a neutronics kernel's cross sections depend on on each
block: ``THeffectiveFuelTemp`` (the temperature Doppler broadening is evaluated at),
``THcoolantTempAvg`` and ``THcoolantDensity``. Whatever put them there (a thermal-hydraulics
solver, a reactivity coefficient moving one of them, a hand-set uniform state) is what the model
solves. A component's own ``temperatureInC`` is where its dimensions were expanded to; the
geometry stays as ARMI built it.

When a block carries a state:

* its fuel takes the effective fuel temperature;
* every other component takes the coolant temperature, as lattice codes take the cladding and
  structure;
* its coolant's number densities are scaled to the block's coolant density.

A block that carries nothing (no thermal-hydraulic solution yet) keeps every component's own
temperature and densities.
"""

from armi.reactor.flags import Flags


def fuelTemperature(block) -> float | None:
    """The block's effective fuel temperature in Celsius, if it carries one."""
    return block.p.get("THeffectiveFuelTemp", None) or None


def coolantTemperature(block) -> float | None:
    """The block's average coolant temperature in Celsius, if it carries one."""
    return block.p.get("THcoolantTempAvg", None) or None


def coolantDensity(block) -> float | None:
    """The block's average coolant density in g/cc, if it carries one."""
    return block.p.get("THcoolantDensity", None) or None


def isFuel(component) -> bool:
    return component.hasFlags(Flags.FUEL) and not component.hasFlags(Flags.GAP)


def componentState(block, component) -> tuple[dict, float]:
    """``(number densities, temperature in C)`` of a component at its block's state."""
    densities = component.getNumberDensities()
    temperature = component.temperatureInC
    fuelT, coolantT = fuelTemperature(block), coolantTemperature(block)
    if isFuel(component):
        temperature = fuelT or temperature
    else:
        temperature = coolantT or temperature
    rho = coolantDensity(block)
    if rho and component.hasFlags(Flags.COOLANT):
        built = component.density()
        if built > 0.0:
            densities = {nuc: n * rho / built for nuc, n in densities.items()}
    return densities, temperature
