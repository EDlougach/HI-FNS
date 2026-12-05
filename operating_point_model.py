"""Model routing shared by the GUI and headless operating-point entry points."""

from beamplasma.operating_point import EquilibriumModel


def operating_point_model(model, provider, *, equilibrium=None):
    if provider == "reduced_0.5D":
        return model
    if equilibrium is None:
        return EquilibriumModel(model, provider)
    return EquilibriumModel(model, provider, equilibrium=equilibrium)
