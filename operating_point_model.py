"""Model routing shared by the GUI and headless operating-point entry points."""

from beamplasma.operating_point import EquilibriumModel


def operating_point_model(model, provider):
    if provider == "reduced_0.5D":
        return model
    return EquilibriumModel(model, provider)
