"""Backend-independent scientific results records and coordinate definitions."""

from dataclasses import dataclass, field
from typing import Literal, Mapping, TypeAlias


RESULTS_SCHEMA_VERSION = 1

Data: TypeAlias = bool | int | float | str | None | tuple["Data", ...]
Availability: TypeAlias = Literal[
    "available", "partial", "unavailable", "not_computed", "not_applicable", "infeasible", "non_finite"
]
Provenance: TypeAlias = Literal["direct", "derived", "approximate", "unavailable"]
Applicability: TypeAlias = Literal["not_assessed", "within_range", "outside_range", "not_applicable"]


@dataclass(frozen=True)
class Coordinate:
    """An axis or an auxiliary coordinate over one or more named dimensions."""

    id: str
    unit: str
    dimensions: tuple[str, ...]
    values: Data
    definition: str = ""
    source: str = ""


@dataclass(frozen=True)
class IntegrationMeasure:
    """A Jacobian and optional quadrature weights for an integral on a grid."""

    id: str
    unit: str
    dimensions: tuple[str, ...]
    jacobian: Data = None
    weights: Data = None
    definition: str = ""
    method: str = ""


@dataclass(frozen=True)
class Grid:
    id: str
    dimensions: tuple[str, ...]
    shape: tuple[int, ...]
    coordinates: tuple[Coordinate, ...]
    location: str
    measures: tuple[IntegrationMeasure, ...] = ()
    parent_grid_ids: tuple[str, ...] = ()


@dataclass(frozen=True)
class NumericalMetadata:
    """Report only accuracy information known to the producing backend."""

    method: str
    convergence: str = "not_reported"
    settings: Mapping[str, object] = field(default_factory=dict)
    tolerances: Mapping[str, float] = field(default_factory=dict)
    residual_quantity_ids: tuple[str, ...] = ()


@dataclass(frozen=True)
class Quantity:
    id: str
    unit: str
    values: Data
    source: str
    provenance: Provenance
    dimensions: tuple[str, ...] = ()
    grid_ids: tuple[str, ...] = ()
    normalization: str = ""
    reference_frame: str = ""
    availability: Availability = "available"
    reason: str | None = None
    sample_status: Data = None
    model_active: bool | None = None
    applicability: Applicability = "not_assessed"
    applicability_reason: str | None = None
    entities: tuple[str, ...] = ()
    numerical: NumericalMetadata | None = None


@dataclass(frozen=True)
class Beamline:
    id: str
    source_index: int
    species: str


@dataclass(frozen=True)
class BeamComponent:
    id: str
    beamline_id: str
    source_index: int
    species: str
    energy_harmonic: int | None = None


@dataclass(frozen=True)
class ScanResult:
    grid: Grid
    feasible: tuple[bool, ...] | None
    quantities: Mapping[str, Quantity]


@dataclass(frozen=True)
class ScientificResult:
    backend: str
    backend_version: str
    fidelity: str
    run_kind: str
    coupling: str
    effective_inputs: Mapping[str, object]
    models: Mapping[str, object]
    numerical: NumericalMetadata
    feasible: bool | None
    grids: Mapping[str, Grid]
    quantities: Mapping[str, Quantity]
    beamlines: tuple[Beamline, ...] = ()
    beam_components: tuple[BeamComponent, ...] = ()
    infeasible_reason: str | None = None
    applicability: Applicability = "not_assessed"
    applicability_reason: str | None = None
    scan: ScanResult | None = None
    run_id: str | None = None
    device: str | None = None
    provenance: Mapping[str, object] = field(default_factory=dict)
    schema_version: int = RESULTS_SCHEMA_VERSION
