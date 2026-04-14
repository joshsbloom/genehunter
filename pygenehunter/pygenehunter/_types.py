"""Data types for genetic map definitions."""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class Marker:
    """A genetic marker with allele frequencies."""

    name: str
    allele_freqs: tuple[float, ...]

    def __post_init__(self):
        if abs(sum(self.allele_freqs) - 1.0) > 1e-6:
            raise ValueError("Allele frequencies must sum to 1.0")


@dataclass(frozen=True)
class DiseaseModel:
    """Disease locus parameters for parametric linkage analysis."""

    disease_allele_freq: float
    penetrances: tuple[float, float, float]  # (hom_normal, het, hom_affected)

    def __post_init__(self):
        if len(self.penetrances) != 3:
            raise ValueError("penetrances must have exactly 3 values")


@dataclass(frozen=True)
class GeneticMap:
    """Marker map with inter-marker distances and disease model."""

    markers: tuple[Marker, ...]
    distances: tuple[float, ...]  # inter-marker cM, len = len(markers) - 1
    disease_model: DiseaseModel

    def __post_init__(self):
        if len(self.distances) != len(self.markers) - 1:
            raise ValueError("distances must have len(markers) - 1 elements")
