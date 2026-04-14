"""Tests for data types and LINKAGE I/O."""

import tempfile
from pathlib import Path

import numpy as np
import pytest

from pygenehunter import (
    Marker, DiseaseModel, GeneticMap,
    cm_to_theta, theta_to_cm,
    write_locus_file, read_locus_file,
    write_pedigree_file, read_pedigree_file,
)


def test_cm_to_theta_kosambi():
    assert cm_to_theta(0.0) == pytest.approx(0.0)
    assert cm_to_theta(50.0) == pytest.approx(0.5 * np.tanh(1.0))
    # Round-trip
    cm = np.array([1.0, 5.0, 10.0, 20.0])
    assert theta_to_cm(cm_to_theta(cm)) == pytest.approx(cm)


def test_cm_to_theta_haldane():
    cm = np.array([1.0, 5.0, 10.0])
    theta = cm_to_theta(cm, map_function="haldane")
    cm_back = theta_to_cm(theta, map_function="haldane")
    assert cm_back == pytest.approx(cm)


def test_marker_validation():
    Marker("m1", (0.5, 0.5))
    with pytest.raises(ValueError):
        Marker("m1", (0.3, 0.3))  # doesn't sum to 1


def test_locus_file_roundtrip():
    markers = [
        Marker("D1S1", (0.3, 0.7)),
        Marker("D1S2", (0.5, 0.5)),
        Marker("D1S3", (0.2, 0.3, 0.5)),
    ]
    dm = DiseaseModel(0.01, (0.001, 0.999, 0.999))
    gmap = GeneticMap(tuple(markers), (5.0, 10.0), dm)

    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "loci.dat"
        write_locus_file(gmap, path)
        gmap2 = read_locus_file(path)

    assert len(gmap2.markers) == 3
    assert gmap2.markers[0].name == "D1S1"
    assert gmap2.markers[2].allele_freqs == pytest.approx((0.2, 0.3, 0.5), abs=1e-3)
    assert gmap2.distances == pytest.approx(gmap.distances, abs=0.1)
    assert gmap2.disease_model.disease_allele_freq == pytest.approx(0.01, abs=1e-4)


def test_pedigree_file_roundtrip():
    ped = {
        "ped_id": np.array(["fam1", "fam1", "fam1"]),
        "ind_id": np.array(["1", "2", "3"]),
        "father_id": np.array(["0", "0", "1"]),
        "mother_id": np.array(["0", "0", "2"]),
        "sex": np.array([1, 2, 1]),
        "affected": np.array([1, 1, 2]),
        "marker1_1": np.array([1, 2, 1]),
        "marker1_2": np.array([2, 2, 2]),
        "marker2_1": np.array([1, 1, 1]),
        "marker2_2": np.array([1, 2, 2]),
    }

    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "ped.pre"
        write_pedigree_file(ped, path)
        ped2 = read_pedigree_file(path, n_markers=2)

    assert list(ped2["ind_id"]) == ["1", "2", "3"]
    assert list(ped2["marker1_1"]) == [1, 2, 1]
    assert list(ped2["marker2_2"]) == [1, 2, 2]
