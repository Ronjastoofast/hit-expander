"""Tests for ecbd_hit_expander.descriptors."""

from __future__ import annotations

import math

import pytest

from ecbd_hit_expander.descriptors import (
    DESCRIPTOR_KEYS,
    compute_descriptors,
    empty_descriptors,
)


def test_descriptor_keys_match_spec():
    assert DESCRIPTOR_KEYS == (
        "MolWt",
        "LogP",
        "NumHDonors",
        "NumHAcceptors",
        "TPSA",
        "NumRotatableBonds",
    )


def test_empty_descriptors_has_all_keys_with_none_values():
    d = empty_descriptors()
    assert set(d.keys()) == set(DESCRIPTOR_KEYS)
    assert all(v is None for v in d.values())


def test_invalid_smiles_returns_none():
    assert compute_descriptors(None) is None
    assert compute_descriptors("") is None
    assert compute_descriptors("not a smiles xyz") is None


def test_caffeine_descriptors_in_expected_range():
    """Caffeine: MW ~194, logP ~ -0.07 (Crippen), HBD=0, HBA=3 (RDKit Lipinski)."""
    d = compute_descriptors("Cn1cnc2c1c(=O)n(C)c(=O)n2C")
    assert d is not None
    assert set(d.keys()) == set(DESCRIPTOR_KEYS)
    assert d["MolWt"] == pytest.approx(194.19, abs=0.5)
    assert -1.5 < d["LogP"] < 1.5
    assert d["NumHDonors"] == 0
    # RDKit's Lipinski.NumHAcceptors counts N + O excluding amides; for caffeine
    # this comes out to 3.
    assert d["NumHAcceptors"] == 3
    assert d["TPSA"] == pytest.approx(58.4, abs=2.0)
    assert d["NumRotatableBonds"] == 0


def test_ibuprofen_descriptors_in_expected_range():
    """Ibuprofen: MW ~206, logP ~3.5, HBD=1, HBA=1, RotB=4."""
    d = compute_descriptors("CC(C)Cc1ccc(cc1)C(C)C(=O)O")
    assert d is not None
    assert d["MolWt"] == pytest.approx(206.28, abs=0.5)
    assert 2.5 < d["LogP"] < 4.5
    assert d["NumHDonors"] == 1
    assert d["NumHAcceptors"] == 1
    assert d["NumRotatableBonds"] == 4


def test_descriptor_values_are_finite_numbers():
    d = compute_descriptors("CCO")  # ethanol
    assert d is not None
    for k, v in d.items():
        assert v is not None, f"{k} is None"
        assert math.isfinite(float(v)), f"{k}={v} not finite"
