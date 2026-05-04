"""Tests for ecbd_hit_expander.standardise."""

from __future__ import annotations

import pytest

from ecbd_hit_expander.standardise import parse_smiles, to_canonical_smiles


# ---- parse_smiles -----------------------------------------------------------


def test_parse_smiles_valid_returns_mol():
    mol = parse_smiles("CCO")
    assert mol is not None
    assert mol.GetNumAtoms() == 3


@pytest.mark.parametrize("bad", [None, "", "   ", "not a smiles", "C1CC"])  # last is unbalanced ring
def test_parse_smiles_invalid_returns_none(bad):
    assert parse_smiles(bad) is None


def test_parse_smiles_non_string_returns_none():
    assert parse_smiles(42) is None
    assert parse_smiles(3.14) is None


# ---- to_canonical_smiles ----------------------------------------------------


def test_canonical_smiles_round_trips():
    """Canonical SMILES of a canonical SMILES is itself."""
    canonical = to_canonical_smiles("c1ccccc1")  # benzene
    assert canonical is not None
    assert to_canonical_smiles(canonical) == canonical


def test_canonical_smiles_normalises_equivalent_inputs():
    a = to_canonical_smiles("OCC")  # ethanol, written as OCC
    b = to_canonical_smiles("CCO")  # ethanol, written as CCO
    assert a is not None
    assert a == b


def test_canonical_smiles_invalid_returns_none():
    assert to_canonical_smiles("not a real smiles xyz") is None
    assert to_canonical_smiles(None) is None
    assert to_canonical_smiles("") is None


def test_canonical_smiles_strips_whitespace():
    assert to_canonical_smiles("  CCO  ") == to_canonical_smiles("CCO")
