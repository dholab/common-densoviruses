"""Frozen scientific identity for experiment 32783 core-nt production."""

from __future__ import annotations

from copy import deepcopy
import hashlib
import json


_METHOD = {
    "schema": "kraken-method-v1",
    "database_id": "core-nt-20251015",
    "container_sha256": "577463de2bd1dc1567f99939ccf4687a337c05c838d37c8eec47fccf81648939",
    "database_lock_sha256": "04d07434741c06bece5666f149a61995e8efb5ef98f5891bb0e4e0fe023f3654",
    "kraken_version": "Kraken version 2.1.5",
    "bracken_package": "3.1--h9948957_0",
    "bracken_version": "Bracken v3.0.1",
    "kraken": {"confidence": 0.2, "minimum_hit_groups": 2},
    "bracken": {"read_length": 75, "rank": "S", "threshold": 1},
}


def production_method() -> dict[str, object]:
    """Return a defensive copy of the frozen production descriptor."""
    return deepcopy(_METHOD)


def method_id(method: dict[str, object]) -> str:
    """Hash a method descriptor using the worker's canonical JSON encoding."""
    encoded = json.dumps(method, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(encoded).hexdigest()


def production_method_id() -> str:
    """Return the immutable experiment 32783 production method identity."""
    return method_id(_METHOD)
