"""Package introspection must obey Python's missing-attribute protocol."""

from importlib import import_module

import pytest
import stereomolgraph


def test_unknown_attributes_are_absent_during_framework_introspection():
    assert not hasattr(stereomolgraph, "torch")
    with pytest.raises(AttributeError, match="has no attribute"):
        getattr(stereomolgraph, "_nonexistent_framework_attribute")


def test_lazy_import_returns_the_requested_module():
    assert stereomolgraph.__getattr__("coords") is import_module(
        "stereomolgraph.coords"
    )


def test_package_version_remains_available():
    assert isinstance(stereomolgraph.__version__, str)
