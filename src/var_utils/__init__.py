"""A collection of small command line tools for handling genetic variants."""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("variant-utils")
except PackageNotFoundError:  # pragma: no cover - running from a source checkout
    __version__ = "unknown"
