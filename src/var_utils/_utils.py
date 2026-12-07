"""Small helpers shared by the command line tools."""

import logging


def setup_logging(verbose: bool = False) -> None:
    """Configure root logging: INFO messages when verbose, warnings otherwise."""
    logging.basicConfig(
        level=logging.INFO if verbose else logging.WARNING,
        format="%(asctime)s - %(levelname)s - %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
        force=True,
    )


def read_rsids(path: str) -> list[str]:
    """Read one rsID per line, dropping blank lines and duplicates (order kept)."""
    with open(path) as f:
        return list(dict.fromkeys(line.strip() for line in f if line.strip()))
