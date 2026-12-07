"""Small helpers shared by the command line tools."""

import argparse
import logging


class _DefaultsHelpFormatter(argparse.ArgumentDefaultsHelpFormatter):
    """Show defaults in ``--help`` (skipping None and off flags), and keep the
    description's line breaks."""

    def _get_help_string(self, action):
        if action.default is None or action.default is False:
            return action.help
        return super()._get_help_string(action)

    def _fill_text(self, text, width, indent):
        return argparse.RawDescriptionHelpFormatter._fill_text(
            self, text, width, indent
        )


def cli_parser(description: str) -> argparse.ArgumentParser:
    """An argument parser showing defaults in ``--help``, with ``-v/--verbose``."""
    parser = argparse.ArgumentParser(
        description=description, formatter_class=_DefaultsHelpFormatter
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="Print progress and log messages."
    )
    return parser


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
