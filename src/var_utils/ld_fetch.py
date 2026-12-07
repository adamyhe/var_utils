# ld_fetch.py
# Author: Adam Youlin He <adamyhe@gmail.com>

"""
A short script that uses the Ensembl REST API to fetch variants in LD with a provided
list of variants.
"""

import argparse
import concurrent.futures
import itertools
import json
import logging
import sys
import threading

import requests
import tqdm
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from var_utils._utils import read_rsids, setup_logging

logger = logging.getLogger(__name__)

ENSEMBL_SERVER = "https://rest.ensembl.org"
POPULATION_PREFIX = "1000GENOMES:phase_3:"
METRICS = ("d_prime", "r2")

_local = threading.local()


def _session() -> requests.Session:
    """A per-thread session that reuses connections and retries transient errors.

    Ensembl allows ~15 requests/second and answers 429 (honoring Retry-After)
    when that is exceeded; 5xx errors are also retried with backoff.
    """
    if not hasattr(_local, "session"):
        retry = Retry(
            total=8,
            backoff_factor=1,
            status_forcelist=[429, 500, 502, 503, 504],
            allowed_methods=["GET"],
            respect_retry_after_header=True,
            raise_on_status=False,  # return the last response; raised below
        )
        session = requests.Session()
        session.mount("https://", HTTPAdapter(max_retries=retry))
        _local.session = session
    return _local.session


def ld_populations(timeout=60) -> list[str]:
    """1000 Genomes phase 3 populations Ensembl can compute LD in (e.g. CEU)."""
    r = _session().get(
        ENSEMBL_SERVER + "/info/variation/populations/homo_sapiens?filter=LD",
        headers={"Content-Type": "application/json"},
        timeout=timeout,
    )
    r.raise_for_status()
    names = (d["name"] for d in r.json())
    return sorted(
        n.removeprefix(POPULATION_PREFIX)
        for n in names
        if n.startswith(POPULATION_PREFIX)
    )


def check_population(pop: str) -> None:
    """Raise ``ValueError`` if Ensembl has no 1000 Genomes LD data for ``pop``."""
    valid = ld_populations()
    if pop not in valid:
        raise ValueError(
            f"Unknown population {pop!r}; Ensembl has LD for: {', '.join(valid)}"
        )


def rest_api_call(
    var, pop="CEU", threshold=0.8, metric="d_prime", wsize=200, timeout=60
):
    """
    Query the Ensembl REST API for variants in LD with ``var``.

    Parameters
    ----------
    var : str
        rsID to calculate LD on
    pop : str, optional
        1000 Genomes phase 3 population to calculate LD in, by default "CEU"
    threshold : float, optional
        Threshold for LD, by default 0.8
    metric : str, optional
        Metric for LD ("d_prime" or "r2"), by default "d_prime"
    wsize : int, optional
        Window size for LD (kb), by default 200
    timeout : float, optional
        Request timeout in seconds, by default 60

    Returns
    -------
    list
        List of variant IDs in LD with ``var``

    Variants Ensembl doesn't know (HTTP 400) are logged and give an empty
    list, so one bad rsID doesn't abort a whole run.

    Raises
    ------
    requests.HTTPError
        If the API returns any other error status (after retries).
    ValueError
        If Ensembl doesn't know the population.
    """
    ext = (
        f"/ld/human/{var}/1000GENOMES:phase_3:{pop}"
        f"?{metric}={threshold};window_size={wsize}"
    )
    r = _session().get(
        ENSEMBL_SERVER + ext,
        headers={"Content-Type": "application/json"},
        timeout=timeout,
    )
    if r.status_code == 400:
        try:
            msg = r.json().get("error", r.text)
        except ValueError:
            msg = r.text
        if "population" in msg:  # bad --pop: every request would fail
            raise ValueError(msg)
        logger.warning(f"Skipping {var}: {msg}")
        return []
    r.raise_for_status()
    return [d["variation2"] for d in r.json()]


def caller(
    in_var,
    pop="CEU",
    threshold=0.8,
    metric="d_prime",
    wsize=200,
    nthreads=8,
    verbose=False,
    include_lead=True,
):
    """
    Run ``rest_api_call`` over a list of variants, optionally multithreaded.

    Returns
    -------
    tuple[dict, list, list]
        Mapping of each input rsID to its LD variants (the lead itself is not
        listed); the sorted, deduplicated union of all LD variants, plus the
        input (lead) variants themselves if ``include_lead``; and the input
        rsIDs whose request failed (after retries). Failed rsIDs are left out
        of the mapping and the union, so a run that hits errors still returns
        everything that was fetched.
    """

    def call(var):
        try:
            return rest_api_call(var, pop, threshold, metric, wsize)
        except requests.RequestException as e:
            logger.error(f"Failed to fetch LD for {var}: {e}")
            return None

    progress = {"total": len(in_var), "disable": not verbose, "desc": "Calculating LD"}
    if nthreads > 1:
        with concurrent.futures.ThreadPoolExecutor(max_workers=nthreads) as executor:
            ld_vars = list(tqdm.tqdm(executor.map(call, in_var), **progress))
    else:
        ld_vars = [call(var) for var in tqdm.tqdm(in_var, **progress)]

    failed = [v for v, ld in zip(in_var, ld_vars, strict=True) if ld is None]
    results = {v: ld for v, ld in zip(in_var, ld_vars, strict=True) if ld is not None}
    all_vars = set(itertools.chain.from_iterable(results.values()))
    if include_lead:
        all_vars.update(results)
    flatten_dedup_results = sorted(all_vars)
    return results, flatten_dedup_results, failed


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument(
        "-i",
        "--input",
        type=str,
        required=True,
        help="Text file with rsIDs to calculate LD on",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=str,
        required=True,
        help="Output file to save LD variants",
    )
    parser.add_argument(
        "-a",
        "--haplotype",
        type=str,
        default=None,
        help="Output file to save haplotypes to "
        "(json with lead variant as key and list of LD variants as value)",
    )
    parser.add_argument(
        "-p", "--pop", type=str, default="CEU", help="Population to calculate LD"
    )
    parser.add_argument(
        "-t", "--threshold", type=float, default=0.8, help="Threshold for LD"
    )
    parser.add_argument(
        "-m", "--metric", choices=METRICS, default="d_prime", help="Metric for LD"
    )
    parser.add_argument(
        "-w", "--wsize", type=int, default=200, help="Window size for LD (kb)"
    )
    parser.add_argument(
        "-n", "--nthreads", type=int, default=1, help="Number of threads"
    )
    parser.add_argument(
        "-x",
        "--exclude_lead",
        action="store_true",
        help="Leave the input (lead) rsIDs out of --output unless they are in LD "
        "with another input rsID (the behavior before v0.3.0).",
    )
    parser.add_argument(
        "-f",
        "--failed",
        type=str,
        default=None,
        help="Where to list input rsIDs whose request failed after retries "
        "(default: <output>.failed.txt, written only if any failed). Rerun "
        "with this file as --input to fetch them.",
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="print progress bar"
    )
    args = parser.parse_args(argv)
    setup_logging(args.verbose)

    check_population(args.pop)
    in_var = read_rsids(args.input)
    logger.info(f"Read {len(in_var)} unique rsIDs from {args.input}.")
    logger.info(
        f"Filtering for variants in LD ({args.metric} > {args.threshold}, "
        f"distance < {args.wsize}, population={args.pop})."
    )

    results_hash, results_list, failed = caller(
        in_var,
        args.pop,
        args.threshold,
        args.metric,
        args.wsize,
        args.nthreads,
        args.verbose,
        include_lead=not args.exclude_lead,
    )

    with open(args.output, "w") as f:
        for var in results_list:
            f.write(var + "\n")

    if args.haplotype:
        with open(args.haplotype, "w") as f:
            json.dump(results_hash, f, indent=4)

    logger.info(f"Saved {len(results_list)} unique rsIDs to {args.output}.")

    failed_path = args.failed or f"{args.output}.failed.txt"
    if failed:
        with open(failed_path, "w") as f:
            f.writelines(var + "\n" for var in failed)
        logger.error(
            f"{len(failed)} of {len(in_var)} rsIDs failed and are missing from the "
            f"output; they are listed in {failed_path}. Rerun with "
            f"--input {failed_path} to fetch them."
        )
        sys.exit(1)


if __name__ == "__main__":
    main()
