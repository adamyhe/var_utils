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
import threading

import requests
import tqdm
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from var_utils._utils import read_rsids, setup_logging

logger = logging.getLogger(__name__)

ENSEMBL_SERVER = "https://rest.ensembl.org"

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
    tuple[dict, list]
        Mapping of each input rsID to its LD variants (the lead itself is not
        listed), and the sorted, deduplicated union of all LD variants, plus
        the input (lead) variants themselves if ``include_lead``.
    """

    def call(var):
        return rest_api_call(var, pop, threshold, metric, wsize)

    progress = {"total": len(in_var), "disable": not verbose, "desc": "Calculating LD"}
    if nthreads > 1:
        with concurrent.futures.ThreadPoolExecutor(max_workers=nthreads) as executor:
            ld_vars = list(tqdm.tqdm(executor.map(call, in_var), **progress))
    else:
        ld_vars = [call(var) for var in tqdm.tqdm(in_var, **progress)]

    results = dict(zip(in_var, ld_vars, strict=True))
    all_vars = set(itertools.chain.from_iterable(ld_vars))
    if include_lead:
        all_vars.update(in_var)
    flatten_dedup_results = sorted(all_vars)
    return results, flatten_dedup_results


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
        "-m", "--metric", type=str, default="d_prime", help="Metric for LD"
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
        "-v", "--verbose", action="store_true", help="print progress bar"
    )
    args = parser.parse_args(argv)
    setup_logging(args.verbose)

    in_var = read_rsids(args.input)
    logger.info(f"Read {len(in_var)} unique rsIDs from {args.input}.")
    logger.info(
        f"Filtering for variants in LD ({args.metric} > {args.threshold}, "
        f"distance < {args.wsize}, population={args.pop})."
    )

    results_hash, results_list = caller(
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


if __name__ == "__main__":
    main()
