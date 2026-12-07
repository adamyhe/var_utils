import json

import pytest
import requests

from var_utils import ld_fetch

FAKE_LD = {"rs1": ["rs10", "rs11"], "rs2": ["rs11", "rs20"], "rs3": []}
FAKE_POPULATIONS = [
    {"name": "1000GENOMES:phase_3:CEU"},
    {"name": "1000GENOMES:phase_3:YRI"},
    {"name": "GGVP:GWF"},
]


class FakeResponse:
    def __init__(self, status_code, body):
        self.status_code = status_code
        self.body = body
        self.text = "error"

    def raise_for_status(self):
        if self.status_code != 200:
            raise requests.HTTPError(f"{self.status_code}")

    def json(self):
        return self.body


def fake_ld_response(var, pop):
    if pop not in ("CEU", "YRI"):
        msg = f"Could not fetch population object for population name: {pop}"
        return FakeResponse(400, {"error": msg})
    if var == "rs_500":
        return FakeResponse(500, None)
    if var not in FAKE_LD:
        msg = f"Could not fetch variation object for id: {var}."
        return FakeResponse(400, {"error": msg})
    return FakeResponse(
        200, [{"variation1": var, "variation2": v} for v in FAKE_LD[var]]
    )


@pytest.fixture
def fake_api(monkeypatch):
    """Records LD request URLs (population lookups are answered, not recorded)."""
    calls = []

    class FakeSession:
        def get(self, url, headers=None, timeout=None):
            if "/info/variation/populations/" in url:
                return FakeResponse(200, FAKE_POPULATIONS)
            calls.append(url)
            var, pop = url.split("/ld/human/")[1].split("?")[0].split("/")
            return fake_ld_response(var, pop.removeprefix("1000GENOMES:phase_3:"))

    monkeypatch.setattr(ld_fetch, "_session", FakeSession)
    return calls


def test_rest_api_call_builds_url(fake_api):
    assert ld_fetch.rest_api_call("rs1", pop="YRI", threshold=0.5, metric="r2") == [
        "rs10",
        "rs11",
    ]
    assert fake_api == [
        "https://rest.ensembl.org/ld/human/rs1/1000GENOMES:phase_3:YRI"
        "?r2=0.5;window_size=200"
    ]


def test_unknown_variant_is_skipped(fake_api, caplog):
    assert ld_fetch.rest_api_call("rs_unknown") == []
    assert "Skipping rs_unknown: Could not fetch variation object" in caplog.text


def test_server_error_raises(fake_api):
    with pytest.raises(requests.HTTPError):
        ld_fetch.rest_api_call("rs_500")


def test_unknown_population_raises(fake_api):
    with pytest.raises(ValueError, match="population"):
        ld_fetch.rest_api_call("rs1", pop="XYZ")


def test_check_population(fake_api):
    assert ld_fetch.ld_populations() == ["CEU", "YRI"]
    ld_fetch.check_population("CEU")
    with pytest.raises(ValueError, match="Unknown population 'XYZ'.*CEU, YRI"):
        ld_fetch.check_population("XYZ")


def test_session_retries_rate_limits():
    retry = ld_fetch._session().get_adapter("https://rest.ensembl.org").max_retries
    assert 429 in retry.status_forcelist
    assert retry.respect_retry_after_header


@pytest.mark.parametrize("nthreads", [1, 4])
def test_caller(fake_api, nthreads):
    hash_, flat, failed = ld_fetch.caller(["rs1", "rs2", "rs3"], nthreads=nthreads)
    assert hash_ == FAKE_LD
    assert failed == []
    # leads are included, even rs3 which has no LD partners
    assert flat == ["rs1", "rs10", "rs11", "rs2", "rs20", "rs3"]


@pytest.mark.parametrize("nthreads", [1, 4])
def test_caller_keeps_results_when_requests_fail(fake_api, nthreads):
    hash_, flat, failed = ld_fetch.caller(["rs1", "rs_500", "rs2"], nthreads=nthreads)
    assert failed == ["rs_500"]
    assert hash_ == {"rs1": FAKE_LD["rs1"], "rs2": FAKE_LD["rs2"]}
    assert flat == ["rs1", "rs10", "rs11", "rs2", "rs20"]


def test_caller_exclude_lead(fake_api):
    hash_, flat, _ = ld_fetch.caller(["rs1", "rs2", "rs3"], include_lead=False)
    assert hash_ == FAKE_LD
    assert flat == ["rs10", "rs11", "rs20"]


def test_cli(fake_api, tmp_path):
    inp, out, hap = tmp_path / "in.txt", tmp_path / "out.txt", tmp_path / "hap.json"
    inp.write_text("rs1\nrs2\n\nrs1\nrs_unknown\n")
    ld_fetch.main(["-i", str(inp), "-o", str(out), "-a", str(hap)])
    assert out.read_text().splitlines() == [
        "rs1",
        "rs10",
        "rs11",
        "rs2",
        "rs20",
        "rs_unknown",
    ]
    hap_json = json.loads(hap.read_text())
    assert hap_json["rs1"] == FAKE_LD["rs1"] and hap_json["rs2"] == FAKE_LD["rs2"]
    assert json.loads(hap.read_text())["rs_unknown"] == []
    assert len(fake_api) == 3  # duplicates and blank lines skipped


def test_cli_exclude_lead(fake_api, tmp_path):
    inp, out = tmp_path / "in.txt", tmp_path / "out.txt"
    inp.write_text("rs1\nrs2\n")
    ld_fetch.main(["-i", str(inp), "-o", str(out), "--exclude_lead"])
    assert out.read_text().splitlines() == ["rs10", "rs11", "rs20"]


def test_cli_failed_requests(fake_api, tmp_path):
    inp, out = tmp_path / "in.txt", tmp_path / "out.txt"
    inp.write_text("rs1\nrs_500\n")
    with pytest.raises(SystemExit) as exc:
        ld_fetch.main(["-i", str(inp), "-o", str(out)])
    assert exc.value.code == 1
    # results fetched before/after the failure are still written
    assert out.read_text().splitlines() == ["rs1", "rs10", "rs11"]
    assert (tmp_path / "out.txt.failed.txt").read_text().splitlines() == ["rs_500"]


def test_cli_failed_path(fake_api, tmp_path):
    inp, out, failed = tmp_path / "in.txt", tmp_path / "out.txt", tmp_path / "f.txt"
    inp.write_text("rs_500\n")
    with pytest.raises(SystemExit):
        ld_fetch.main(["-i", str(inp), "-o", str(out), "--failed", str(failed)])
    assert failed.read_text().splitlines() == ["rs_500"]


def test_cli_unknown_population(fake_api, tmp_path):
    inp, out = tmp_path / "in.txt", tmp_path / "out.txt"
    inp.write_text("rs1\n")
    with pytest.raises(ValueError, match="Unknown population"):
        ld_fetch.main(["-i", str(inp), "-o", str(out), "--pop", "XYZ"])
    assert fake_api == []  # failed before any LD request
    assert not out.exists()


def test_cli_rejects_unknown_metric(tmp_path):
    with pytest.raises(SystemExit):
        ld_fetch.main(["-i", "x", "-o", "y", "--metric", "dprime"])
