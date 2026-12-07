import json

import pytest
import requests

from var_utils import ld_fetch

FAKE_LD = {"rs1": ["rs10", "rs11"], "rs2": ["rs11", "rs20"], "rs3": []}


class FakeResponse:
    def __init__(self, var):
        self.var = var
        self.status_code = 500 if var == "rs_500" else 200 if var in FAKE_LD else 400
        self.text = "error"

    def raise_for_status(self):
        if self.status_code != 200:
            raise requests.HTTPError(f"{self.status_code} for {self.var}")

    def json(self):
        if self.status_code == 400:
            return {"error": f"Could not fetch variation object for id: {self.var}."}
        return [{"variation1": self.var, "variation2": v} for v in FAKE_LD[self.var]]


@pytest.fixture
def fake_api(monkeypatch):
    calls = []

    class FakeSession:
        def get(self, url, headers=None, timeout=None):
            calls.append(url)
            return FakeResponse(url.split("/ld/human/")[1].split("/")[0])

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


def test_session_retries_rate_limits():
    retry = ld_fetch._session().get_adapter("https://rest.ensembl.org").max_retries
    assert 429 in retry.status_forcelist
    assert retry.respect_retry_after_header


@pytest.mark.parametrize("nthreads", [1, 4])
def test_caller(fake_api, nthreads):
    hash_, flat = ld_fetch.caller(["rs1", "rs2", "rs3"], nthreads=nthreads)
    assert hash_ == FAKE_LD
    # leads are included, even rs3 which has no LD partners
    assert flat == ["rs1", "rs10", "rs11", "rs2", "rs20", "rs3"]


def test_caller_exclude_lead(fake_api):
    hash_, flat = ld_fetch.caller(["rs1", "rs2", "rs3"], include_lead=False)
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
