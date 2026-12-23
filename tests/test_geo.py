"""Offline GEO checks. The reviewed local airway fixture is optional."""

import gzip
import hashlib
import json
from contextlib import nullcontext
from pathlib import Path
from types import SimpleNamespace

import pytest

import geo


AIRWAY = Path(__file__).resolve().parents[1] / "airway"
NAME = "GSE12345_raw_counts_GRCh38.p13_NCBI.tsv.gz"
URL = "https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/GSE12nnn/" + NAME
SERIES = """^SERIES = GSE12345
!Series_geo_accession = GSE12345
!Series_status = Public on Jan 01 2020
!Series_title = Human islets
!Series_summary = Islet transcriptomes
!Series_type = Expression profiling by high throughput sequencing
!Series_sample_organism = Homo sapiens
!Series_sample_taxid = 9606
!Series_sample_id = GSM1234
!Series_sample_id = GSM1235
!Series_supplementary_file = ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSE12nnn/GSE12345/suppl/FPKM.txt.gz
"""


@pytest.fixture(autouse=True)
def offline(monkeypatch):
    monkeypatch.setattr(
        geo.requests, "get", lambda *a, **k: pytest.fail("Unexpected network access")
    )


@pytest.fixture
def cache(tmp_path):
    src = tmp_path / "cache"
    src.mkdir()
    (src / "geo.txt").write_text(SERIES, encoding="utf8")
    (src / "downloads.txt").write_text(
        f'<a href="{URL}">raw</a>\n<a href="{URL.replace("raw", "norm_FPKM")}">FPKM</a>',
        encoding="utf8",
    )
    (src / NAME).write_bytes(
        gzip.compress(b"GeneID\tGSM1234\tGSM1235\n1\t0\t1\n2\t123\t0\n")
    )
    return src


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


@pytest.mark.parametrize("raw", [False, True])
def test_inventory_and_original_counts(tmp_path, cache, raw):
    dest = tmp_path / "dest"
    result = geo.fetch("gse12345", dest, "Islet expression?", cache=cache, raw=raw)
    assert result == dest / "inventory.json"
    info = read(result)
    assert info["status"] == "needs_review" and info["title"] == "Human islets"
    assert info["question"] == "Islet expression?"
    assert info["sample_ids"] == ["GSM1234", "GSM1235"]
    assert "FPKM" in info["supplementary_files"][0]
    assert info["raw_counts"] == [URL]
    assert not {"groups", "design", "batch", "metadata"} & info.keys()
    assert not list(dest.rglob("request.json"))
    assert (dest / "sources" / NAME).exists() is raw
    if raw:
        assert info["matrix"] == {"genes": 2, "sample_ids": info["sample_ids"]}
        assert info["sources"][NAME]["url"] == URL
    for name, record in info["sources"].items():
        data = (cache / name).read_bytes()
        assert data == (dest / record["path"]).read_bytes()
        assert record["sha256"] == hashlib.sha256(data).hexdigest()


def test_refuse_untrusted_links_and_normalized_values(tmp_path, cache):
    links = [
        URL.replace("raw", "norm_counts_FPKM"),
        URL.replace("raw", "norm_counts_TPM"),
        URL.replace("ftp.ncbi.nlm.nih.gov", "example.com"),
        URL.replace(NAME, "../" + NAME),
    ]
    (cache / "downloads.txt").write_text(
        " ".join(f'<a href="{u}">' for u in links), encoding="utf8"
    )
    info = read(geo.fetch("GSE12345", tmp_path / "out", raw=True, cache=cache))
    assert info["raw_counts"] == [] and "matrix" not in info
    assert set(info["sources"]) == {"geo.txt", "downloads.txt"}


@pytest.mark.parametrize(
    "before,after",
    [
        ("GSE12345", "GSE67890"),
        ("Public on", "Private until"),
        ("Homo sapiens", "Mus musculus"),
        ("9606", "10090"),
        ("by high throughput sequencing", "by array"),
        ("Islet transcriptomes", "Virus infection"),
        ("GSM1235", "GSM1234"),
    ],
)
def test_out_of_scope_or_invalid_record(cache, tmp_path, before, after):
    (cache / "geo.txt").write_text(SERIES.replace(before, after), encoding="utf8")
    with pytest.raises(ValueError):
        geo.fetch("GSE12345", tmp_path / "out", cache=cache, raw=True)
    assert not (tmp_path / "out/sources/downloads.txt").exists()


@pytest.mark.parametrize(
    "data",
    [
        b"GeneID\tGSM1234\n1\t0.5\n",
        b"GeneID\tGSM1234\n1\t-1\n",
        b"GeneID\tGSM1234\n1\t1\n1\t2\n",
        b"GeneID\tGSM9876\n1\t2\n",
        b"GeneID\tGSM1234\tGSM1234\n1\t2\t1\n",
        b"GeneID\tGSM1234\n",
    ],
)
def test_bad_raw_matrix(tmp_path, cache, data):
    (cache / NAME).write_bytes(gzip.compress(data))
    with pytest.raises(ValueError):
        geo.fetch("GSE12345", tmp_path / "out", cache=cache, raw=True)


def test_paths_and_size_limits(tmp_path, cache):
    for acc in ("GSE12/../x", "GSM123", "GSE1?acc=GSE2", "GSE００４"):
        with pytest.raises(ValueError, match="accession"):
            geo.fetch(acc, tmp_path / "out")
    with pytest.raises(ValueError, match="new GEO directory"):
        geo.fetch("GSE12345", cache)
    with pytest.raises(ValueError, match="too large"):
        geo._save(tmp_path / "geo.txt", URL, cache, 5)
    assert not (tmp_path / "geo.txt").exists()
    assert not (tmp_path / "geo.txt.part").exists()
    with pytest.raises(ValueError, match="Untrusted"):
        list(geo._download("https://ftp.ncbi.nlm.nih.gov.example.org/file", 100))


def test_redirect_stays_on_the_exact_publication(monkeypatch):
    def redirect(url, **kwargs):
        assert url == geo.PAPER and kwargs["allow_redirects"] is False
        return nullcontext(
            SimpleNamespace(
                is_redirect=True, headers={"Location": "https://example.org"}
            )
        )

    monkeypatch.setattr(geo.requests, "get", redirect)
    with pytest.raises(ValueError, match="redirect"):
        list(geo._download(geo.PAPER, 100))


@pytest.mark.parametrize(
    "question",
    [
        "沙丁胺醇与地塞米松的联合效应？",
        "Dex vs albuterol",
        "Dex vs prednisone",
        "Dex 24h?",
        "Sex differences?",
    ],
)
def test_other_contrast_cannot_be_auto_mapped(tmp_path, cache, question):
    (cache / "geo.txt").write_text(
        SERIES.replace("GSE12345", "GSE52778"), encoding="utf8"
    )
    result = geo.fetch("GSE52778", tmp_path / "out", question, cache=cache)
    assert result.name == "inventory.json"
    assert "Dex vs Control" in read(result)["reason"]
    assert not (result.parent / "input").exists()


def test_airway_question_scope():
    assert geo._matches_airway(geo.QUESTION)
    assert geo._matches_airway(
        "地塞米松处理18h后，CRISPLD2表达变化与原文相比是否一致？"
    )
    assert not geo._matches_airway("地塞米松处理24h后，CRISPLD2有何变化？")
    assert not geo._matches_airway("Dex response in mice?")


@pytest.mark.parametrize("name", geo.PINS)
def test_pins_precede_parsing(cache, tmp_path, name):
    (cache / name).write_bytes(b"invalid")
    with pytest.raises(ValueError, match="SHA256"):
        geo._save(tmp_path / name, URL, cache, 100)


@pytest.mark.skipif(
    not (AIRWAY / "sources/airway.tar.gz").is_file(), reason="No local airway cache"
)
def test_full_airway_replay(tmp_path):
    dest = tmp_path / "airway"
    question = "Dex vs Control 下 CRISPLD2 的表达有何变化？"
    request = geo.fetch("GSE52778", dest, question, cache=AIRWAY / "sources")
    assert request == dest / "input/request.json"
    cfg = read(request)
    expected = read(AIRWAY / "input/request.json")
    for key in expected.keys() - {"question", "provenance"}:
        assert cfg[key] == expected[key]
    assert cfg["question"] == question and cfg["accession"] == "GSE52778"
    assert cfg["batch_label"] == "ERCC 标记" and cfg["sensitivity"] is True
    pub = cfg["publication"]
    assert pub["kind"] == "cuffdiff" and pub["doi"] == "10.1371/journal.pone.0099625"
    assert (
        request.parent / pub["table"]
    ).resolve() == dest / "sources/original.diff.gz"
    for name in [cfg["counts"], cfg["metadata"], pub["mapping"], "panel-counts.tsv"]:
        assert (request.parent / name).read_text(encoding="utf8") == (
            AIRWAY / "input" / name
        ).read_text(encoding="utf8")
    info = read(dest / "inventory.json")
    assert len(info["sample_ids"]) == 16 and info["status"] == "prepared"
    for name, sha in geo.PINS.items():
        assert info["sources"][name]["sha256"] == sha
    # Corrupt only our disposable copy. No new request may survive a sample mismatch.
    ena = dest / "sources/ena.tsv"
    ena.write_bytes(ena.read_bytes().replace(b"N61311_Dex", b"N61311_wrong"))
    with pytest.raises(ValueError, match="ENA sample identity"):
        geo.fetch("GSE52778", tmp_path / "mismatch", cache=dest / "sources")
    assert not (tmp_path / "mismatch/input/request.json").exists()
