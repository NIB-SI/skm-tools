"""Tests for skm_tools.utils"""

import gzip
import io
from email.message import Message
from unittest.mock import patch

import pytest

import hashlib
import json

from skm_tools.utils import (as_list, download, download_if_missing, merge_values, read_provenance,
                             write_provenance)


@pytest.mark.parametrize("x, expected", [
    ("ath", ["ath"]), (("ath", "stu"), ["ath", "stu"]), ({"ath"}, ["ath"]), (range(2), [0, 1]),
    (3, [3]), (None, None), ([], []),
])
def test_as_list(x, expected):
    assert as_list(x) == expected


@pytest.mark.parametrize("attribute, values, expected", [
    ("interaction", ["positive-influence", "positive-influence"], ("positive-influence", False)),
    ("interaction", ["positive-influence", "negative-influence"], ("unknown-influence", True)),
    ("directed", [False, True], (True, True)),
    ("rank", [3, None, 1], (1, True)),
    ("reaction_type", ["binding", "catalysis"], ("binding", True)),
    ("reaction_type", [None, "catalysis"], ("catalysis", False)),
    ("forms", [["a"], ["a"]], (["a"], False)),
    ("forms", [None, None], (None, False)),
])
def test_merge_values(attribute, values, expected):
    assert merge_values(attribute, values) == expected


class _Response(io.BytesIO):
    def __init__(self, data, content_type, filename=None):
        super().__init__(data)
        self.headers = Message()
        self.headers["Content-Type"] = content_type
        if filename:
            self.headers["Content-Disposition"] = f'attachment; filename="{filename}"'
            self.headers["Last-Modified"] = "Thu, 24 Dec 2026 21:20:41 GMT"

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()


TEXT = b"a\tb\n1\t2\n"


@pytest.mark.parametrize("content_type, data, name", [
    ("application/gzip", gzip.compress(TEXT), "f.tsv.gz"),
    ("application/gzip", gzip.compress(TEXT), "f.tsv"),
    ("text/tab-separated-values", TEXT, "f.tsv"),
    ("text/tab-separated-values", TEXT, "f.tsv.gz"),
])
def test_download_compresses_as_named(tmp_path, content_type, data, name):
    with patch("skm_tools.utils.urlopen", return_value=_Response(data, content_type)):
        path = download("https://example.org/f", tmp_path / "sub" / name)
    content = path.read_bytes()
    assert (gzip.decompress(content) if name.endswith(".gz") else content) == TEXT
    assert sorted(p.name for p in path.parent.iterdir()) == [name, name + ".json"]


def test_interrupted_download_leaves_no_file(tmp_path):
    class Broken(_Response):
        def read(self, *args):
            raise ConnectionError("interrupted")

    with patch("skm_tools.utils.urlopen", return_value=Broken(TEXT, "text/plain")):
        with pytest.raises(ConnectionError):
            download("https://example.org/f", tmp_path / "f.tsv")
    assert list(tmp_path.iterdir()) == []


def test_download_writes_provenance(tmp_path):
    name = "pss-2026-12-24-public-interaction-network-edges.tsv"
    with patch("skm_tools.utils.urlopen", return_value=_Response(TEXT, "text/plain", name)):
        path = download("https://example.org/f", tmp_path / "f.tsv", reactions=["rx1"])
    record = read_provenance(path)
    assert record["origin"] == record["url"] == "https://example.org/f"
    assert record["sha256"] == hashlib.sha256(TEXT).hexdigest()
    assert record["server_file_name"] == name
    assert record["server_last_modified"] == "Thu, 24 Dec 2026 21:20:41 GMT"
    assert record["reactions"] == ["rx1"]
    assert record["file"] == "f.tsv" and "date" in record and "skm_tools" in record


def test_download_without_provenance(tmp_path):
    with patch("skm_tools.utils.urlopen", return_value=_Response(TEXT, "text/plain")):
        path = download("https://example.org/f", tmp_path / "f.tsv", provenance=False)
    assert read_provenance(path) is None
    assert [p.name for p in tmp_path.iterdir()] == ["f.tsv"]


def test_download_provenance_without_server_headers(tmp_path):
    with patch("skm_tools.utils.urlopen", return_value=_Response(TEXT, "text/plain")):
        record = read_provenance(download("https://example.org/f", tmp_path / "f.tsv"))
    assert "server_file_name" not in record and "server_last_modified" not in record


def test_write_provenance_leaves_out_none(tmp_path):
    path = tmp_path / "model.xlsx"
    path.write_bytes(b"x")
    record = write_provenance(path, "pss-export 0.5.0", note=None, species="ath")
    assert "note" not in record and record["species"] == "ath"
    assert json.loads((tmp_path / "model.xlsx.json").read_text()) == record


def test_download_if_missing_warns_for_another_url(tmp_path, caplog):
    path = tmp_path / "f.tsv"
    path.write_bytes(TEXT)
    write_provenance(path, "https://skm.nib.si/f", url="https://skm.nib.si/f")
    with patch("skm_tools.utils.download") as dl:
        download_if_missing(path, "http://localhost:5000/f")
        download_if_missing(path, "https://skm.nib.si/f")
    dl.assert_not_called()
    assert [r.levelname for r in caplog.records] == ["WARNING"]
    assert "http://localhost:5000/f" in caplog.text


def test_find_nodes():
    import networkx as nx
    from skm_tools.utils import find_nodes
    g = nx.Graph()
    g.add_node("a", node_type="PlantCoding", all_pathways=["ABA", "JA"])
    g.add_node("b", node_type="Metabolite", all_pathways=None)
    g.add_node("c", node_type="PlantCoding", all_pathways="JA")
    assert find_nodes(g, all_pathways="JA") == ["a", "c"]
    assert find_nodes(g, all_pathways="JA", node_type="Metabolite") == []
    assert find_nodes(g, node_type=["Metabolite", "PlantCoding"]) == ["a", "b", "c"]
    assert find_nodes(g, missing_attribute="x") == []


def test_read_provenance_of_pss_export_folder(tmp_path):
    import json
    from skm_tools.utils import read_provenance, write_provenance
    (tmp_path / "model.xlsx").write_text("x")
    (tmp_path / "model-with-model-fixes.xlsx").write_text("x")
    (tmp_path / "other.tsv").write_text("x")
    (tmp_path / "provenance.json").write_text(json.dumps({"format": "plain", "files": [{"file": "model.xlsx"}]}))
    (tmp_path / "provenance-with-model-fixes.json").write_text(
        json.dumps({"format": "fixed", "files": [{"file": "model-with-model-fixes.xlsx"}]}))
    assert read_provenance(tmp_path / "model.xlsx")["format"] == "plain"
    assert read_provenance(tmp_path / "model-with-model-fixes.xlsx")["format"] == "fixed"
    assert read_provenance(tmp_path / "other.tsv") is None            # not listed
    write_provenance(tmp_path / "model.xlsx", "elsewhere")               # the file's own record wins
    assert read_provenance(tmp_path / "model.xlsx")["origin"] == "elsewhere"


def test_read_provenance_of_pss_export_folder_common_keys(tmp_path):
    import json
    from skm_tools.utils import read_provenance
    (tmp_path / "edges.tsv").write_text("x")
    (tmp_path / "provenance.json").write_text(json.dumps({
        "pss_export_version": "0.5.0", "database": "bolt://localhost:7687", "exported": "2026-12-29T10:00:00",
        "note": "dev DB", "files": [{"file": "nodes.tsv", "sha256": "n"}, {"file": "edges.tsv", "sha256": "e"}]}))
    record = read_provenance(tmp_path / "edges.tsv")
    assert {k: record[k] for k in ("file", "origin", "date", "sha256", "note")} == {
        "file": "edges.tsv", "origin": "pss-export 0.5.0, bolt://localhost:7687", "date": "2026-12-29T10:00:00",
        "sha256": "e", "note": "dev DB"}
    assert record["pss_export_version"] == "0.5.0" and len(record["files"]) == 2
