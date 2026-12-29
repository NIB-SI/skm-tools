from urllib.parse import parse_qsl, urlsplit

import pytest

from skm_tools.skm_download_urls import PSS_EXPLORER_MAX_IDS, pss_explorer_url


def test_pss_explorer_url_reactions():
    url = pss_explorer_url(["rx00474", "rx00475"], base_url="http://localhost:5000/")
    parts = urlsplit(url)
    assert parts.netloc == "localhost:5000" and parts.path == "/biomine/"
    assert parse_qsl(parts.query) == [("force_neighbourhood", "true"), ("reaction_id", "rx00474"),
                                      ("reaction_id", "rx00475")]


def test_pss_explorer_url_clusters_nodes_and_flags():
    url = pss_explorer_url(clusters="fc00313", nodes="AREB/ABF", neighbourhood=False, directed=True)
    assert parse_qsl(urlsplit(url).query) == [("directed_search", "true"), ("functional_cluster_id", "fc00313"),
                                              ("node", "AREB/ABF")]


def test_pss_explorer_url_limits():
    pss_explorer_url([f"rx{i}" for i in range(PSS_EXPLORER_MAX_IDS)])
    with pytest.raises(ValueError, match="at most 20"):
        pss_explorer_url([f"rx{i}" for i in range(PSS_EXPLORER_MAX_IDS)], clusters="fc1")
    with pytest.raises(ValueError):
        pss_explorer_url()
