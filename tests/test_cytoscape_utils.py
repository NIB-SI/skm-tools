"""Cytoscape helpers, with py4cytoscape mocked: no running Cytoscape needed."""

import logging
from unittest.mock import MagicMock, patch

import networkx as nx
import pandas as pd
import pytest

pytest.importorskip("py4cytoscape")

from skm_tools import cytoscape_utils as cu


NODE_TABLE = pd.DataFrame({"name": ["A", "B", "C", "EIN3(like)", "X (1) Y"]}, index=[1, 2, 3, 4, 5])
EDGE_TABLE = pd.DataFrame(
    {"name": [
        "A (positive-influence) B",
        "A (negative-influence) B",
        "B (interacts with) C",
        "EIN3(like) (unknown-influence) X (1) Y",
        "C (positive-influence) A",
    ]},
    index=[11, 12, 13, 14, 15],
)


def _get_table_columns(table="node", columns=None, network=None):
    return NODE_TABLE if table == "node" else EDGE_TABLE


@pytest.fixture
def p4c():
    with patch.object(cu, "p4c") as mock:
        mock.tables.get_table_columns.side_effect = _get_table_columns
        mock.styles.get_current_style.return_value = "SKM"
        yield mock


def test_match_edge_names_any_interaction_and_parallel_edges():
    names = EDGE_TABLE["name"].to_dict()
    assert cu._match_edge_names(names, [("A", "B")]) == {11: ("A", "B"), 12: ("A", "B")}
    assert cu._match_edge_names(names, [("B", "C", "rx1")]) == {13: ("B", "C")}
    assert cu._match_edge_names(names, [("B", "A")]) == {}


def test_match_edge_names_with_brackets_in_node_names():
    names = EDGE_TABLE["name"].to_dict()
    assert cu._match_edge_names(names, [("EIN3(like)", "X (1) Y")]) == {14: ("EIN3(like)", "X (1) Y")}


def test_highlight_edges_uses_suids_and_skips(p4c):
    edges = cu.highlight_edges([("A", "B"), ("B", "C"), ("C", "A"), ("B", "A")], "#FF0000",
                               skip_edges=[("C", "A")], network=7)
    assert edges == [("A", "B"), ("B", "C")]  # found, not skipped
    suids = p4c.style_bypasses.set_edge_color_bypass.call_args.args[0]
    assert sorted(suids) == [11, 12, 13]


def test_highlight_edges_undirected(p4c):
    assert cu.highlight_edges([("B", "A")], "#FF0000") == []
    assert cu.highlight_edges([("B", "A")], "#FF0000", directed=False) == [("A", "B")]


def test_highlight_path_returns_highlighted_nodes_and_edges(p4c):
    nodes, edges = cu.highlight_path(["A", "B", "C", "nope"], "#00FF00", skip_nodes=["A"])
    assert nodes == ["B", "C"]
    assert edges == [("A", "B"), ("B", "C")]
    assert p4c.style_bypasses.set_node_color_bypass.call_args.args[0] == [2, 3]


def test_highlight_path_reversed_step(p4c):
    # a path from get_paths(..., directed=False): A - C uses the edge C -> A
    _, edges = cu.highlight_path(["A", "C"], "#00FF00", directed=False)
    assert edges == [("C", "A")]


def test_highlight_path_skip_workaround(p4c):
    # as in the PSS tutorial: later paths don't paint over earlier ones
    done_nodes, done_edges = [], []
    for path, color in [(["A", "B"], "#FF0000"), (["A", "B", "C"], "#0000FF")]:
        nodes, edges = cu.highlight_path(path, color, skip_nodes=done_nodes, skip_edges=done_edges)
        done_nodes += nodes
        done_edges += edges
    assert (nodes, edges) == (["C"], [("B", "C")])
    assert done_nodes == ["A", "B", "C"]


def test_highlight_nodes_only_sets_given_properties(p4c, caplog):
    assert cu.highlight_nodes(["C", "nope"], color="#000000", border_width=0) == ["C"]
    p4c.style_bypasses.set_node_color_bypass.assert_called_once()
    p4c.style_bypasses.set_node_border_width_bypass.assert_called_once_with([3], 0, network=None)
    p4c.style_bypasses.set_node_label_color_bypass.assert_not_called()
    assert "1 of 2 nodes not in the Cytoscape network: nope" in caplog.text


def test_clear_highlights(p4c):
    cu.clear_highlights(nodes=["A"], edges=[("A", "B")], network=7)
    node_calls = p4c.style_bypasses.clear_node_property_bypass.call_args_list
    assert {c.args[1] for c in node_calls} == set(cu._NODE_BYPASSES)
    assert all(c.args[0] == [1] for c in node_calls)
    edge_calls = p4c.style_bypasses.clear_edge_property_bypass.call_args_list
    assert {c.args[1] for c in edge_calls} == set(cu._EDGE_BYPASSES)
    assert all(sorted(c.args[0]) == [11, 12] for c in edge_calls)


def test_clear_highlights_all(p4c):
    cu.clear_highlights()
    assert p4c.style_bypasses.clear_node_property_bypass.call_args.args[0] == [1, 2, 3, 4, 5]


def test_apply_shortest_paths_style(p4c):
    _style_names(p4c, ["SKM"])
    g = nx.DiGraph([("A", "B"), ("B", "C"), ("C", "A")])

    name = cu.apply_shortest_paths_style(g, ["A", "C"], [[["A", "B", "C"]], [["C", "A"]]],
                                         edge_colors=["#FF0000", "#0000FF"], node_colors=["#000000"])

    assert name == "SKM-shortest-paths"
    p4c.copy_visual_style.assert_called_once_with("SKM", "SKM-shortest-paths")
    nodes = p4c.tables.load_table_data.call_args_list[0].args[0].set_index("name")
    # steps to the end of the path; on several paths, the smallest (A: 2 on A -> B -> C, 0 on C -> A)
    assert nodes["distance-to-target"].to_dict() == {"A": 0, "B": 1, "C": 0}
    assert nodes["node-path-source"].to_dict() == {"A": "A", "B": "A", "C": "A"}
    colors = p4c.style_mappings.set_node_color_mapping.call_args.kwargs["colors"]
    assert colors == ["#000000", "#FFFFFF"]  # one colour: to white


def test_apply_shortest_paths_style_rerun_does_not_nest(p4c):
    p4c.styles.get_current_style.return_value = "SKM-shortest-paths"
    g = nx.DiGraph([("A", "B")])
    assert cu.apply_shortest_paths_style(g, ["A"], [[["A", "B"]]]) == "SKM-shortest-paths"
    p4c.copy_visual_style.assert_not_called()


def test_subnetwork_edge_induced_from_paths(p4c):
    g = nx.MultiDiGraph()
    g.add_edge("A", "B", key="rx1")
    g.add_edge("A", "B", key="rx2")
    g.add_edge("B", "C", key="rx3")
    cu.subnetwork_edge_induced_from_paths(g, [["A", "B", "C"]], parent_suid=99, name="paths")
    kwargs = p4c.networks.create_subnetwork.call_args.kwargs
    assert sorted(kwargs["nodes"]) == [1, 2, 3]
    assert sorted(kwargs["edges"]) == [11, 12, 13]
    assert kwargs["exclude_edges"] is True
    assert kwargs["network"] == 99


def test_subnetwork_node_induced(p4c):
    cu.subnetwork_node_induced(["A", "C", "not-there"], parent_suid=99)
    assert p4c.networks.create_subnetwork.call_args.kwargs["nodes"] == [1, 3]


def test_subnetwork_neighbours_uses_networkx(p4c):
    g = nx.DiGraph([("A", "B"), ("B", "C"), ("X", "A")])
    cu.subnetwork_neighbours(g, "A", parent_suid=99, direction="out")
    assert p4c.networks.create_subnetwork.call_args.kwargs["nodes"] == [1, 2]
    p4c.select_nodes.assert_not_called()


# ---------------------------------------------------------------------------
# Networks, collections and styles
# ---------------------------------------------------------------------------

def test_clone_network_renames_collection_then_network(p4c):
    p4c.networks.clone_network.return_value = 50
    p4c.collections.get_collection_suid.return_value = 49

    assert cu.clone_network(name="Heat", collection="Collection - Heat", network=7) == 50

    op = p4c.commands.cyrest_put.call_args
    assert op.args[0] == "collections/49/tables/default"
    assert op.kwargs["body"]["data"] == [{"SUID": 49, "name": "Collection - Heat"}]
    p4c.rename_network.assert_called_once_with("Heat", network=50)
    names = [c[0] for c in p4c.mock_calls]
    assert names.index("commands.cyrest_put") < names.index("rename_network")


def test_clone_network_without_names(p4c):
    p4c.networks.clone_network.return_value = 50
    cu.clone_network(network=7)
    p4c.networks.clone_network.assert_called_once_with(network=7)
    p4c.commands.cyrest_put.assert_not_called()
    p4c.rename_network.assert_not_called()


def _style_names(p4c, names):
    """get_visual_style_names, with copy_visual_style and delete_visual_style changing it"""
    names = list(names)
    p4c.styles.get_visual_style_names.side_effect = lambda: list(names)
    p4c.copy_visual_style.side_effect = lambda style, new: names.append(new)
    p4c.styles.delete_visual_style.side_effect = names.remove
    return names


def test_copy_style_applies_to_networks(p4c):
    _style_names(p4c, ["SKM"])
    assert cu.copy_style("SKM", "SKM-heat", networks=[1, 2]) == "SKM-heat"
    p4c.copy_visual_style.assert_called_once_with("SKM", "SKM-heat")
    assert [c.kwargs["network"] for c in p4c.set_visual_style.call_args_list] == [1, 2]


def test_copy_style_existing_name(p4c):
    _style_names(p4c, ["SKM", "SKM-heat"])
    with pytest.raises(ValueError, match="overwrite=True"):
        cu.copy_style("SKM", "SKM-heat")
    assert cu.copy_style("SKM", "SKM-heat", overwrite=True) == "SKM-heat"
    p4c.styles.delete_visual_style.assert_called_once_with("SKM-heat")


def test_copy_style_name_not_as_asked(p4c):
    names = _style_names(p4c, ["SKM"])
    p4c.copy_visual_style.side_effect = lambda style, new: names.append(new + "_1")
    with pytest.raises(RuntimeError):
        cu.copy_style("SKM", "SKM-heat")


def test_delete_other_networks(p4c):
    p4c.get_network_list.return_value = [{"name": "a", "suid": 1}, {"name": "b", "suid": 2},
                                         {"name": "c", "suid": 3}]
    assert cu.delete_other_networks(2) == [1, 3]
    assert [c.args[0] for c in p4c.delete_network.call_args_list] == [1, 3]
    p4c.set_current_network.assert_called_once_with(2)


def test_get_or_create_subnetwork(p4c):
    # only the networks of the parent's collection
    p4c.get_collection_networks.return_value = [1, 5]
    p4c.get_network_name.side_effect = {1: "parent", 5: "existing"}.get
    p4c.networks.create_subnetwork.return_value = 6

    assert cu.get_or_create_subnetwork(["A"], 1, "existing") == 5
    p4c.networks.create_subnetwork.assert_not_called()

    assert cu.get_or_create_subnetwork(["A", "B"], 1, "new") == 6
    assert sorted(p4c.networks.create_subnetwork.call_args.kwargs["nodes"]) == [1, 2]


# ---------------------------------------------------------------------------
# Node images and charts
# ---------------------------------------------------------------------------

def test_load_node_images(p4c, tmp_path):
    (tmp_path / "a.png").write_bytes(b"png")
    images = cu.load_node_images({"A": tmp_path / "a.png"}, "image_heat", network=7,
                                 unique_dir=tmp_path / "unique")

    assert images["A"].parent == tmp_path / "unique" and images["A"].name.startswith("a_")
    table = p4c.load_table_data.call_args.args[0]
    assert table.loc["A", "image_heat"] == f"file:{images['A']}"
    assert p4c.load_table_data.call_args.kwargs["network"] == 7


def test_show_node_images(p4c):
    cu.show_node_images("SKM-heat", "image_heat", slot=2, position="above", size=90)

    p4c.style_mappings.map_visual_property.assert_called_once_with(
        visual_prop="NODE_CUSTOMGRAPHICS_2", table_column="image_heat", mapping_type="p")
    defaults = {c.args[0]["visualProperty"]: c.args[0]["value"]
                for c in p4c.style_defaults.set_visual_property_default.call_args_list}
    assert defaults == {"NODE_CUSTOMGRAPHICS_POSITION_2": "N,S,c,0.00,0.00",
                        "NODE_CUSTOMGRAPHICS_SIZE_2": 90}


def test_add_custom_png(p4c, tmp_path):
    (tmp_path / "A.png").write_bytes(b"png")
    p4c.get_all_nodes.return_value = ["A", "B"]

    p4c.styles.get_current_style.return_value = "my style"

    style = cu.add_custom_png(lambda n: tmp_path / f"{n}.png" if n == "A" else None, network=7,
                              position="left")

    assert style == "my style"
    assert list(p4c.load_table_data.call_args.args[0].index) == ["A"]
    p4c.style_dependencies.sync_node_custom_graphics_size.assert_called_once_with(False, style_name="my style")
    positions = [c.args[0]["value"] for c in p4c.style_defaults.set_visual_property_default.call_args_list
                 if c.args[0]["visualProperty"] == "NODE_CUSTOMGRAPHICS_POSITION_1"]
    assert positions == ["W,E,c,0.00,0.00"]


def test_add_custom_png_copies_bundled_style(p4c, tmp_path):
    _style_names(p4c, ["SKM"])
    p4c.get_all_nodes.return_value = ["A"]

    style = cu.add_custom_png(lambda n: tmp_path / "A.png", column="heat", network=7)

    assert style == "SKM-heat"
    p4c.copy_visual_style.assert_called_once_with("SKM", "SKM-heat")
    p4c.set_visual_style.assert_called_with("SKM-heat", network=7)
    p4c.style_dependencies.sync_node_custom_graphics_size.assert_called_once_with(False, style_name="SKM-heat")


# ---------------------------------------------------------------------------
# Layout
# ---------------------------------------------------------------------------

def test_layout_from_coords(p4c):
    p4c.styles.get_visual_style_names.return_value = ["SKM"]
    cu.layout_from_coords({"A": (1.0, 2.0), "B": (-1.0, 0.5)}, scale=10, network=7)

    table = p4c.load_table_data.call_args.args[0]
    x, y = table.columns
    assert x.startswith("skm_tools_x_") and y.startswith("skm_tools_y_")
    assert table.loc["A"].tolist() == [10.0, -20.0]  # scaled, y flipped
    # the temporary style and columns are removed, the style set back
    tmp_style = p4c.copy_visual_style.call_args.args[1]
    assert p4c.set_visual_style.call_args.args[0] == "SKM"
    assert [c.args[0] for c in p4c.tables.delete_table_column.call_args_list] == [x, y]
    assert tmp_style.startswith("skm-tools-layout-")


def test_layout_from_coords_cleans_up_on_errors(p4c):
    p4c.styles.get_visual_style_names.side_effect = lambda: ["SKM", p4c.copy_visual_style.call_args.args[1]]
    p4c.update_style_mapping.side_effect = RuntimeError("Cytoscape error")
    table = pd.DataFrame({"x": [1.0], "y": [2.0]}, index=["A"])
    with pytest.raises(RuntimeError):
        cu.layout_from_coords(table, flip_y=False)
    assert p4c.load_table_data.call_args.args[0].iloc[0].tolist() == [1.0, 2.0]
    p4c.delete_visual_style.assert_called_once()
    assert p4c.tables.delete_table_column.call_count == 2
    assert p4c.set_visual_style.call_args.args[0] == "SKM"


# ---------------------------------------------------------------------------
# Export
# ---------------------------------------------------------------------------

def test_export_network_returns_the_written_file(p4c, tmp_path):
    p4c.network_views.export_image.side_effect = lambda filename, type, **kw: {"file": f"{filename}.pdf"}
    with patch.object(cu.time, "sleep") as sleep:
        path = cu.export_network(tmp_path / "net", network=7, wait=2)
    sleep.assert_called_once_with(2)
    assert path == tmp_path / "net.pdf"
    p4c.network_views.fit_content.assert_called_once_with(network=7)


def test_export_collection(p4c, tmp_path):
    p4c.get_collection_networks.return_value = [12, 11]
    p4c.get_network_name.side_effect = lambda suid: {11: "JA - Heat", 12: "SA/Heat"}[suid]
    # py4cytoscape adds the extension of the format
    p4c.network_views.export_image.side_effect = lambda filename, type, **kw: {"file": f"{filename}.jpeg"}

    with patch.object(cu.time, "sleep") as sleep:
        files = cu.export_collection(tmp_path / "out", format="JPEG", network=11, zoom=300)
    assert sleep.call_count == 2  # waits for Cytoscape before each export

    assert [f.name for f in files] == ["JA_Heat_11.jpeg", "SA_Heat_12.jpeg"]
    call = p4c.network_views.export_image.call_args.kwargs
    assert call["zoom"] == 300 and call["all_graphics_details"] is True and call["type"] == "JPEG"


def test_export_collection_crop_only_pdf(p4c, tmp_path):
    with pytest.raises(ValueError, match="PDF"):
        cu.export_collection(tmp_path, format="PNG", crop=True)


def test_clone_network_retries_rename(p4c):
    import py4cytoscape
    p4c.CyError = py4cytoscape.CyError
    p4c.networks.clone_network.return_value = 50
    p4c.rename_network.side_effect = [py4cytoscape.CyError("unrecognized (table entry)"), None]

    with patch.object(cu, "_RETRY_WAIT", 0):
        assert cu.clone_network(name="Heat", network=7) == 50
    assert p4c.rename_network.call_count == 2


def test_silence_py4cytoscape(capsys):
    from py4cytoscape.exceptions import CyError

    CyError("handled error")  # silenced on import
    assert capsys.readouterr().err == ""

    try:
        cu.silence_py4cytoscape(False)
        e = CyError("shown error")
        assert "shown error" in capsys.readouterr().err
    finally:
        cu.silence_py4cytoscape(True)

    e = CyError("silenced again")
    assert capsys.readouterr().err == "" and "silenced again" in str(e)


def test_silence_py4cytoscape_detail_log_not_on_root_handler():
    # e.g. logging.basicConfig() to see skm-tools' messages: py4cytoscape's detail log
    # (every request, DEBUG) doesn't reach the root handler while silenced
    records = []

    class Collect(logging.Handler):
        def emit(self, record):
            records.append(record.getMessage())

    root, handler = logging.getLogger(), Collect()
    root.addHandler(handler)
    detail = logging.getLogger("py4...")
    try:
        detail.debug("Calling cytoscape_ping()")
        assert records == []

        cu.silence_py4cytoscape(False)
        detail.debug("Calling cytoscape_ping()")
        assert records == ["Calling cytoscape_ping()"]
    finally:
        cu.silence_py4cytoscape(True)
        root.removeHandler(handler)
    assert not detail.propagate


def test_set_style_makes_network_current_first(p4c):
    cu.set_style("SKM", 7)
    names = [c[0] for c in p4c.mock_calls]
    assert names.index("set_current_network") < names.index("set_visual_style")
    p4c.set_current_network.assert_called_once_with(7)
    p4c.set_visual_style.assert_called_once_with("SKM", network=7)


# ---------------------------------------------------------------------------
# Bundled styles
# ---------------------------------------------------------------------------

def _bundled_styles():
    import xml.etree.ElementTree as ET
    from skm_tools import resources
    return {vs.get("name"): vs for vs in ET.parse(resources.get_style_xml_path()).getroot().iter("visualStyle")}


def test_bundled_xml_has_the_builtin_styles():
    from skm_tools import resources
    assert set(resources.BUILTIN_STYLES.values()) <= set(_bundled_styles())


def test_bundled_style_mappings_use_the_loaders_attributes(pss_interaction_network_edge_path,
                                                          pss_interaction_network_node_path,
                                                          pss_reaction_graph_edge_path,
                                                          pss_reaction_graph_node_path,
                                                          ckn_edge_path, ckn_node_path):
    from skm_tools.ckn import ckn_to_networkx
    from skm_tools.pss import pss_interaction_network_to_networkx, pss_reaction_graph_to_networkx

    cytoscape_types = {"string": str, "boolean": bool, "integer": int}
    networks = {
        "SKM": [pss_interaction_network_to_networkx(pss_interaction_network_edge_path,
                                                    pss_interaction_network_node_path),
                ckn_to_networkx(ckn_edge_path, ckn_node_path)],
        "SKM-reactions": [pss_reaction_graph_to_networkx(pss_reaction_graph_edge_path,
                                                         pss_reaction_graph_node_path)],
    }
    for name, vs in _bundled_styles().items():
        for section in ("node", "edge"):
            for m in vs.find(section).iter():
                if not m.tag.endswith("Mapping"):
                    continue
                attribute, expected = m.get("attributeName"), cytoscape_types[m.get("attributeType")]
                for g in networks[name]:
                    items = g.nodes(data=True) if section == "node" else g.edges(data=True)
                    values = [d[-1].get(attribute) for d in items]
                    assert any(v is not None for v in values), (name, attribute)
                    assert all(type(v) is expected for v in values if v is not None), (name, attribute)


def test_bundled_styles_map_node_type_to_pss_classes_only():
    old = {"gene", "protein_coding", "metabolite", "complex", "biotic", "abiotic", "mirna"}
    for name, vs in _bundled_styles().items():
        for vp in vs.iter("visualProperty"):
            for m in vp.iter("discreteMapping"):
                if m.get("attributeName") == "node_type":
                    values = {e.get("attributeValue") for e in m.iter("discreteMappingEntry")}
                    assert not values & old, (name, vp.get("name"))


@pytest.mark.parametrize("key, expected", [("skm", "SKM"), ("SKM-reactions", "SKM-reactions")])
def test_apply_builtin_style_imports_once_and_applies(p4c, key, expected):
    p4c.styles.get_visual_style_names.return_value = ["default"]
    assert cu.apply_builtin_style(key, network=7) == expected
    p4c.import_visual_styles.assert_called_once()
    p4c.set_visual_style.assert_called_once_with(expected, network=7)


def test_apply_builtin_style_does_not_reimport(p4c):
    p4c.styles.get_visual_style_names.return_value = ["default", "SKM"]
    cu.apply_builtin_style(network=7)
    p4c.import_visual_styles.assert_not_called()


def test_apply_builtin_style_unknown(p4c):
    for style in ("fancy", "pss", "ckn"):
        with pytest.raises(ValueError, match="skm-reactions"):
            cu.apply_builtin_style(style, network=7)


def test_load_network(p4c):
    p4c.networks.create_network_from_data_frames.return_value = 7
    p4c.styles.get_visual_style_names.return_value = ["SKM"]
    g = nx.DiGraph([("A", "B")])
    assert cu.load_network(g, "PSS", collection="Tutorial", style="skm") == 7
    kwargs = p4c.networks.create_network_from_data_frames.call_args.kwargs
    assert (kwargs["title"], kwargs["collection"], kwargs["node_id_list"]) == ("PSS", "Tutorial", "name")
    p4c.set_visual_style.assert_called_once_with("SKM", network=7)


def test_load_network_without_style(p4c):
    cu.load_network(nx.DiGraph([("A", "B")]), "PSS")
    p4c.set_visual_style.assert_not_called()


def test_column_types():
    columns = {
        "sparse": [1.5, None, None], "ints": [1, 2, 3], "ints_missing": [1, None, 2],
        "big": [2**40, 1, 2], "mixed_numbers": [1, 2.5, None], "flag": [True, None, False],
        "text": ["a", None, "b"], "lists": [["a", "b"], None, []], "num_lists": [[1, 2.5], [3], None],
        "mixed": [["a"], "b", None], "nan": [float("nan"), None, None],
    }
    nodes = [{k: v[i] for k, v in columns.items()} for i in range(3)]
    del nodes[1]["ints_missing"]          # attribute absent on a node
    assert cu._column_types(nodes) == {
        "sparse": ("Double", False), "ints": ("Integer", False), "ints_missing": ("Integer", False),
        "big": ("Long", False), "mixed_numbers": ("Double", False), "flag": ("Boolean", False),
        "text": ("String", False), "lists": ("String", True), "num_lists": ("Double", True),
        "mixed": ("String", True),
    }


def test_load_network_creates_typed_columns_before_loading(p4c, caplog):
    g = nx.MultiDiGraph([("A", "B"), ("A", "B"), ("B", "C")])
    g.nodes["B"]["score"] = 1.5           # only on some nodes: Cytoscape would guess String
    g.nodes["A"]["label"] = "a"
    g.nodes["C"]["tissue"] = ["leaf", "root"]
    g.edges["A", "B", 0]["interaction"] = "binding"
    g.edges["A", "B", 1]["rank"] = 2
    p4c.networks.create_network_from_data_frames.return_value = 99
    p4c.tables.get_table_column_types.return_value = {"name": "String", "label": "Integer"}
    p4c.edge_name_to_edge_suid.return_value = [11, 12, 13]

    assert cu.load_network(g, "net", collection="coll") == 99

    # the network is created from the structure only
    kwargs = p4c.networks.create_network_from_data_frames.call_args.kwargs
    assert list(kwargs["nodes"].columns) == ["name"]
    assert kwargs["edges"].to_dict("records") == [
        {"source": "A", "target": "B", "interaction": "binding"},
        {"source": "A", "target": "B", "interaction": "interacts with"},
        {"source": "B", "target": "C", "interaction": "interacts with"},
    ]
    # typed columns, except those that exist already
    created = [c.kwargs["body"] for c in p4c.commands.cyrest_post.call_args_list]
    assert {"name": "score", "type": "Double", "list": False} in created
    assert {"name": "tissue", "type": "String", "list": True} in created
    assert {"name": "rank", "type": "Integer", "list": False} in created
    assert not any(b["name"] == "label" for b in created)
    assert "Column 'label' of the node table is Integer, not String" in caplog.text
    # then the values as JSON: missing values left out, lists as lists; edges by SUID, in order
    p4c.edge_name_to_edge_suid.assert_called_once_with(
        ["A (binding) B", "A (interacts with) B", "B (interacts with) C"], network=99, unique_list=True)
    (node_op,), node_kw = p4c.commands.cyrest_put.call_args_list[0]
    (edge_op,), edge_kw = p4c.commands.cyrest_put.call_args_list[1]
    assert node_op == "networks/99/tables/defaultnode"
    assert node_kw["body"]["key"] == "name" and node_kw["body"]["data"] == [
        {"name": "A", "label": "a"}, {"name": "B", "score": 1.5}, {"name": "C", "tissue": ["leaf", "root"]}]
    assert edge_op == "networks/99/tables/defaultedge"
    assert edge_kw["body"]["key"] == "SUID" and edge_kw["body"]["data"] == [
        {"SUID": 11}, {"SUID": 12, "rank": 2}, {"SUID": 13}]
    assert type(edge_kw["body"]["data"][1]["rank"]) is int     # an int, though pandas had a float


def test_load_network_without_attributes_or_edges(p4c):
    g = nx.Graph()
    g.add_node("A")
    cu.load_network(g, "net")
    assert p4c.networks.create_network_from_data_frames.call_args.kwargs["edges"] is None
    p4c.commands.cyrest_put.assert_not_called()
    p4c.commands.cyrest_post.assert_not_called()


def test_cytoscape_names():
    names = cu._cytoscape_names(
        ["gwas maxLog10P", "gwas Rust maxLog10P", "gwas Rust SNPs", "translation", "node_type"],
        {"gwas ": "gwas", "gwas Rust ": "rust", "translation": "translation"})
    assert names == {
        "gwas maxLog10P": "gwas::maxLog10P",
        "gwas Rust maxLog10P": "rust::maxLog10P",            # the longest prefix
        "gwas Rust SNPs": "rust::SNPs",
        "translation": "translation::translation",          # attribute == prefix
        "node_type": "node_type",
    }
    assert cu._cytoscape_names(["a", "b"], None) == {"a": "a", "b": "b"}


def test_cytoscape_names_errors():
    with pytest.raises(ValueError, match="one level"):
        cu._cytoscape_names(["gwas x"], {"gwas ": "gwas::rust"})
    with pytest.raises(ValueError, match="ignores case"):
        cu._cytoscape_names(["gwas x", "GWAS x"], {"gwas ": "ns", "GWAS ": "NS"})


def test_load_network_namespaces(p4c):
    g = nx.DiGraph([("A", "B")])
    g.nodes["A"]["gwas maxLog10P"] = 5.0
    g.nodes["A"]["node_type"] = "PlantCoding"
    g.edges["A", "B"]["gwas score"] = 1.5
    g.edges["A", "B"]["interaction"] = "binding"
    p4c.networks.create_network_from_data_frames.return_value = 99
    p4c.tables.get_table_column_types.return_value = {"name": "String", "GWAS::maxLog10P": "Double"}
    p4c.edge_name_to_edge_suid.return_value = [11]

    cu.load_network(g, "net", namespaces={"gwas ": "gwas"})

    created = [c.kwargs["body"]["name"] for c in p4c.commands.cyrest_post.call_args_list]
    assert created == ["node_type", "gwas::score"]       # gwas::maxLog10P exists (other case)
    (_, node_kw), (_, edge_kw) = p4c.commands.cyrest_put.call_args_list
    assert node_kw["body"]["data"] == [{"name": "A", "gwas::maxLog10P": 5.0, "node_type": "PlantCoding"},
                                       {"name": "B"}]
    assert edge_kw["body"]["data"] == [{"SUID": 11, "gwas::score": 1.5}]
    assert "gwas maxLog10P" in g.nodes["A"]                 # the graph is unchanged


def test_show_node_images_corner_position(p4c):
    cu.show_node_images("S", "badge", slot=2, position="top-right", size=24)
    defaults = [c.args[0] for c in p4c.style_defaults.set_visual_property_default.call_args_list]
    assert {"visualProperty": "NODE_CUSTOMGRAPHICS_POSITION_2", "value": "NE,C,c,0.00,0.00"} in defaults
    assert {"visualProperty": "NODE_CUSTOMGRAPHICS_SIZE_2", "value": 24} in defaults


def test_flag_column():
    g = nx.Graph()
    g.add_node("A", node_type="PlantCoding")
    g.add_node("B", node_type="Metabolite")
    g.add_node("C")
    cu.flag_column(g, "border_flag", {"A": "robust DEG", "X": "ignored"})
    assert dict(g.nodes(data="border_flag")) == {"A": "robust DEG", "B": "Metabolite", "C": ""}
    cu.flag_column(g, "f", {}, fallback=None)
    assert set(dict(g.nodes(data="f")).values()) == {""}


def test_extend_discrete_mapping(p4c):
    p4c.get_style_mapping.return_value = {"mappingType": "discrete", "mappingColumn": "node_type",
                                          "map": [{"key": "PlantCoding", "value": "ELLIPSE"},
                                                  {"key": "Metabolite", "value": "ROUND_RECTANGLE"}]}
    entries = cu.extend_discrete_mapping("S2", "NODE_SHAPE", "shape_key", {"TF": "DIAMOND"}, base_style="SKM",
                                         network=5)
    assert entries == {"PlantCoding": "ELLIPSE", "Metabolite": "ROUND_RECTANGLE", "TF": "DIAMOND"}
    p4c.get_style_mapping.assert_called_once_with("SKM", "NODE_SHAPE")
    p4c.map_visual_property.assert_called_once_with("NODE_SHAPE", "shape_key", "d",
                                                    ["PlantCoding", "Metabolite", "TF"],
                                                    ["ELLIPSE", "ROUND_RECTANGLE", "DIAMOND"], network=5)
    p4c.update_style_mapping.assert_called_once_with("S2", p4c.map_visual_property.return_value)


def test_extend_discrete_mapping_without_existing_mapping(p4c):
    p4c.get_style_mapping.side_effect = Exception("no mapping")
    assert cu.extend_discrete_mapping("S2", "NODE_BORDER_WIDTH", "border_flag", {"TF": 10}) == {"TF": 10}


def test_load_network_significant_digits(p4c):
    g = nx.DiGraph()
    g.add_edge("A", "B", weight=0.123456)
    g.nodes["A"].update(padj=0.000123456, fold=13.4651, n=12345, name_like="x")
    p4c.networks.create_network_from_data_frames.return_value = 1
    p4c.tables.get_table_column_types.return_value = {"name": "String"}
    p4c.edge_name_to_edge_suid.return_value = [11]
    cu.load_network(g, "net", significant_digits=3)
    (_,), node_kw = p4c.commands.cyrest_put.call_args_list[0]
    (_,), edge_kw = p4c.commands.cyrest_put.call_args_list[1]
    a = node_kw["body"]["data"][0]
    assert (a["padj"], a["fold"], a["n"]) == (0.000123, 13.5, 12345)
    assert edge_kw["body"]["data"][0]["weight"] == 0.123
    assert g.nodes["A"]["fold"] == 13.4651                 # the graph is unchanged


# ---------------------------------------------------------------------------
# cytoscape_available
# ---------------------------------------------------------------------------

class _Version:
    def __init__(self, version):
        import io
        import json
        self._body = io.BytesIO(json.dumps({"cytoscapeVersion": version}).encode())

    def __enter__(self):
        return self._body

    def __exit__(self, *args):
        pass


@pytest.mark.parametrize("version, expected", [("3.10.4", True), ("3.11.0", True), ("4.0", True),
                                               ("3.9.1", False)])
def test_cytoscape_available_version(version, expected):
    with patch("urllib.request.urlopen", return_value=_Version(version)) as mock_open:
        assert cu.cytoscape_available(base_url="http://h:1234/v1/") is expected
    assert mock_open.call_args[0][0] == "http://h:1234/v1/version"


def test_cytoscape_available_unreachable(caplog):
    with patch("urllib.request.urlopen", side_effect=ConnectionRefusedError("refused")):
        assert cu.cytoscape_available() is False
        assert "not reachable" in caplog.text
        with pytest.raises(RuntimeError, match="start Cytoscape"):
            cu.cytoscape_available(require=True)


def test_cytoscape_available_too_old_raises():
    with patch("urllib.request.urlopen", return_value=_Version("3.8.0")):
        with pytest.raises(RuntimeError, match="too old"):
            cu.cytoscape_available(require=True)
