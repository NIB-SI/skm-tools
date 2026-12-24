"""Tests for skm_tools.layout"""

import networkx as nx

from skm_tools.layout import _place, layered_layout


def test_place_respects_order_and_blocked_zero():
    assert _place([0, 0], blocked_zero=True) == [-1, 1]
    assert _place([0], blocked_zero=True) == [1]          # ties upwards
    assert _place([0], blocked_zero=False) == [0]
    assert _place([-3, 2.6], blocked_zero=False) == [-3, 3]
    assert _place([], blocked_zero=True) == []


def test_layered_layout_columns_and_spine():
    g = nx.DiGraph([("A", "B"), ("B", "C"), ("B", "D"), ("D", "E")])
    pos = layered_layout(g, {"A": 0, "B": 1, "C": 2, "D": 2, "E": 5}, spine=["A", "B", "C", "missing"],
                         dx=2, dy=0.5)
    assert [pos[n] for n in "ABC"] == [(0, 0), (2, 0), (4, 0)]
    assert pos["E"][0] == 6                       # compact: no empty columns
    assert pos["D"][1] == pos["E"][1] != 0        # E next to its neighbour D
    pos = layered_layout(g, {"A": 0, "B": 1, "C": 2, "D": 2, "E": 5}, spine=["A", "B", "C"], compact=False)
    assert pos["E"][0] == 5


def test_layered_layout_pulls_nodes_to_their_neighbours():
    # m is linked to the spine only (as miR5628 to SNRK2 and PYL); a, b, c are not linked to anything
    # in other columns, and come first in the key order
    g = nx.DiGraph([("s0", "s1"), ("s1", "s2"), ("s1", "m"), ("m", "s0")])
    g.add_nodes_from(["a", "b", "c"])
    layers = {"s0": 0, "s1": 1, "s2": 2, "m": 2, "a": 2, "b": 2, "c": 2}
    start = layered_layout(g, layers, spine=["s0", "s1", "s2"], sweeps=0)
    pos = layered_layout(g, layers, spine=["s0", "s1", "s2"])
    assert abs(pos["m"][1]) == 1 < abs(start["m"][1])
    assert len({pos[n] for n in g}) == len(g)     # no two nodes on the same spot


def test_layered_layout_shared_spine_layer(caplog):
    g = nx.DiGraph([("A", "B"), ("A", "C")])
    pos = layered_layout(g, {"A": 0, "B": 1, "C": 1}, spine=["A", "B", "C"])
    assert pos["B"] == (1, 0) and pos["C"][1] != 0
    assert "same layer" in caplog.text


def test_layered_layout_undirected_and_key():
    g = nx.Graph([("A", "x"), ("A", "y")])
    pos = layered_layout(g, {"A": 0, "x": 1, "y": 1}, key=lambda n: {"x": 1, "y": 0}[n] if n != "A" else 0,
                         sweeps=0)
    assert pos["y"][1] == 0 and pos["x"][1] == 1
