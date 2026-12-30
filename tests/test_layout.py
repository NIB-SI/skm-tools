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


def test_layered_layout_heights_space_rows():
    # a column with a spine node and a node above and below it; s has a tall image below it
    g = nx.DiGraph([("r", "s"), ("r", "a"), ("r", "b")])
    layers = {"r": 0, "s": 1, "a": 1, "b": 1}
    plain = layered_layout(g, layers, spine=["r", "s"], dy=1, sweeps=0, key=str)
    above = max("ab", key=lambda n: plain[n][1])
    below = min("ab", key=lambda n: plain[n][1])
    assert (plain[above][1], plain[below][1]) == (1, -1)
    pos = layered_layout(g, layers, spine=["r", "s"], dy=1, sweeps=0, key=str,
                         heights={"s": 3, below: (0.25, 0), above: 0.2})
    assert pos["s"] == (1, 0) and pos["r"] == (0, 0)
    assert pos[above][1] == 1                      # a short image (0.2 + margin 0.5 < dy): no extra room
    assert pos[below][1] == -(3 + 0.25 + 0.5)     # s's image, below's room above, the margin


def test_layered_layout_heights_keep_order_and_margin():
    g = nx.DiGraph([("r", "a"), ("r", "b"), ("r", "c")])
    layers = {"r": 0, "a": 1, "b": 1, "c": 1}
    plain = layered_layout(g, layers, dy=2, sweeps=0)
    pos = layered_layout(g, layers, dy=2, sweeps=0, heights={n: 3 for n in "abc"}, margin=0.1)
    order = lambda p: sorted("abc", key=lambda n: p[n][1])
    assert order(pos) == order(plain)
    ys = sorted(pos[n][1] for n in "abc")
    assert [round(b - a, 9) for a, b in zip(ys, ys[1:])] == [3.1, 3.1]


def test_layered_layout_spine_layers():
    # RD29 is 2 steps from ABA by a shortcut, but 4th in the chain
    g = nx.DiGraph([("ABA", "PYL"), ("PYL", "PP2C"), ("PP2C", "RD29"), ("ABA", "RD29"), ("RD29", "X")])
    layers = {"ABA": 0, "PYL": 1, "PP2C": 2, "RD29": 1, "X": 2}
    plain = layered_layout(g, layers, spine=["ABA", "PYL", "PP2C", "RD29"])
    assert plain["RD29"][0] == 1.0 and plain["RD29"][1] != 0.0     # shares PYL's column, off the spine
    pos = layered_layout(g, layers, spine=["ABA", "PYL", "PP2C", "RD29", "missing"], spine_layers=True)
    assert [pos[n] for n in ["ABA", "PYL", "PP2C", "RD29"]] == [(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (3.0, 0.0)]
    assert pos["X"][0] == 2.0                                     # keeps its layer
    assert "missing" not in pos
    assert layers["RD29"] == 1                                    # not changed in place
