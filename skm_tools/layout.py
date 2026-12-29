'''Layouts for drawing networks, as ``{node: (x, y)}`` positions (no Cytoscape needed).

The positions work with networkx drawing (``nx.draw(g, pos)``) and with
:func:`skm_tools.cytoscape_utils.layout_from_coords`.
'''

import logging
import math
from collections import defaultdict

from .utils import resolve_nodes

logger = logging.getLogger(__name__)


def _default_key(g):
    return lambda n: (str(g.nodes[n].get("node_type") or ""), str(g.nodes[n].get("display_label") or n))


def _place(targets, blocked_zero, penalty=1e-3):
    '''Increasing integer rows for nodes sorted by target row: as close to the targets as
    possible, row 0 excluded if `blocked_zero`, ties towards the middle, then upwards.'''
    k = len(targets)
    if k == 0:
        return []
    reach = k + 1 + math.ceil(max(abs(t) for t in targets))
    rows = [r for r in range(-reach, reach + 1) if not (blocked_zero and r == 0)]
    m = len(rows)
    inf = float("inf")
    extra = [penalty * (abs(r) + 0.5 * (r < 0)) for r in rows]
    cost = [[inf] * m for _ in range(k)]
    back = [[-1] * m for _ in range(k)]
    for j, r in enumerate(rows):
        cost[0][j] = abs(r - targets[0]) + extra[j]
    for i in range(1, k):
        best, best_j = inf, -1
        for j, r in enumerate(rows):
            if j > 0 and cost[i - 1][j - 1] < best:
                best, best_j = cost[i - 1][j - 1], j - 1
            if best < inf:
                cost[i][j] = best + abs(r - targets[i]) + extra[j]
                back[i][j] = best_j
    j = min(range(m), key=lambda j: cost[k - 1][j])
    placed = []
    for i in range(k - 1, -1, -1):
        placed.append(rows[j])
        j = back[i][j]
    return placed[::-1]


def layered_layout(g, layers, spine=(), dx=1.0, dy=1.0, compact=True, key=None, sweeps=4, heights=None,
                   margin=None, spine_layers=False):
    '''Positions in columns (layers), e.g. by distance from a start node, with a spine on one row.

    For a neighbourhood drawn as steps from a start node (``layers`` from
    :func:`skm_tools.neighbors.neighborhood_nodes` or
    :func:`~skm_tools.neighbors.annotated_neighborhood`), with a chain of interest (e.g. a core
    signalling chain) along the middle row. Within each column, nodes are ordered so that
    edges stay short: each node goes as close as it can to the mean row of its neighbours in
    other columns (the barycenter heuristic, a few sweeps left to right and back).

    Parameters
    ----------
    g : networkx.Graph
        For the edges (in either direction) and the node attributes of `key`.
    layers : dict
        Node -> layer (a number, e.g. the distance); only these nodes are placed.
    spine : iterable of nodes
        Nodes on row 0 (y = 0), e.g. a chain with one node per layer. Nodes not in `layers`
        are ignored. If several share a layer, only the first (in `spine` order) is put on row
        0, the others are placed like the other nodes, with a warning.
    spine_layers : bool
        Put the spine nodes in layers 0, 1, 2, ... in `spine` order (their index in `spine`),
        whatever `layers` says, so that a chain reads left to right, one node per column, even
        where the network has a shortcut (e.g. a node of the chain 2 steps from the start in
        `layers` but 5th in the chain). The other nodes keep their layers. Spine nodes not in
        `layers` are still ignored.
    dx, dy : float
        Distance between columns and between rows (default 1).
    compact : bool
        Number the layers that have nodes consecutively (default True), so a gap in the layer
        values leaves no empty column.
    key : callable, optional
        Initial order within a column, and tie-breaker: node -> sort key. Default: node type,
        then display label.
    sweeps : int
        Number of ordering sweeps (default 4; 0: just the `key` order, alternating above and
        below the spine).
    heights : dict, optional
        Extra room some nodes need, in the units of the positions (as `dx` and `dy`): node ->
        room below it (a number), or (room above, room below), e.g. for an image under the node.
        Each gap in a column is then the larger of the usual spacing (`dy` per row) and the room
        of the nodes on either side of it plus `margin`: a tall image doesn't run into the node
        below, and short ones add nothing. Other columns don't move. For images sized in pixels
        and drawn with ``layout_from_coords(pos, scale=s)``, the room is the image height
        divided by `s`.
    margin : float, optional
        With `heights`: the space kept between an image and the next node (default ``dy / 2``).

    Returns
    -------
    dict
        Node -> (x, y); y grows upwards, as in networkx (``layout_from_coords`` flips it).

    Examples
    --------
    >>> import networkx as nx
    >>> g = nx.DiGraph([("A", "B"), ("B", "C"), ("B", "D"), ("D", "E")])
    >>> layered_layout(g, {"A": 0, "B": 1, "C": 2, "D": 2, "E": 5}, spine=["A", "B", "C"])
    {'A': (0.0, 0.0), 'B': (1.0, 0.0), 'C': (2.0, 0.0), 'D': (2.0, 1.0), 'E': (3.0, 1.0)}

    With a shortcut A -> C, the chain A, B, C still takes a column each with `spine_layers`:

    >>> g.add_edge("A", "C")
    >>> pos = layered_layout(g, {"A": 0, "B": 1, "C": 1, "D": 2}, spine=["A", "B", "C"], spine_layers=True)
    >>> pos["C"], pos["D"]
    ((2.0, 0.0), (2.0, 1.0))
    '''
    if spine_layers:
        layers = {**layers, **{n: i for i, n in enumerate(spine) if n in layers}}
    nodes = resolve_nodes(g, list(layers))[0]
    key = key or _default_key(g)
    values = sorted({layers[n] for n in nodes})
    column = {v: i for i, v in enumerate(values)} if compact else {v: v for v in values}
    x = {n: column[layers[n]] for n in nodes}
    spine_columns = {}
    for n in spine:
        if n in x:
            spine_columns.setdefault(x[n], []).append(n)
    shared = {c: ns for c, ns in spine_columns.items() if len(ns) > 1}
    if shared:
        logger.warning("Spine nodes in the same layer, only the first of each is on the spine row: %s",
                       "; ".join(", ".join(map(str, ns)) for ns in shared.values()))
    spine = [ns[0] for ns in spine_columns.values()]
    on_spine = set(spine)

    columns = defaultdict(list)
    for n in sorted((n for n in nodes if n not in on_spine), key=key):
        columns[x[n]].append(n)
    blocked = {x[n] for n in spine}

    # start: the key order, alternating above and below the spine
    y = {n: 0 for n in spine}
    for c, members in columns.items():
        rows = [r for i in range(1, len(members) + 1) for r in (i, -i)]
        rows = rows if c in blocked else [0] + rows
        y.update(zip(members, rows))

    h = g.subgraph(nodes)
    neighbours = {n: {m for m in (set(h.successors(n)) | set(h.predecessors(n)) if h.is_directed()
                                  else h.neighbors(n)) if x[m] != x[n]} for n in nodes}
    order = sorted(columns)
    for sweep in range(sweeps):
        for c in (order if sweep % 2 == 0 else order[::-1]):
            members = columns[c]
            target = {n: (sum(y[m] for m in neighbours[n]) / len(neighbours[n]) if neighbours[n] else y[n])
                      for n in members}
            members.sort(key=lambda n: (target[n], y[n], key(n)))
            y.update(zip(members, _place([target[n] for n in members], c in blocked)))

    if not heights:
        return {n: (float(x[n] * dx), float(y[n] * dy)) for n in nodes}

    def room(n):
        h = heights.get(n, 0) or 0
        return (float(h[0]), float(h[1])) if isinstance(h, (tuple, list)) else (0.0, float(h))

    margin = dy / 2 if margin is None else margin

    def gap(upper, lower):
        return max((y[upper] - y[lower]) * dy, room(upper)[1] + room(lower)[0] + margin)

    pos_y = {}
    for c in set(x.values()):
        members = sorted((n for n in nodes if x[n] == c), key=lambda n: -y[n])   # top to bottom
        # anchor: the node closest to row 0 keeps its plain position (the spine node: y = 0)
        i0 = min(range(len(members)), key=lambda i: (abs(y[members[i]]), -y[members[i]]))
        pos_y[members[i0]] = y[members[i0]] * dy
        for i in range(i0 + 1, len(members)):       # downwards
            upper, lower = members[i - 1], members[i]
            pos_y[lower] = pos_y[upper] - gap(upper, lower)
        for i in range(i0 - 1, -1, -1):             # upwards
            upper, lower = members[i], members[i + 1]
            pos_y[upper] = pos_y[lower] + gap(upper, lower)
    return {n: (float(x[n] * dx), float(pos_y[n])) for n in nodes}
