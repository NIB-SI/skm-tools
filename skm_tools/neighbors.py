'''Neighbourhoods of nodes of interest.'''

from .utils import has_value, resolve_nodes


_DIRECTIONS = ("both", "out", "in")


def neighborhood_nodes(g, nodes, depth=1, direction="both"):
    '''Nodes within `depth` steps of `nodes`.

    Parameters
    ----------
    g : networkx.Graph
        Graph to search.
    nodes : node or iterable of nodes
        Start node(s). Nodes not in `g` are ignored, with a warning.
    depth : int or None
        Number of steps to expand: a positive integer (default 1: first neighbours), or
        None for no limit (everything reachable).
    direction : {"both", "out", "in"}
        For directed graphs: follow edges in both directions (default, as an undirected
        graph), only downstream (successors), or only upstream (predecessors).
        Ignored for undirected graphs.

    Returns
    -------
    dict
        Node -> its distance (number of steps) from the closest start node, for the start
        nodes (distance 0) and every node reached.

    Examples
    --------
    >>> import networkx as nx
    >>> g = nx.DiGraph([("A", "B"), ("B", "C"), ("D", "A")])
    >>> neighborhood_nodes(g, "A", depth=2, direction="out")
    {'A': 0, 'B': 1, 'C': 2}
    '''
    if direction not in _DIRECTIONS:
        raise ValueError(f"direction must be one of {_DIRECTIONS}, not {direction!r}.")
    if depth is not None and (isinstance(depth, bool) or not isinstance(depth, int) or depth < 1):
        raise ValueError(f"depth must be a positive integer or None (no limit), not {depth!r}.")

    def step(n):
        if not g.is_directed():
            return g.neighbors(n)
        if direction == "out":
            return g.successors(n)
        if direction == "in":
            return g.predecessors(n)
        return list(g.successors(n)) + list(g.predecessors(n))

    distances = dict.fromkeys(resolve_nodes(g, nodes)[0], 0)
    frontier = list(distances)
    d = 0
    while frontier and (depth is None or d < depth):
        d += 1
        next_frontier = []
        for n in frontier:
            for m in step(n):
                if m not in distances:
                    distances[m] = d
                    next_frontier.append(m)
        frontier = next_frontier

    return distances


def get_neighborhood(g, nodes, depth=1, direction="both", induced=True, distance_attr="distance"):
    '''Subgraph of `g` around `nodes` (a copy).

    Parameters
    ----------
    g : networkx.Graph
        Graph to search.
    nodes : node or iterable of nodes
        Start node(s). Nodes not in `g` are ignored, with a warning.
    depth : int or None
        Number of steps to expand (default 1: first neighbours; None: no limit).
    direction : {"both", "out", "in"}
        For directed graphs: follow edges in both directions (default), only downstream,
        or only upstream. See :func:`neighborhood_nodes`.
    induced : bool
        If True (default), node-induced: every edge of `g` between the nodes found.
        If False, only the edges followed while expanding (each node reached through
        the edges from the previous step), so e.g. two second neighbours that happen to
        interact aren't linked.
    distance_attr : str or None
        Node attribute for each node's number of steps from the closest start node
        (default ``"distance"``; None: don't add it).

    Returns
    -------
    networkx.Graph
        Same type as `g`, with node and edge attributes, and the distances (see
        `distance_attr`).

    Examples
    --------
    >>> import networkx as nx
    >>> g = nx.DiGraph([("A", "B"), ("B", "C"), ("C", "D")])
    >>> sorted(get_neighborhood(g, "B").nodes())
    ['A', 'B', 'C']
    '''
    distances = neighborhood_nodes(g, nodes, depth=depth, direction=direction)

    if induced:
        h = g.subgraph(distances).copy()
    else:
        # an edge is "followed" if it goes one step outwards in the allowed direction
        def followed(u, v):
            if not (u in distances and v in distances):
                return False
            if not g.is_directed() or direction == "both":
                return abs(distances[u] - distances[v]) == 1
            if direction == "out":
                return distances[v] == distances[u] + 1
            return distances[u] == distances[v] + 1

        # the edges of the nodes found (directed: their out-edges, which include every
        # edge between them)
        if g.is_multigraph():
            edges = [(u, v, k) for u, v, k in g.edges(list(distances), keys=True) if followed(u, v)]
        else:
            edges = [(u, v) for u, v in g.edges(list(distances)) if followed(u, v)]
        h = g.edge_subgraph(edges).copy()
        # keep the start nodes even if they have no edges
        h.add_nodes_from((n, g.nodes[n]) for n, d in distances.items() if d == 0)

    if distance_attr is not None:
        for n in h:
            h.nodes[n][distance_attr] = distances[n]

    return h


def annotated_neighborhood(g, nodes, values, attribute="all_pathways", depth=None, direction="out",
                           through_annotated=False):
    '''The nodes near `nodes` that carry an annotation, e.g. a pathway, with their distances.

    For a neighbourhood that neither reachability nor annotation gives on its own: e.g. the
    nodes ABA reaches that are annotated with the ABA pathway (reachability alone soon crosses
    into other pathways; the annotation alone includes nodes upstream of ABA).

    Parameters
    ----------
    g : networkx.Graph
    nodes : node or iterable of nodes
        Start node(s), always included. Nodes not in `g` are ignored, with a warning.
    values : str or iterable of str
        Annotation value(s), e.g. ``"Hormone - Abscisic acid (ABA)"``; a node needs one of them.
    attribute : str
        Node attribute with the annotation, a value or a list (default ``"all_pathways"``;
        e.g. ``"pathway"`` for the main pathway only, ``"mapman"``).
    depth : int or None
        At most this many steps (default None: no limit).
    direction : {"out", "in", "both"}
        Follow edges downstream (default), upstream or both; see :func:`neighborhood_nodes`.
    through_annotated : bool
        If False (default), the paths may pass through nodes without the annotation, and the
        distances are those in `g`. If True, only through annotated nodes: the result is
        connected, and the distances are those within it.

    Returns
    -------
    dict
        Node -> distance from the closest start node, for the start nodes (0) and the
        annotated nodes reached. A dict, not a set: for set operations use its keys, e.g.
        ``set(core) <= nbh.keys()``.

    Examples
    --------
    >>> import networkx as nx
    >>> g = nx.DiGraph([("ABA", "PYL"), ("PYL", "X"), ("X", "Y"), ("Z", "ABA")])
    >>> nx.set_node_attributes(g, {"PYL": ["ABA"], "Y": ["ABA"], "Z": ["ABA"]}, "all_pathways")
    >>> annotated_neighborhood(g, "ABA", "ABA")
    {'ABA': 0, 'PYL': 1, 'Y': 3}
    >>> annotated_neighborhood(g, "ABA", "ABA", through_annotated=True)
    {'ABA': 0, 'PYL': 1}
    '''
    seeds = resolve_nodes(g, nodes)[0]
    annotated = {n for n, d in g.nodes(data=True) if has_value(d, attribute, values)}
    if through_annotated:
        return neighborhood_nodes(g.subgraph(annotated | set(seeds)), seeds, depth=depth,
                                  direction=direction)
    distances = neighborhood_nodes(g, seeds, depth=depth, direction=direction)
    return {n: k for n, k in distances.items() if k == 0 or n in annotated}
