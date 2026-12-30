'''Shared helpers.'''

import csv
import datetime
import gzip
import hashlib
import json
import logging
import os
import shutil
import tempfile
from collections.abc import Iterable
from pathlib import Path
from urllib.parse import unquote
from urllib.request import urlopen

import networkx as nx
import pandas as pd

logger = logging.getLogger(__name__)


def as_list(x):
    '''A single value or an iterable of values, as a list.

    Strings (and other non-iterables) are a single value; lists, sets, tuples, generators
    etc. are several. None stays None (e.g. "no filter"). Tuples are several values, so
    pass a tuple node id in a list.

    Parameters
    ----------
    x : object or iterable or None

    Returns
    -------
    list or None

    Examples
    --------
    >>> as_list("ath")
    ['ath']
    >>> as_list(("ath", "stu"))
    ['ath', 'stu']
    >>> as_list(None) is None
    True
    '''
    if x is None:
        return None
    if isinstance(x, (str, bytes)) or not isinstance(x, Iterable):
        return [x]
    return list(x)


def read_skm_table(path, list_columns=(), bool_columns=(), int_columns=()):
    '''Read an SKM network export table (PSS or CKN) to a DataFrame.

    The format: tab-separated (optionally gzipped), a header, no quoting, an empty cell for no
    value, lists joined with ``|`` (as in TAIR's files and GAF: names contain ``,``, e.g.
    AHK2,3,4, and gene symbols ``;``, e.g. PIP1;3).

    Parameters
    ----------
    path : str or pathlib.Path
    list_columns, bool_columns, int_columns : collection of str
        Columns to split into lists (empty entries become None, so lists of different
        columns stay aligned), to read as ``True``/``False``, and as integers.

    Returns
    -------
    pandas.DataFrame
        Of str, list, bool and int values, with None for empty cells.
    '''
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, na_values=[""],
                     quoting=csv.QUOTE_NONE)
    df = df.astype(object).where(df.notna(), None)

    def to_bool(x):
        if x is None:
            return None
        return {"True": True, "False": False}[x]

    for c in df.columns:
        if c in list_columns:
            df[c] = df[c].map(lambda x: [v if v else None for v in x.split("|")] if x is not None else None)
        elif c in bool_columns:
            df[c] = df[c].map(to_bool)
        elif c in int_columns:
            df[c] = df[c].map(lambda x: int(x) if x is not None else None)
    return df


def resolve_nodes(g, nodes, what="nodes"):
    '''Split `nodes` into those in `g` and those not, logging a warning for the missing ones.

    Parameters
    ----------
    g : networkx.Graph
    nodes : node or iterable of nodes
        As for :func:`as_list`.
    what : str
        What the nodes are, for the warning (e.g. ``"sources"``).

    Returns
    -------
    found : list
        The nodes in `g`, in the given order.
    missing : list
        The nodes not in `g`.
    '''
    nodes = as_list(nodes) or []
    found = [n for n in nodes if n in g]
    missing = [n for n in nodes if n not in g]
    if missing:
        shown = ", ".join(map(str, missing[:10])) + (", ..." if len(missing) > 10 else "")
        logger.warning("%d of %d %s not in the graph: %s", len(missing), len(nodes), what, shown)
    return found, missing


def has_value(d, attribute, values):
    '''Whether node (or edge) data `d` has one of `values` in `attribute` (a value or a list).'''
    have = d.get(attribute)
    if have is None:
        return False
    have = have if isinstance(have, (list, tuple, set)) else [have]
    return any(v in have for v in as_list(values))


def find_nodes(g, **attributes):
    '''Nodes whose attributes have the given values.

    A list attribute (e.g. ``all_pathways``) matches if it contains the value; a list of values
    matches any of them. Several attributes must all match.

    Parameters
    ----------
    g : networkx.Graph
    **attributes
        Attribute name -> value or list of values.

    Returns
    -------
    list
        Matching nodes, in graph order.

    Examples
    --------
    >>> import networkx as nx
    >>> g = nx.Graph()
    >>> g.add_node("PP2C[fc00286]", display_label="PP2C", all_pathways=["ABA", "MAPK"])
    >>> g.add_node("PYL[fc00313]", display_label="PYL", all_pathways=["ABA"])
    >>> find_nodes(g, display_label="PP2C")
    ['PP2C[fc00286]']
    >>> find_nodes(g, all_pathways="ABA")
    ['PP2C[fc00286]', 'PYL[fc00313]']
    '''
    return [n for n, d in g.nodes(data=True)
            if all(has_value(d, a, v) for a, v in attributes.items())]


def remove_isolate_nodes(g):
    '''Remove nodes without edges from `g`, in place.

    All nodes without edges are removed, including those that had none to begin with.

    Parameters
    ----------
    g : networkx.Graph

    Returns
    -------
    dict
        Removed node -> ``"isolate"`` (the removal reason, as in the filter functions).
    '''
    isolates = list(nx.isolates(g))
    g.remove_nodes_from(isolates)
    return {n: "isolate" for n in isolates}


def merge_values(attribute, values):
    '''The value to keep for an edge attribute when merging edges.

    Missing values (None) are ignored. The rule, for the other values:

    - all equal (``==``): that value;
    - ``interaction``: ``"unknown-influence"`` if they differ;
    - ``directed``: True if any is True;
    - ``rank``: the lowest (best supported) value;
    - anything else: the first value.

    Parameters
    ----------
    attribute : str
        The attribute name.
    values : list
        One value per merged edge, in a fixed order (e.g. by reaction id).

    Returns
    -------
    value : object
        The value to keep (None if all are None).
    differ : bool
        Whether the values (other than None) differed.

    Examples
    --------
    >>> merge_values("interaction", ["positive-influence", "negative-influence"])
    ('unknown-influence', True)
    >>> merge_values("rank", [2, 0])
    (0, True)
    '''
    values = [v for v in values if v is not None]
    if not values:
        return None, False
    if all(v == values[0] for v in values[1:]):
        return values[0], False
    if attribute == "interaction":
        return "unknown-influence", True
    if attribute == "directed":
        return any(v is True for v in values), True
    if attribute == "rank":
        return min(values), True
    return values[0], True


def download(url, path, provenance=True, **extra):
    '''Download `url` to `path`, compressed or not as the file name says, with a provenance record.

    A name ending in ``.gz`` is saved gzipped, any other name uncompressed: the download is
    decompressed or compressed as needed (gzipped downloads are recognised by their
    ``Content-Type``, ``application/gzip``). The file is written under a temporary name
    and renamed once complete, so an interrupted download leaves no partial file.

    Parameters
    ----------
    url : str
    path : str or pathlib.Path
    provenance : bool
        Write a provenance record next to the file, ``<path>.json`` (default True): the URL,
        the date, the file's sha256, and what the server says about the file: the name it gave
        the download (the SKM web app puts the export date in it) and its ``Last-Modified`` time
        (the time of the export, for files that are not made on request). See
        :func:`write_provenance`.
    **extra
        More fields for the provenance record, e.g. ``reactions=[...]``.

    Returns
    -------
    pathlib.Path
        `path`.
    '''
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    logger.info("Downloading %s to %s", url, path)

    with urlopen(url) as response:
        server_name = response.headers.get_filename()
        last_modified = response.headers.get("Last-Modified")
        gzipped = response.headers.get_content_type() in ("application/gzip", "application/x-gzip")
        want_gzip = path.suffix == ".gz"
        fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".part")
        try:
            with os.fdopen(fd, "wb") as raw:
                if gzipped == want_gzip:
                    shutil.copyfileobj(response, raw)
                elif gzipped:
                    with gzip.GzipFile(fileobj=response) as unzipped:
                        shutil.copyfileobj(unzipped, raw)
                else:
                    with gzip.GzipFile(fileobj=raw, mode="wb") as zipped:
                        shutil.copyfileobj(response, zipped)
            os.replace(tmp, path)
        except BaseException:
            Path(tmp).unlink(missing_ok=True)
            raise
    if provenance:
        write_provenance(path, origin=url, url=url, server_file_name=server_name,
                         server_last_modified=last_modified, **extra)
    return path


def download_if_missing(path, url):
    '''Download `url` to `path` (see :func:`download`) unless the file exists.

    If the file exists and its provenance record says it was downloaded from another URL
    (e.g. production instead of a local SKM web app), a warning is logged; the file is kept.
    '''
    path = Path(path)
    if not path.exists():
        download(url, path)
    else:
        record = read_provenance(path)
        if record and record.get("url") and record["url"] != url:
            logger.warning("%s was downloaded from %s, not %s; delete it to download it again.",
                           path, record["url"], url)
    return path


def provenance_path(path):
    '''The provenance record of a file: ``<path>.json``.'''
    path = Path(path)
    return path.with_name(path.name + ".json")


def write_provenance(path, origin, **extra):
    '''Write a provenance record for a file, ``<path>.json``: where it came from, when, its sha256.

    Written by :func:`download` for every download; call it for files made in other ways (e.g.
    by pss-export from a local database), so that every input of an analysis has a record.

    Parameters
    ----------
    path : str or pathlib.Path
        The file (it must exist).
    origin : str
        Where the file came from, for people: a URL, or e.g. ``"pss-export 0.5.0, public reactions"``.
    **extra
        More fields, e.g. ``reactions=[...]``, ``note="provisional"``. Values must be JSON-serialisable;
        None values are left out.

    Returns
    -------
    dict
        The record: ``file``, ``origin``, ``date`` (UTC, ISO 8601), ``sha256``, ``skm_tools``
        (the version that wrote it) and the `extra` fields.
    '''
    from . import __version__

    path = Path(path)
    sha256 = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            sha256.update(block)
    record = {"file": path.name, "origin": origin,
              "date": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
              "sha256": sha256.hexdigest(), "skm_tools": __version__,
              **{k: v for k, v in extra.items() if v is not None}}
    provenance_path(path).write_text(json.dumps(record, indent=2) + "\n")
    return record


def read_provenance(path):
    '''The provenance record of a file, or None if it has none.

    Looked for, in this order:

    1. ``<path>.json``, the record of :func:`write_provenance` (e.g. of a :func:`download`);
    2. ``provenance[-with-model-fixes].json`` in the same folder, the per-format record of
       pss-export's ``export_to_folder`` up to version 0.5, if it lists the file;
    3. the nearest RO-Crate above the file, ``ro-crate-metadata.json`` (pss-export's
       ``export_to_folder`` since 0.6), if it has an entity for the file.

    The records of pss-export keep their own keys and get those of :func:`write_provenance`
    too, so all kinds can be shown alike: ``file``, ``origin`` (``"pss-export <version>[,
    <database>]"``), ``date`` (the export time), ``sha256`` and ``note``. From an RO-Crate,
    ``file`` is the path within the crate and ``note`` the dataset's
    ``disambiguatingDescription``, ``date`` the end of the export that made the file (of
    several, the one whose results list it) or else the dataset's ``datePublished``; the record
    also has ``crate`` (the crate's metadata file),
    the dataset's ``name``, ``description``, ``version`` and ``license``, the file's
    ``file_description``, ``encodingFormat`` and ``contentSize``, the export's description
    (``export``), and its selection: ``access``, ``species``, ``species_match`` and
    ``reactions`` or ``pathways`` (lists; neither: all of PSS).
    '''
    path = Path(path)
    record = provenance_path(path)
    if record.exists():
        return json.loads(record.read_text())
    suffix = "-with-model-fixes" if path.stem.endswith("-with-model-fixes") else ""
    folder_record = path.with_name(f"provenance{suffix}.json")
    if folder_record.exists():
        data = json.loads(folder_record.read_text())
        entry = next((f for f in data.get("files") or [] if f.get("file") == path.name), None)
        if entry is not None:
            origin = ", ".join(str(data[k]) for k in ("pss_export_version", "database") if data.get(k))
            common = {"file": path.name, "origin": f"pss-export {origin}" if origin else "pss-export",
                      "date": data.get("exported"), "sha256": entry.get("sha256")}
            for k, v in common.items():
                if v is not None:
                    data.setdefault(k, v)
            return data
    return _read_ro_crate_record(path)


RO_CRATE_METADATA = "ro-crate-metadata.json"


def _ids(value):
    '''The @ids of a JSON-LD reference or list of references.'''
    values = value if isinstance(value, list) else [value] if value else []
    return [v["@id"] if isinstance(v, dict) else v for v in values]


def _read_ro_crate_record(path):
    '''The record of a file from the nearest RO-Crate above it (see :func:`read_provenance`).'''
    path = Path(path).resolve()
    crate = next((d / RO_CRATE_METADATA for d in path.parents if (d / RO_CRATE_METADATA).is_file()), None)
    if crate is None:
        return None
    graph = {e.get("@id"): e for e in json.loads(crate.read_text()).get("@graph", [])}
    file_id = path.relative_to(crate.parent).as_posix()
    entity = graph.get(file_id) or next((e for i, e in graph.items() if i and unquote(i) == file_id), None)
    if entity is None:
        return None
    root = graph.get("./", {})
    # the export that made the file (a crate can describe several, e.g. one per species collection);
    # else the only one the dataset mentions
    action = next((e for e in graph.values() if "CreateAction" in _ids(e.get("@type")) and file_id in
                   [unquote(i) for i in _ids(e.get("result"))]), None)
    if action is None:
        mentioned = [graph[i] for i in _ids(root.get("mentions")) if i in graph]
        action = mentioned[0] if len(mentioned) == 1 else {}
    tool = next((graph[i] for i in _ids(action.get("instrument")) if i in graph), {})
    version = tool.get("softwareVersion") or tool.get("version")
    record = {"file": file_id, "origin": " ".join(str(x) for x in (tool.get("name") or "pss-export", version) if x),
              "date": action.get("endTime") or root.get("datePublished"), "sha256": entity.get("sha256"),
              "note": root.get("disambiguatingDescription"), "crate": str(crate), "name": root.get("name"), "description": root.get("description"),
              "version": root.get("version"), "license": next(iter(_ids(root.get("license"))), None),
              "file_description": entity.get("description"), "encodingFormat": entity.get("encodingFormat"),
              "contentSize": entity.get("contentSize"), "export": action.get("description")}
    # the selection: PropertyValues among the export's objects (a single value is not in a list);
    # no reactions or pathways: all of PSS
    for i in _ids(action.get("object")):
        prop = graph.get(i) or {}
        if "PropertyValue" in _ids(prop.get("@type")) and prop.get("name") and prop.get("value") is not None:
            value = prop["value"]
            if prop["name"] in ("reactions", "pathways"):
                value = value if isinstance(value, list) else [value]
            record[prop["name"]] = value
    return {k: v for k, v in record.items() if v is not None}


def contrast_color(color):
    '''The complementary colour of a hex colour (e.g. for a label on that colour).

    Parameters
    ----------
    color : str
        ``"#RRGGBB"``.

    Returns
    -------
    str
        ``"#RRGGBB"``, each channel inverted.

    Examples
    --------
    >>> contrast_color("#000000")
    '#FFFFFF'
    '''
    r, g, b = (int(color[i:i + 2], 16) for i in (1, 3, 5))
    return f"#{255 - r:02X}{255 - g:02X}{255 - b:02X}"


def to_graph_tool(g):
    """Convert a networkx graph to a graph-tool graph (structure only, no attributes).

    For algorithms that are too slow in networkx on CKN-sized graphs. Requires graph-tool
    (https://graph-tool.skewed.de), which is not a dependency of skm-tools. Based on
    https://bbengfort.github.io/2016/06/graph-tool-from-networkx/.

    Parameters
    ----------
    g : networkx.Graph

    Returns
    -------
    gtG : graph_tool.Graph
        With a vertex property ``id`` holding the networkx node id as a string.
    vertices : dict
        networkx node -> graph-tool vertex.
    """
    import graph_tool as gt

    gtG = gt.Graph(directed=g.is_directed())
    # graph-tool vertices are indices: keep the networkx node ids in a property
    gtG.vertex_properties['id'] = gtG.new_vertex_property('string')

    vertices = {}
    for node in g.nodes():
        v = gtG.add_vertex()
        vertices[node] = v
        gtG.vp["id"][v] = str(node)

    for src, dst in g.edges():
        gtG.add_edge(vertices[src], vertices[dst])

    return gtG, vertices
