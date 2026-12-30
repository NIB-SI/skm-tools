'''URLs for downloading networks from skm.nib.si (or another SKM web app), and the default local file names.

The default file names are the names the browser gives the downloads, without the parts
that change between exports (the export date of PSS, the version of the translations).

The constants are the URLs on skm.nib.si; the functions build the same URLs for any SKM web
app (`base_url`, e.g. a local one at ``http://localhost:5000``), and PSS URLs for a selection
of reactions or pathways. :func:`pss_explorer_url` links to the PSS Explorer.
'''

from urllib.parse import urlencode

SKM_URL = 'https://skm.nib.si'
'''The production SKM web app.'''

# CKN v2.1, the default CKN of the web app (not on production until its next deploy, as of 2026-11-26)
CKN_VERSION = 'v2.1-2026.10'
CKN_EDGE_URL = f'{SKM_URL}/downloads/ckn/{CKN_VERSION}/edges'
CKN_NODE_URL = f'{SKM_URL}/downloads/ckn/{CKN_VERSION}/nodes'
CKN_EDGE_FILE = f'AtCKN-{CKN_VERSION}.tsv.gz'
CKN_NODE_FILE = f'AtCKN-{CKN_VERSION}_node-annot.tsv.gz'

# PSS network exports (pss-export), public, live version: /pss/<access>/<release>/<format>/<file>,
# gene networks /pss/<access>/<release>/gene-network/<species>/<file>
# (not on skm.nib.si until the web app's next deploy, as of 2026-11-26; old PSS download URLs then redirect)
_PSS = f'{SKM_URL}/downloads/pss/public/live'
PSS_REACTION_GRAPH_EDGE_URL = f'{_PSS}/reaction-graph/edges'
PSS_REACTION_GRAPH_NODE_URL = f'{_PSS}/reaction-graph/nodes'
PSS_INTERACTION_NETWORK_EDGE_URL = f'{_PSS}/interaction-network/edges'
PSS_INTERACTION_NETWORK_NODE_URL = f'{_PSS}/interaction-network/nodes'
PSS_GENE_NETWORK_EDGE_URL = _PSS + '/gene-network/{}/edges'
PSS_GENE_NETWORK_NODE_URL = _PSS + '/gene-network/{}/nodes'
PSS_REACTION_GRAPH_EDGE_FILE = 'pss-public-reaction-graph-edges.tsv'
PSS_REACTION_GRAPH_NODE_FILE = 'pss-public-reaction-graph-nodes.tsv'
PSS_INTERACTION_NETWORK_EDGE_FILE = 'pss-public-interaction-network-edges.tsv'
PSS_INTERACTION_NETWORK_NODE_FILE = 'pss-public-interaction-network-nodes.tsv'
PSS_GENE_NETWORK_EDGE_FILE = 'pss-public-gene-network-{}-edges.tsv'
PSS_GENE_NETWORK_NODE_FILE = 'pss-public-gene-network-{}-nodes.tsv'

# Translation files, e.g. https://skm.nib.si/downloads/translations/stu
GENE_TRANSLATION_URL = f'{SKM_URL}/downloads/translations/{{}}'
GENE_TRANSLATION_FILE = 'translation_ath_to_{}.tsv.gz'

MODEL_FIXES_SUFFIX = '-with-model-fixes'
'''Added to a PSS file name for the model-fixes variant of a model export (as the web app names it).'''


def _base(base_url):
    return (base_url or SKM_URL).rstrip('/')


def pss_url(format, file, base_url=SKM_URL, access='public', release='live', species=None,
            model_fixes=False, reactions=None, pathways=None):
    '''The download URL of a PSS export file, on skm.nib.si or another SKM web app.

    The web app's scheme is ``<base_url>/downloads/pss/<access>/<release>/<format>/<file>``, with
    ``/<species>`` before the file for the gene networks. Live downloads can be limited to a
    selection of reactions or pathways, which the web app exports on request.

    Parameters
    ----------
    format : str
        The pss-export format, e.g. ``"interaction-network"``, ``"gene-network"``, ``"sbml"``,
        ``"tabularqual"``.
    file : str
        The file of the format, e.g. ``"edges"``, ``"nodes"``, ``"model"``.
    base_url : str
        The SKM web app (default skm.nib.si), e.g. ``"http://localhost:5000"``.
    access : str
        ``"public"`` (default) or ``"restricted"``.
    release : str
        ``"live"`` (default) or a frozen release, e.g. ``"v1.1.0"``.
    species : str, optional
        Species code, for the gene networks only.
    model_fixes : bool
        The model-fixes variant of a model export (``<file>-with-model-fixes``).
    reactions, pathways : str or iterable of str, optional
        Limit the export to these reaction ids or pathways (live release only). Reactions
        win if both are given, as in the web app.

    Returns
    -------
    str

    Examples
    --------
    >>> pss_url("interaction-network", "edges")
    'https://skm.nib.si/downloads/pss/public/live/interaction-network/edges'
    >>> pss_url("tabularqual", "model", base_url="http://localhost:5000", model_fixes=True,
    ...         reactions=["rx00474", "rx00475"])
    'http://localhost:5000/downloads/pss/public/live/tabularqual/model-with-model-fixes?reactions=rx00474%7Crx00475'
    '''
    parts = [_base(base_url), 'downloads', 'pss', access, release, format]
    if species:
        parts.append(species)
    parts.append(file + (MODEL_FIXES_SUFFIX if model_fixes else ''))
    url = '/'.join(parts)
    selection = {}
    if reactions:
        selection['reactions'] = '|'.join([reactions] if isinstance(reactions, str) else reactions)
    elif pathways:
        selection['pathways'] = '|'.join([pathways] if isinstance(pathways, str) else pathways)
    return url + ('?' + urlencode(selection) if selection else '')


def ckn_url(part, version=CKN_VERSION, base_url=SKM_URL):
    '''The download URL of a CKN file: `part` ``"edges"`` or ``"nodes"``.

    >>> ckn_url("edges", base_url="http://localhost:5000")
    'http://localhost:5000/downloads/ckn/v2.1-2026.10/edges'
    '''
    return f'{_base(base_url)}/downloads/ckn/{version}/{part}'


def translation_url(species, base_url=SKM_URL):
    '''The download URL of the translation table from Arabidopsis to `species`.

    >>> translation_url("stu")
    'https://skm.nib.si/downloads/translations/stu'
    '''
    return f'{_base(base_url)}/downloads/translations/{species}'


PSS_EXPLORER_MAX_IDS = 20
'''The most nodes, reactions and clusters the PSS Explorer searches for at once (the web app's graph API).'''


def pss_explorer_url(reactions=None, clusters=None, nodes=None, base_url=SKM_URL, neighbourhood=True,
                     directed=False):
    '''A link to the PSS Explorer (``<base_url>/biomine/``) showing some reactions, functional
    clusters or nodes.

    With `neighbourhood` (default), the Explorer shows their neighbourhood: for reactions, just
    those reactions with their participants. Otherwise it shows the shortest paths between them.

    Parameters
    ----------
    reactions : str or iterable of str, optional
        Reaction ids, e.g. ``"rx00474"``.
    clusters : str or iterable of str, optional
        Functional cluster ids, e.g. ``"fc00313"``.
    nodes : str or iterable of str, optional
        Node names (as in the Explorer's search box).
    base_url : str
        The SKM web app (default skm.nib.si), e.g. ``"http://localhost:5000"``.
    neighbourhood : bool
        Force a neighbourhood search (default True).
    directed : bool
        Directed search (default False).

    Raises
    ------
    ValueError
        For more than :data:`PSS_EXPLORER_MAX_IDS` ids in all, which the Explorer refuses, or none.

    Examples
    --------
    >>> pss_explorer_url(["rx00474", "rx00475"])
    'https://skm.nib.si/biomine/?force_neighbourhood=true&reaction_id=rx00474&reaction_id=rx00475'
    '''
    def ids(x):
        return [] if x is None else [x] if isinstance(x, str) else list(x)

    query = [(key, v) for key, values in (("reaction_id", reactions), ("functional_cluster_id", clusters),
                                          ("node", nodes)) for v in ids(values)]
    if not query:
        raise ValueError("No reactions, clusters or nodes given")
    if len(query) > PSS_EXPLORER_MAX_IDS:
        raise ValueError(f"The PSS Explorer takes at most {PSS_EXPLORER_MAX_IDS} ids, not {len(query)}: "
                         "split them over several links")
    flags = [("directed_search", "true")] * directed + [("force_neighbourhood", "true")] * neighbourhood
    return f'{_base(base_url)}/biomine/?{urlencode(flags + query)}'
