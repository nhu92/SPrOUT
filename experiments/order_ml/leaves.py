"""Reference ID normalization must not conflate distinct raw query leaves."""


def reference_indices(names, catalog, project=None):
    normalized = {}
    queries = []
    for i, name in enumerate(names):
        if project and project in name:
            queries.append(i)
            continue
        key = name.strip("'").removeprefix('_R_')
        if key in normalized:
            raise ValueError('Duplicate normalized reference leaf IDs: '+key)
        normalized[key] = i
    refs, taxa = [], []
    for species, rec in sorted(catalog.items()):
        if rec['name'] not in normalized:
            raise ValueError('Frozen eligible reference missing: '+rec['name'])
        refs.append(normalized[rec['name']])
        taxa.append((rec['order'], '', species))
    if project and not queries:
        raise ValueError('No mixture query leaves')
    return refs, taxa, queries
