"""Audited one-sample ID parsing repair, preserving original frozen code/model."""
import argparse
from datetime import datetime, timezone
import importlib.util
from pathlib import Path
import tarfile


def main(root, command):
    # This file is executed directly beside leaves.py; original inference modules
    # are imported from the unchanged, originally frozen code/ on PYTHONPATH.
    from experiments.order_ml.common import read, dump, sha
    from experiments.order_ml import runner, model
    frozen = read(root/'MODEL_FROZEN.json'); runner.verify_root(root)
    runner.verify(frozen['sha256'])
    helper = Path(__file__).with_name('leaves.py')
    spec = importlib.util.spec_from_file_location('order_recovery_leaves', helper)
    leaves = importlib.util.module_from_spec(spec); spec.loader.exec_module(leaves)
    expected = '33cdcd483df7f29102fb3315648aff51cb87bdd68299a2785c816def5e7ff6ff'
    if frozen['model_sha256'] != expected or sha(root/'model/model.joblib') != expected:
        raise ValueError('Recovery must use the originally frozen checkpoint')
    if command == 'run':
        row = read(root/'selection.json')['selected'][35]
        if row['sample'] != '09x30x01x04x18x13x22x08x19x15':
            raise ValueError('Unexpected recovery sample')
        directory = root/'samples'/row['project']; archive = root/'recovery/original_failed_sample'
        if archive.exists() or not (directory/'FAILED').exists() or (directory/'SUCCESS').exists():
            raise ValueError('Preserve original failure; do not overwrite a successful attempt')
        directory.rename(archive)
        def repaired_block(tree, catalog, project=None):
            names, distances = model.tree_distances(tree)
            refs, taxa, queries = leaves.reference_indices(names, catalog, project)
            refs = model.np.array(refs, dtype=int)
            return (distances[model.np.ix_(refs, refs)], model.order_taxa(taxa),
                    distances[model.np.ix_(queries, refs)], [names[i] for i in queries])
        model.block = repaired_block
        dump(root/'RECOVERY.json', {'reason': 'Normalize reference leaf IDs only; preserve raw query orientation IDs',
             'sample': row['sample'], 'index': 35, 'original_failure_preserved': True,
             'checkpoint_sha256': expected, 'model_freeze_sha256': sha(root/'MODEL_FROZEN.json'),
             'thresholds_sha256': sha(root/'model/THRESHOLDS.json'),
             'original_frozen_source_unchanged': True, 'other_99_predictions_reused': True,
             'mixture_truth_not_used_for_repair': True, 'new_threshold_selection': False,
             'repair_source_sha256': {p.name: sha(p) for p in (Path(__file__), helper)},
             'started_utc': datetime.now(timezone.utc).isoformat()})
        runner.run(root, 35)
        runner.verify(frozen['sha256'])
        print('Recovered sample with unchanged model and thresholds', flush=True)
    else:
        repair = read(root/'RECOVERY.json')
        for name, digest in repair['repair_source_sha256'].items():
            if sha(Path(__file__).with_name(name)) != digest:
                raise ValueError('Recovery source changed')
        runner.collect(root)
        audit = read(root/'AUDIT.json'); audit['recovery'] = repair; dump(root/'AUDIT.json', audit)
        (root/'results.tar.gz').rename(root/'recovery/original_collector_archive.tar.gz')
        with tarfile.open(root/'results.tar.gz', 'w:gz') as tar:
            for name in ('PLAN.md', 'REQUEST.json', 'PROTOCOL.json', 'selection.json', 'MODEL_FROZEN.json',
                         'predictions.json', 'TIMINGS.json', 'AUDIT.json', 'PREDICTIONS_COMPLETE', 'model', 'samples', 'logs', 'RECOVERY.json'):
                tar.add(root/name, arcname=name)
            for name in ('recover.py', 'leaves.py', 'original_failed_sample', 'REPAIR_NOTE.md'):
                tar.add(root/'recovery'/name, arcname='recovery/'+name)
        print('All 100 collected with recovery provenance', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('command', choices=('run', 'collect'))
    p.add_argument('--root', type=Path, required=True); a = p.parse_args()
    main(a.root, a.command)
