#!/usr/bin/env python3
"""Freeze and run independent analyses of a completed build."""
import argparse
import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

READ_ONLY_COMMAND = (len(sys.argv) > 1 and
                    ((sys.argv[1] == 'status' and '--verify' not in sys.argv) or
                     (sys.argv[1] == 'submit' and '--dry-run' in sys.argv)))
if __name__ == '__main__' and READ_ONLY_COMMAND:
    sys.dont_write_bytecode = True

import yaml
from analysis_inspection import DEFAULT_INSPECTION_TIMEOUT
from build_products import load_complete
from portable_build import completion_path, input_entries
from sample_identity import select_samples
from common import now, read_tsv, write_json
from configuration import validate_analysis, validate_keys
from layout import run_layout
from dataset import absolute, implementation, inside, load_execution
from dataset_assets import SAFE, digest, link_file, locked, record, verify
from phase_config import deep_merge, execution_config, execution_settings, merge_slurm, read_yaml, validate_slurm, worker_budgets, workflow_jobs, write_profile

TARGETS = ('all','review','alignments','kegg','phylogeny','phylogeny_prepare','taxonomy_check',
           'contrast_pairs','phylogeny_calibrations','timetree')
ANALYSIS_KEYS = {'build','inputs','taxonomy_screen','trait','trait_state_labels','selection','alignment','kegg',
                 'phylogeny','exclude_species','slurm','execution','storage'}


def settings(root, config, build=None):
    root = Path(root).resolve()
    override = read_yaml(config)
    if set(override) - ANALYSIS_KEYS: raise ValueError('unknown analysis settings: ' + ', '.join(sorted(set(override) - ANALYSIS_KEYS)))
    base_config = read_yaml(root / 'config/analysis.yaml')
    cfg = deep_merge(base_config, override)
    cfg.pop('execution', None)
    cfg['slurm'] = merge_slurm(execution_config(base_config), execution_config(override), build=False)
    if 'lineage' in cfg['phylogeny']: raise ValueError('BUSCO lineage belongs to build.yaml')
    if set(cfg['inputs']) - {'species_trait','species_list','fossil_calibration_map','rooting_guide'}:
        raise ValueError('unknown analysis input')
    if 'rooting_guide' in cfg['phylogeny']:
        raise ValueError('set inputs.rooting_guide in the analysis configuration')
    source = inside(root, absolute(root, build or cfg['build']))
    source = inside(root, completion_path(source))
    completed = load_complete(source)
    base = read_yaml(root / 'workflow/pipeline_defaults.yaml')
    from build_screen import decisions
    votes = decisions(completed, cfg.get('taxonomy_screen', {}))
    resolved = deep_merge(base, {k:v for k,v in cfg.items() if k not in {'build','inputs','slurm','taxonomy_screen'}})
    resolved['translation'] = completed['translation']
    resolved['phylogeny']['lineage'] = completed['lineage']
    resolved['odb'].update(ncbi_tax_id=completed['odb']['node'], incremental=False,
                           version=completed['odb']['version'])
    resolved['build_manifest'] = str(source)
    validate_keys(resolved); validate_analysis(resolved)
    threshold = resolved['selection']['completeness_threshold']
    if type(threshold) not in (int,float) or not 0 <= threshold <= 1: raise ValueError('selection.completeness_threshold must be between 0 and 1')
    if threshold < completed.get('completeness_threshold', 0) and completed.get('screened'):
        raise ValueError('lower the build completeness_threshold and reuse the database to map screened samples')
    names = set(completed['products'])
    requested = names
    sample_rows = [dict(p['row'], species=name) for name, p in completed['products'].items()]
    inputs = cfg['inputs']
    guide = inputs.get('rooting_guide')
    if guide is not None and (not isinstance(guide, str) or not guide.strip()):
        raise ValueError('inputs.rooting_guide must be a Newick file path or null')
    if inputs.get('fossil_calibration_map') and resolved['phylogeny']['dating']['calibration_source'] == 'timetree':
        raise ValueError('inputs.fossil_calibration_map requires phylogeny.dating.calibration_source: angiocal')
    resolved['selection']['species_list'] = bool(inputs.get('species_list'))
    if resolved['selection']['species_list']:
        values = absolute(root, inputs['species_list']).read_text().splitlines()
        if not values or len(values) != len(set(values)):
            raise ValueError('species list must contain unique species from the completed build')
        requested = select_samples(sample_rows, values)
    exclusions = resolved['exclude_species']
    if not isinstance(exclusions,list) or any(not isinstance(s,str) for s in exclusions) or len(exclusions) != len(set(exclusions)):
        raise ValueError('exclude_species must contain unique species from the completed build')
    exclusions = select_samples(sample_rows, exclusions)
    requested = requested - exclusions
    report = []
    for name, product in sorted(completed['products'].items()):
        counts = product['counts']
        fraction = (counts['busco_cds_single'] + counts['busco_cds_duplicated']) / counts['busco_cds_total']
        reason = 'exclude_species' if name in exclusions else 'outside_species_list' if name not in requested else 'below_completeness_threshold' if fraction < threshold else ''
        decision = {}
        if votes:
            vote = votes[product['row']['run']]
            decision = dict(sequence_screen=vote['status'], screen_rank=vote['rank'],
                            comparable_loci=vote['comparable_loci'], registered_support=vote['registered_support'])
            if not reason and vote['status'] == 'discordant':
                reason = 'sequence_screen'
                requested.discard(name)
        report.append({'species':name, 'selected':not bool(reason), 'reason':reason,
                       'busco_complete_fraction':fraction, **decision})
    if not any(r['selected'] for r in report): raise ValueError('no species passed analysis selection')
    for key,value in inputs.items():
        if value and not absolute(root,value).is_file(): raise ValueError(f'analysis input missing: {key}: {value}')
    return cfg, resolved, source, completed, sorted(requested), report


def downstream_parent(root, source, completed):
    """Use the local collection name when a database has been copied or renamed."""
    root = Path(root)
    bundle = Path(source).parent
    if bundle.name == 'database' and bundle.parent.parent == root / 'results':
        return bundle.parent / 'downstream'
    build_id = completed['build_id']
    if not isinstance(build_id, str) or not SAFE.fullmatch(build_id):
        raise ValueError('database build ID must be a simple directory name')
    home = root / 'results' / build_id
    existing = home / 'database/manifest.json'
    if existing.is_file() and load_complete(existing)['sha256'] != completed['sha256']:
        raise ValueError('database ID conflicts with local results; copy it under results/<unique-name>/database first')
    if (home / 'build.json').exists() and not existing.is_file():
        raise ValueError('database ID conflicts with an unfinished build; copy it under results/<unique-name>/database first')
    return home / 'downstream'


def prepare(root, name, config, build=None):
    root = Path(root).resolve()
    if not SAFE.fullmatch(name): raise ValueError('analysis name must be a simple directory name')
    cfg, resolved, source, completed, requested, report = settings(root, config, build)
    target = downstream_parent(root, source, completed) / name
    if target.exists(): raise ValueError('downstream name already exists in this collection; resume it or choose a new name')
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix='.prepare-', dir=target.parent))
    try:
        inputs = staging / 'input'
        for entry, relative in input_entries(completed):
            link_file(verify(entry), inputs / relative)
        for key, filename in [('species_trait','species_trait.tsv'), ('fossil_calibration_map','fossil_calibration_map.tsv')]:
            if cfg['inputs'].get(key): shutil.copy2(absolute(root,cfg['inputs'][key]), inputs / filename)
        if cfg['inputs'].get('rooting_guide'):
            shutil.copy2(absolute(root, cfg['inputs']['rooting_guide']), inputs / 'rooting_guide.nwk')
            resolved['phylogeny']['rooting_guide'] = str(target / 'input/rooting_guide.nwk')
        if 'sequence_screen' in report[0] or (resolved['phylogeny']['taxonomy_check']['enabled']
                                              and 'all' in resolved['phylogeny']['trees']):
            from analysis_reports import write_qc_history
            write_qc_history(inputs / 'qc_history.tsv', completed, report)
        # One frozen selection combines the user list and explicit exclusions.
        (inputs / 'species_list.txt').write_text(''.join(s + '\n' for s in requested))
        resolved['selection']['species_list'] = True
        resolved['exclude_species'] = []
        resolved['run_name'] = name
        collection = target.parent.parent.relative_to(root)
        resolved['output_root'] = str(target.relative_to(root))
        resolved['work_root'] = str(collection / 'work/downstream' / name)
        resolved['log_root'] = str(collection / 'logs/downstream' / name)
        resolved['input_root'] = str(target / 'input')
        from analysis_build_index import create_index
        create_index(source, staging / 'build_inputs', completed,
                     {r['species'] for r in report if r['selected']})
        (staging / 'pipeline.yaml').write_text(yaml.safe_dump(resolved, sort_keys=False))
        (staging / 'analysis.yaml').write_text(yaml.safe_dump(cfg, sort_keys=False))
        records = [dict(record(p), path=str(target / p.relative_to(staging))) for p in sorted(staging.rglob('*')) if p.is_file()]
        manifest = {'schema_version':1, 'name':name, 'root':str(root), 'created_at':now(), 'config':cfg,
                    'pipeline':resolved, 'build':record(source), 'files':records, 'implementation':implementation(root), 'selection':report}
        write_json(staging / 'analysis.json', manifest)
        write_json(staging / 'checksums.json', {'analysis.json':record(staging / 'analysis.json')['sha256']})
        os.rename(staging,target)
    finally:
        if staging.exists(): shutil.rmtree(staging)
    return target


def load(path, check_code=False):
    path = Path(path).resolve()
    hashes = json.loads((path / 'checksums.json').read_text())
    if record(path / 'analysis.json')['sha256'] != hashes['analysis.json']: raise ValueError('frozen analysis changed')
    manifest = json.loads((path / 'analysis.json').read_text())
    verify(manifest['build']); load_complete(manifest['build']['path'])
    for entry in manifest['files']: verify(entry)
    if check_code:
        for entry in manifest['implementation']: verify(entry)
    return manifest


def status(path, verify_outputs=False):
    from analysis_status import status as observe
    report = observe(path)
    if verify_outputs:
        manifest = load(path)
        done = Path(path) / 'completed.json'
        if done.exists():
            for entry in json.loads(done.read_text())['files']: verify(entry)
            validate_outputs(Path(path), manifest)
        from storage_management import storage_report
        report['storage'] = storage_report(path, manifest, 'analysis')
        report['verification'] = {'performed': True, 'scope': 'frozen inputs, recorded outputs and native output consistency'}
    return report


def validate_outputs(path, manifest):
    from analysis_status import required_outputs
    from analysis_validation import validate
    from common import existing_product
    pipeline = manifest['pipeline']
    missing = [name for name in required_outputs(pipeline, manifest.get('implementation', []))
               if not existing_product(path / name).is_file()]
    if missing:
        raise ValueError('required analysis outputs are missing: ' + ', '.join(missing))
    return validate(path, exclusions=pipeline.get('exclude_species', []), trait=pipeline.get('trait', 'C4'))


def run(path, target='all', execution=None, local=False, cores=1, mem_mb=8000):
    path = Path(path).resolve()
    manifest = load(path, check_code=True)
    root = Path(manifest['root'])
    validate_analysis(manifest['pipeline'], [target])
    from analysis_validation import check_dependencies
    check_dependencies(manifest['pipeline'], target)
    if not (path / 'build_inputs/index.json').exists():
        from analysis_build_index import create_index
        create_index(manifest['build']['path'], path / 'build_inputs',
                     species={r['species'] for r in manifest['selection'] if r['selected']})
    slurm = load_execution(execution) if execution else manifest['config']['slurm']
    slurm = validate_slurm(slurm, build=False)
    from scheduler import resolve as resolve_scheduler, storage_environment
    if not local:
        slurm = resolve_scheduler(slurm)
    profile = write_profile(path / 'jobs' / (Path(execution).stem if execution else 'local') / 'profile', slurm,
                            root=root, pipeline=path / 'pipeline.yaml', usage=path / 'jobs/storage')
    command = [str(root/'run_pipeline.sh')]
    if local: command += ['--cores',str(cores),'--resources',f'mem_mb={mem_mb}']
    else: command += ['--cluster','--profile',str(profile),'--jobs',str(workflow_jobs(slurm))]
    command += ['--configfile',str(path/'pipeline.yaml')]
    pipeline_env = {**os.environ, 'PHENORADAR_ANALYSIS_PATH': str(path),
                    **storage_environment(path / 'pipeline.yaml', root, path / 'jobs/storage')}
    if not local:
        pipeline_env['PHENORADAR_SCHEDULER'] = slurm['scheduler']
    pipeline_env.pop('PHENORADAR_FROZEN_IMAGE', None)
    if manifest.get('compatible_container_image'):
        pipeline_env['PHENORADAR_FROZEN_IMAGE'] = manifest['compatible_container_image']
    if manifest.get('compatible_launcher'):
        pipeline_env['SNAKEMAKE_BIN'] = str(verify(manifest['compatible_launcher']))
    with locked(path/'.run.lock'):
        from analysis_runtime import RunState
        state = RunState(path, target, execution)
        pipeline_env.update(PHENORADAR_RUN_TOKEN=state.token, PHENORADAR_RUN_STATE=str(state.path))
        try:
            state.phase('computing')
            subprocess.run([*command,'--',target], cwd=root, check=True, env=pipeline_env)
            if target == 'all':
                state.phase('validating')
                output = root / run_layout(manifest['pipeline'])[0]
                validate_outputs(output, manifest)
                state.phase('recording_completion')
                generated = [output / name for name in ('run.json', 'metadata', 'proteins', 'expression', 'orthogroups',
                                                       'kegg', 'phylogeny', 'filtered')]
                files = [p for part in generated for p in ([part] if part.is_file() else sorted(part.rglob('*'))) if p.is_file()]
                write_json(path/'completed.json', {'schema_version':2, 'output_layout':'native',
                           'created_at':now(), 'build':manifest['build'],
                           'run_token':state.token, 'controller_id':state.data['controller_id'],
                           'files':[record(p) for p in files]})
                state.phase('complete')
            else:
                state.phase('target_complete')
        except BaseException as error:
            state.phase('interrupted' if isinstance(error, KeyboardInterrupt) else 'failed',
                        last_error=str(error)[-1600:])
            raise


def submission_guard(path, manifest):
    from analysis_status import submissions
    ids = []
    from scheduler import detect, active_ids, worker_guard
    backend = detect(manifest['config']['slurm'].get('scheduler', 'auto'))
    for receipt, old in submissions(path):
        if old['state'] in {'submitting','unknown'}:
            raise ValueError(f'unresolved submission in {receipt}; inspect the scheduler before retrying')
        if old.get('job_id'): ids.append(str(old['job_id']))
    # Also look for workers of an exited controller, using the existing scoped
    # submission records. Unrelated jobs never block this analysis.
    worker_records = Path(manifest['root']) / '.snakemake/slurm_submissions'
    if backend == 'age':
        if ids and any(identifier.split('_')[0] in ids for identifier in active_ids('age')):
            raise ValueError('analysis still has queued/running jobs')
        worker_guard(manifest['root'], path)
        return
    if ids or worker_records.exists():
        import pwd
        queued = subprocess.check_output(['squeue','--noheader','--user',pwd.getpwuid(os.getuid()).pw_name,'--format=%i'],
                                         text=True, timeout=12).splitlines()
        if any(j.strip().split('_',1)[0] in ids for j in queued):
            raise ValueError('analysis still has queued/running jobs')
        from slurm_submit import check_analysis_submissions
        check_analysis_submissions(worker_records, path, {j.strip() for j in queued})


def preflight(path, target, resources, *, inspection_timeout=DEFAULT_INSPECTION_TIMEOUT):
    manifest = load(path, check_code=True)
    validate_analysis(manifest['pipeline'], [target])
    from analysis_validation import check_dependencies
    check_dependencies(manifest['pipeline'], target)
    slurm = execution_settings(manifest['config']['slurm'], resources, build=False)
    from scheduler import resolve as resolve_scheduler
    slurm = resolve_scheduler(slurm)
    worker_budgets(slurm)
    submission_guard(path, manifest)
    from analysis_inspection import inspect_workflow
    pending = inspect_workflow(manifest, slurm, target, timeout=inspection_timeout)
    return manifest, slurm, pending


def print_pending(pending, target):
    qualifier = 'currently known ' if pending['partial'] else ''
    print(f"Pending: {pending['workflow_steps']} {qualifier}workflow steps; "
          f"{pending['worker_jobs']} worker jobs (controller excluded)")
    for rule, count in sorted(pending['pending'].items()):
        print(f'  {rule}: {count}')
    print('Reusable workflow steps: ' + str(sum(pending['reused'].values())))
    if pending['reasons']:
        print('Reasons: ' + ', '.join(f'{key}={count}' for key, count in sorted(pending['reasons'].items())))
    for item in [item for item in pending['examples'] if set(item['reasons']) - {'missing_output', 'updated_input'}][:3]:
        print(f"  Rerun: {item['rule']} ({', '.join(item['reasons'])}): " + ', '.join(item['outputs']))
    if pending['partial']:
        print('Counts are partial until these checkpoints finish: ' + ', '.join(pending['pending_checkpoints']))
    if target == 'all':
        print('After workflow steps: validate native outputs and record whole-analysis completion.')


def submit(path, target='all', dry_run=False, resources=None, *, inspection_timeout=DEFAULT_INSPECTION_TIMEOUT):
    from contextlib import nullcontext
    from scheduler import batch_command, parse_id, storage_prefix
    path = Path(path).resolve()
    # Preview never creates locks, profiles, scripts, receipts, or cache files.
    # The real submission holds the lock across the same checks and sbatch.
    jobs = path/'jobs'
    with nullcontext() if dry_run else locked(jobs/'.submit.lock'):
        manifest, slurm, pending = preflight(path, target, resources, inspection_timeout=inspection_timeout)
        print_pending(pending, target)
        number = 1 + max([int(p.name.split('_')[1].split('.')[0]) for p in jobs.glob('submission_*.resources.json')] + [0])
        execution = jobs/f'submission_{number:04d}.resources.json'
        script = jobs/f'{number:04d}_analysis.sh'
        invocation = [sys.executable,str(Path(manifest['root'])/'workflow/scripts/analysis.py'),'run','--analysis',str(path),
                      '--target',target,'--execution',str(execution)]
        job = slurm['stages']['controller']
        cmd = batch_command(slurm, job, manifest['root'], manifest['name'],
                            f'{jobs}/logs/{number:04d}_%j.out', f'{jobs}/logs/{number:04d}_%j.err', script=script)
        if dry_run:
            print(shlex.join(cmd)); return cmd
        submission_guard(path, manifest)  # Catch jobs appearing during DAG inspection.
        (jobs/'logs').mkdir(parents=True, exist_ok=True)
        write_json(execution, {'slurm':slurm,'sha256':digest(slurm)})
        prefix = storage_prefix(path / 'pipeline.yaml', manifest['root'], jobs / 'storage', 'analysis')
        script.write_text('#!/usr/bin/env bash\nset -euo pipefail\nexport PHENORADAR_SCHEDULER=' + slurm['scheduler'] + '\nexec ' + shlex.join([*prefix, *invocation]) + '\n')
        script.chmod(0o755)
        receipt = jobs/f'submission_{number:04d}.json'
        result = {'created_at':now(),'target':target,'command':cmd,'resources':record(execution),
                  'plan':pending, 'state':'submitting','job_id':None, 'scheduler': slurm['scheduler']}
        write_json(receipt,result)
        try: identifier = parse_id(subprocess.check_output(cmd,text=True), slurm['scheduler'])
        except (OSError, ValueError, subprocess.SubprocessError) as error:
            # A failed RPC can still have reached Slurm. Preserve ambiguity;
            # subsequent submissions must reconcile the receipt first.
            result['state'] = 'unknown' if not isinstance(error, OSError) else 'rejected'
            write_json(receipt,result); raise
        if not identifier.isdigit():
            result['state']='unknown'; write_json(receipt,result); raise ValueError('unrecognized sbatch result; inspect queue before retrying')
        result.update(state='submitted',job_id=identifier); write_json(receipt,result)
        return cmd


def submit_named(root, name, config=None, build=None, target='all', dry_run=False, resources=None, *,
                 inspection_timeout=DEFAULT_INSPECTION_TIMEOUT):
    """Save conditions once, then submit the same frozen downstream run on retries."""
    root = Path(root).resolve()
    if not isinstance(name, str) or not SAFE.fullmatch(name):
        raise ValueError('submit requires --name with a simple downstream name, or --analysis with an existing path')
    config = absolute(root, config or 'config/analysis.yaml')
    if build is None:
        cfg = deep_merge(read_yaml(root / 'config/analysis.yaml'), read_yaml(config))
        build = cfg['build']
    source = inside(root, completion_path(inside(root, absolute(root, build))))
    completed = load_complete(source, verify_files=False)
    path = downstream_parent(root, source, completed) / name
    from contextlib import nullcontext
    with nullcontext() if dry_run else locked(path.parent / f'.{name}.prepare.lock'):
        if path.exists():
            if not (path / 'analysis.json').is_file():
                raise ValueError(f'existing path is not a prepared downstream run: {path}; choose a new name')
            saved = json.loads((path / 'analysis.json').read_text())
            if saved['build']['sha256'] != record(source)['sha256']:
                raise ValueError('saved downstream run uses a different database; choose a new name')
            print(f'Using saved downstream conditions: {path}. Source edits require a new name.', flush=True)
        else:
            if dry_run:
                cfg, resolved, _, _, _, report = settings(root, config, source)
                validate_analysis(resolved, [target])
                slurm = execution_settings(cfg['slurm'], absolute(root, resources) if resources else None, build=False)
                worker_budgets(slurm)
                print(f'New downstream preview: {path}')
                print(f"Samples: {sum(row['selected'] for row in report)} selected; target: {target}")
                print('Pending job counts: not yet available; inputs have not been prepared.')
                print('submit will save these conditions, inspect the workflow, then submit. No files were created.')
                return []
            path = prepare(root, name, config, source)
            print(f'Prepared downstream conditions: {path}', flush=True)
    return submit(path, target, dry_run, absolute(root, resources) if resources else None,
                  inspection_timeout=inspection_timeout)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest='command',required=True)
    for name in ('plan','prepare'):
        p=sub.add_parser(name); p.add_argument('--root',default='.'); p.add_argument('--config',default='config/analysis.yaml'); p.add_argument('--build')
        if name=='prepare': p.add_argument('--name',required=True)
        if name=='plan':
            p.add_argument('--outdir',default='reports/analysis/plan',help='Directory for plan.tsv and excluded.tsv (default: reports/analysis/plan)')
            p.add_argument('--json',action='store_true',help='Print the detailed selection as JSON instead of a summary')
    for name in ('status','cleanup','submit','run'):
        p=sub.add_parser(name); p.add_argument('--analysis',required=name != 'submit',help='Path to an already prepared downstream run')
        if name in {'submit','run'}: p.add_argument('--target',choices=TARGETS,default='all')
        if name=='cleanup': p.add_argument('--apply',action='store_true',help='Delete verified successful scratch; default is preview')
        if name=='status':
            p.add_argument('--verify',action='store_true',help='Also verify frozen inputs, recorded output checksums and native output consistency (can be expensive)')
            p.add_argument('--json',action='store_true',help='Print JSON (also the default when stdout is redirected)')
        if name=='submit':
            p.add_argument('--root',default='.'); p.add_argument('--config'); p.add_argument('--build')
            p.add_argument('--name',help='Downstream condition name'); p.add_argument('--dry-run',action='store_true'); p.add_argument('--resources')
            p.add_argument('--inspection-timeout', type=int, default=DEFAULT_INSPECTION_TIMEOUT, metavar='SECONDS',
                           help='Maximum seconds for pending-work inspection (default: %(default)s)')
        if name=='run':
            p.add_argument('--execution'); p.add_argument('--local',action='store_true'); p.add_argument('--cores',type=int,default=1); p.add_argument('--mem-mb',type=int,default=8000)
    args=parser.parse_args()
    if args.command in {'plan','prepare'}:
        root=Path(args.root).resolve(); config=absolute(root,args.config)
        if args.command=='plan':
            from analysis_reports import print_plan, write_plan
            cfg, resolved, _, _, _, report = settings(root,config,args.build)
            directory = absolute(root,args.outdir)
            write_plan(report,directory)
            if args.json: print(json.dumps(report,indent=2))
            else: print_plan(report,resolved,absolute(root,args.build or cfg['build']),config,directory)
        else: print(prepare(root,args.name,config,args.build))
    elif args.command=='status':
        report = status(args.analysis, args.verify)
        if args.json or not sys.stdout.isatty(): print(json.dumps(report,indent=2))
        else:
            from analysis_status import print_status
            print_status(report)
    elif args.command=='cleanup':
        from storage_management import run_storage
        report = run_storage(args.analysis, 'analysis', inspect=True, apply=args.apply)
        print(json.dumps(report,indent=2))
        if report['state'] == 'pending': sys.exit(1)
    elif args.command=='submit':
        if args.inspection_timeout < 1:
            parser.error('--inspection-timeout must be a positive integer in seconds')
        if args.analysis:
            if any(value is not None for value in (args.name,args.config,args.build)):
                parser.error('--analysis cannot be combined with --name, --config, or --build; use --resources for retry resources')
            submit(absolute(args.root,args.analysis),args.target,args.dry_run,
                   absolute(args.root,args.resources) if args.resources else None,
                   inspection_timeout=args.inspection_timeout)
        else:
            submit_named(args.root,args.name,args.config,args.build,args.target,args.dry_run,args.resources,
                         inspection_timeout=args.inspection_timeout)
    else: run(args.analysis,args.target,args.execution,args.local,args.cores,args.mem_mb)


if __name__=='__main__':
    try:
        if READ_ONLY_COMMAND:
            main()
        else:
            from verification_cache import verification_cache
            with verification_cache(Path(__file__).resolve().parents[2] / '.cache/verification.sqlite'):
                main()
    except (ValueError,OSError,subprocess.SubprocessError) as error:
        print(f'analysis: {error}',file=sys.stderr); sys.exit(1)
