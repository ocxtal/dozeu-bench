"""Build chromosome vg-map indexes serially from all original haplotypes.

Keep the original downloaded BGZF, complete topology, and path metadata. Each
chromosome uses a paired XG/GCSA/LCP with the GBWT's node IDs. Measure GCSA
prefix-doubling growth before admitting a full build; preserve measurements and
continue to the next chromosome if resources are insufficient.
"""
import argparse
import datetime
import fcntl
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import time

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'data/hprc-release2'
OUT = BASE / 'map-index/haplotype-aware'
D = BASE / 'diagnostics'
VG = str(ROOT / 'bin/vg')
MANIFEST = json.loads((BASE / 'map-index/chromosomes/manifest.json').read_text())
ENV = dict(os.environ, OMP_NUM_THREADS='8')
OUT.mkdir(exist_ok=True)
os.sched_setaffinity(0, set(range(8)))
CURRENT = None

def available():
    return int(next(line.split()[1] for line in Path('/proc/meminfo').read_text().splitlines() if line.startswith('MemAvailable:'))) * 1024

def stop_group(process):
    os.killpg(process.pid, signal.SIGTERM)
    try:
        process.wait(timeout=10)
    except subprocess.TimeoutExpired:
        os.killpg(process.pid, signal.SIGKILL)
        process.wait()

def clear_disposable_files(name):
    scratch = Path('/tmp/dozeu-hprc2-haplotype-aware') / name
    candidates = list(scratch.glob('gcsa_*')) + list(OUT.glob(f'{name}.k*.graph'))
    ledger = []
    for path in candidates:
        if path.is_file():
            ledger.append(dict(path=str(path), bytes=path.stat().st_size))
            path.unlink()
    if ledger:
        (OUT / f'{name}.scratch-cleanup.json').write_text(json.dumps(ledger, indent=2) + '\n')

def complete():
    records = {}
    for b in MANIFEST:
        name = b['name']
        if (OUT / f'{name}.COMPLETE').exists():
            records[name] = dict(prefix=str(OUT / name), haplotype_aware=True)
        elif (BASE / f'map-index/chromosomes/{name}.COMPLETE').exists():
            records[name] = dict(prefix=str(BASE / f'map-index/chromosomes/{name}'), haplotype_aware=False)
    return records

def state(stage, **extra):
    indexes = complete()
    record = dict(phase='building_haplotype_aware_indexes', stage=stage, chromosome=CURRENT,
                  controller_pid=os.getpid(), cpu_affinity=sorted(os.sched_getaffinity(0)), threads=8,
                  updated_at_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                  completed_blocks=len(indexes), haplotype_aware_completed=sum(x['haplotype_aware'] for x in indexes.values()),
                  total_blocks=len(MANIFEST), active_indexes=indexes, **extra)
    temp = BASE / 'map-index/serial-state.tmp'
    temp.write_text(json.dumps(record, indent=2) + '\n')
    temp.replace(BASE / 'map-index/serial-state.json')
    print(json.dumps({k:v for k,v in record.items() if k != 'active_indexes'}), flush=True)

def run(stage, command, output=None):
    state(stage, command=list(map(str, command)))
    with (OUT / f'{CURRENT}.{stage}.log').open('ab') as log:
        log.write((json.dumps(list(map(str, command))) + '\n').encode()); log.flush()
        part = Path(str(output) + '.part') if output else None
        dest = part.open('wb') if part else log
        process = subprocess.Popen(['/usr/bin/time', '-v', *map(str, command)], stdout=dest,
                                   stderr=log, env=ENV, start_new_session=True)
        try:
            with (OUT / f'{CURRENT}.{stage}.memory.jsonl').open('a') as telemetry:
                while process.poll() is None:
                    rss = 0
                    for proc in Path('/proc').iterdir():
                        if not proc.name.isdigit():
                            continue
                        try:
                            fields = (proc / 'stat').read_text().rsplit(')', 1)[1].split()
                            if int(fields[2]) == process.pid:
                                rss += int(fields[21]) * os.sysconf('SC_PAGE_SIZE')
                        except (FileNotFoundError, ProcessLookupError):
                            pass
                    free = available()
                    telemetry.write(json.dumps(dict(time=time.time(), rss_bytes=rss, available_bytes=free)) + '\n'); telemetry.flush()
                    if free < 12 * 1024**3:
                        stop_group(process)
                        raise RuntimeError(f'Available RAM below 12 GiB during {stage}; RSS={rss/1024**3:.2f} GiB')
                    if shutil.disk_usage(ENV['TMPDIR']).free < 30 * 1024**3:
                        stop_group(process)
                        raise RuntimeError(f'Scratch space below 30 GiB during {stage}')
                    time.sleep(0.25)
            if process.returncode:
                raise subprocess.CalledProcessError(process.returncode, command)
        finally:
            if part:
                dest.close()
        if part:
            assert part.stat().st_size, stage
            part.replace(output)

def build(block, preferred_window):
    global CURRENT
    CURRENT = block['name']; prefix = OUT / CURRENT
    if Path(str(prefix) + '.COMPLETE').exists():
        return
    scratch = Path('/tmp/dozeu-hprc2-haplotype-aware') / CURRENT
    scratch.mkdir(parents=True, exist_ok=True)
    ENV['TMPDIR'] = str(scratch)
    raw = D / f'{CURRENT}.all-paths.gfa'
    extraction = raw.with_suffix('.extraction.json')
    gbz = Path(str(prefix) + '.gbz'); gbwt = Path(str(prefix) + '.gbwt')
    translation = Path(str(prefix) + '.translation.tsv')
    if not Path(str(prefix) + '.gbz.COMPLETE').exists():
        if not raw.exists():
            run('extract', ['python3', ROOT / 'scripts/index/extract_hprc2_bgzf.py', CURRENT, '--output', raw])
        run('gbwt-build', [VG, 'gbwt', '-G', raw, '--max-node', '32', '--num-jobs', '1', '--buffer-size', '50',
                           '--translation', translation, '-g', gbz, '-d', scratch, '-p'])
        Path(str(prefix) + '.gbz.COMPLETE').write_text('GBZ construction exited successfully\n')
    assert extraction.exists(), 'Missing original GFA extraction provenance'
    provenance = json.loads(extraction.read_text())
    if not gbwt.exists() or not gbwt.stat().st_size:
        run('gbwt-extract', [VG, 'gbwt', '-Z', gbz, '-o', gbwt, '-M', '-p'])
    graph = Path(str(prefix) + '.packed'); xg = Path(str(prefix) + '.xg')
    topology_gfa = Path(str(prefix) + '.topology.gfa')
    if not graph.exists():
        if not topology_gfa.exists():
            run('translate', ['python3', ROOT / 'scripts/index/translate_hprc2_topology.py', block['gfa'], translation, topology_gfa])
        run('import', [VG, 'convert', '-g', '-p', '-t', '8', topology_gfa], graph)
    if not xg.exists():
        run('xg', [VG, 'convert', '-x', '-t', '8', graph], xg)
    run('topology-stats', [VG, 'stats', '-z', '-l', '-p', '8', xg])
    counts = json.loads(topology_gfa.with_suffix('.topology.json').read_text())
    expected_edges = block['edges'] + counts['nodes'] - block['nodes']
    assert counts['edges'] == expected_edges
    actual = {}
    for line in (OUT / f'{CURRENT}.topology-stats.log').read_text().splitlines():
        fields = line.split()
        if len(fields) == 2 and fields[0] in {'nodes', 'edges', 'length'}:
            actual[fields[0]] = int(fields[1])
    assert actual == dict(nodes=counts['nodes'], edges=counts['edges'], length=counts['bases']), actual
    # The raw W records are reproducible from the retained original BGZF; the
    # GBWT/GBZ and extraction hash retain their compressed representation.
    raw.unlink(missing_ok=True)
    selected = None
    # 256 covers one complete GCSA context; 512 covers two adjacent contexts
    # so unfolding also constrains combinations across nearby pruned regions.
    windows = [256, 512] if preferred_window == 256 else [24, 256, 512]
    forecasts = []
    for window in windows:
        stem = OUT / f'{CURRENT}.k{window}'
        pruned = Path(str(stem) + '.packed'); mapping = Path(str(stem) + '.mapping')
        if not pruned.exists():
            run(f'k{window}-prune', [VG, 'prune', '-u', '-g', gbwt, '-m', mapping, '-k', str(window),
                                    '-e', '3', '-s', '33', '-M', '32', '-t', '8', '-p', graph], pruned)
        paths_verified = Path(str(stem) + '.paths.verified.json')
        if not paths_verified.exists():
            run(f'k{window}-verify-paths', [ROOT / 'bin/verify-hprc2-haplotypes', graph, gbwt, pruned, mapping], paths_verified)
        assert json.loads(paths_verified.read_text())['failed_paths'] == 0
        kmers = Path(str(stem) + '.graph')
        if not kmers.exists():
            run(f'k{window}-kmers', [VG, 'kmers', '-B', '-k', '16', '-t', '8', pruned], kmers)
        growth = Path(str(stem) + '.growth.jsonl')
        physical_budget = max(1, int(available() / 1024**3) - 24)
        scratch_budget = max(1, int(shutil.disk_usage(scratch).free / 1024**3) - 80)
        # Construct intermediate generations up to the host's measured budget,
        # while forecasting the final generation without materializing it.
        run(f'k{window}-growth', [ROOT / 'bin/gcsa-growth-probe', kmers, scratch, '3', str(physical_budget), str(scratch_budget)], growth)
        rows = [json.loads(line) for line in growth.read_text().splitlines()]
        forecasts.append(dict(pruning_window=window, steps=rows, physical_array_budget_gib=physical_budget,
                              last_forecast_array_lower_bound_bytes=rows[-1]['largest_next_file_bytes'],
                              last_forecast_scratch_lower_bound_bytes=rows[-1]['predicted_old_and_new_disk_bytes']))
        next_max = max(r['largest_next_file_bytes'] for r in rows)
        if rows[-1]['to_length'] == 256 and next_max < physical_budget * 1024**3:
            selected = stem, mapping, window, scratch_budget
            break
        state('growth_exceeds_host_budget', forecasts=forecasts)
        # Keep measurements and pruned topology; regenerate disposable kmers if needed.
        kmers.unlink(missing_ok=True)
    if selected is None:
        Path(str(prefix) + '.RESOURCE_REQUIRED.json').write_text(json.dumps(dict(chromosome=CURRENT, forecasts=forecasts), indent=2) + '\n')
        return
    stem, mapping, window, scratch_budget = selected
    gcsa = Path(str(prefix) + '.gcsa')
    verified = Path(str(prefix) + '.gcsa.verified')
    if not verified.exists():
        run('gcsa', [ROOT / 'bin/gcsa-build-diagnostics', '-d', '4', '-m', mapping, '-l', str(scratch_budget),
                     '-T', '8', '-V', '3', '-v', '-D', scratch, '-o', prefix, stem])
        log = (OUT / f'{CURRENT}.gcsa.log').read_text()
        assert 'Index verification complete' in log and 'Index verification failed' not in log, 'GCSA input-kmer verification failed'
        # Upstream build_gcsa writes BASE.lcp; vg map loads BASE.gcsa.lcp.
        Path(str(prefix) + '.lcp').replace(Path(str(gcsa) + '.lcp'))
        assert gcsa.stat().st_size and Path(str(gcsa) + '.lcp').stat().st_size
        verified.write_text('All input kmer queries and LCP verification passed\n')
    samples = subprocess.check_output([VG, 'gbwt', '-S', '-L', gbwt], text=True, env=ENV).splitlines()
    refs = subprocess.check_output([VG, 'paths', '-L', '-x', xg], text=True, env=ENV).splitlines()
    reference = next((p for p in refs if p.startswith('GRCh38#0#')), refs[0])
    chosen_samples = [s for s in ['HG00097', 'HG00099', 'HG00733', 'NA19240'] if s in samples]
    if not chosen_samples:
        chosen_samples = [s for s in samples if s not in {'GRCh38', 'CHM13'}][:4]
    tests = [('reference', ['-P', reference])] + [(s, ['-g', str(gbwt), '-m', s]) for s in chosen_samples]
    result = dict(chromosome=CURRENT, sample_haplotype_pairs=provenance['sample_haplotype_pairs'],
                  W_records=provenance['records']['W'], source_topology_sha256=provenance['topology_sha256'],
                  graph_topology=actual, pruning_window=window, gcsa_maximum_path_length=256, tests=[])
    for label, options in tests:
        reads = OUT / f'{CURRENT}.{label}.reads.txt'
        alignments = OUT / f'{CURRENT}.{label}.map.jsonl'
        run(f'sim-{label}', [VG, 'sim', '-x', xg, *options, '-n', '200', '-l', '150', '-s', '42', '--max-tries', '100000'], reads)
        run(f'map-{label}', [VG, 'map', '-x', xg, '-g', gcsa, '-T', reads, '-t', '8', '-j'], alignments)
        records = [json.loads(line) for line in alignments.read_text().splitlines()]
        result['tests'].append(dict(sample=label, reads=len(records), mapped=sum(bool(r.get('path', {}).get('mapping')) for r in records),
                                    perfect_identity=sum(r.get('identity') == 1 for r in records)))
        assert len(records) == 200 and all(r.get('path', {}).get('mapping') for r in records), result['tests'][-1]
    Path(str(prefix) + '.COMPLETE').write_text(json.dumps(result, indent=2) + '\n')
    for suffix in ['ERROR.json', 'RESOURCE_REQUIRED.json']:
        Path(str(prefix) + '.' + suffix).unlink(missing_ok=True)
    Path(str(stem) + '.graph').unlink(missing_ok=True)
    state('chromosome_complete', result=result)

def main():
    # Keep a second invocation from creating another eight-thread build.
    queue_lock = (OUT / 'queue.lock').open('a')
    try:
        fcntl.flock(queue_lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        raise SystemExit('An indexing controller is already running')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--wait-for-pilot', action='store_true')
    ap.add_argument('--chromosomes', default='')
    args = ap.parse_args()
    preferred_window = 24
    if args.wait_for_pilot:
        state('waiting_for_chr21_pilot')
        while not (OUT / 'chr21.COMPLETE').exists():
            try:
                record = json.loads((D / 'phased-pilot-state.json').read_text())
            except json.JSONDecodeError:
                time.sleep(1)
                continue
            if record.get('stage') in {'error_needs_analysis', 'growth_requires_further_adjustment'}:
                break
            pilot_proc = Path(f"/proc/{record['pid']}/stat")
            if not pilot_proc.exists() or pilot_proc.read_text().rsplit(')',1)[1].split()[0] == 'Z':
                state('pilot_exited_incomplete_continuing_queue', pilot_state=record)
                break
            time.sleep(5)
        if (OUT / 'chr21.COMPLETE').exists():
            preferred_window = json.loads((OUT / 'chr21.COMPLETE').read_text())['pruning_window']
            # The pilot predates full-walk validation. Check its actual seed
            # graph once before moving on, without rebuilding any index.
            global CURRENT
            CURRENT = 'chr21'
            ENV['TMPDIR'] = str(Path('/tmp/dozeu-hprc2-phased-pilot'))
            verified = OUT / 'chr21.paths.verified.json'
            if not verified.exists():
                stem = D / f'chr21.phased-k{preferred_window}'
                run('verify-paths', [ROOT / 'bin/verify-hprc2-haplotypes', OUT / 'chr21.packed',
                                    D / 'chr21.haplotypes.gbwt', Path(str(stem) + '.packed'),
                                    Path(str(stem) + '.mapping')], verified)
            assert json.loads(verified.read_text())['failed_paths'] == 0
    selected = set(filter(None, args.chromosomes.split(',')))
    blocks = [b for b in MANIFEST if not selected or b['name'] in selected]
    # Finish previously unusable chromosomes before replacing usable legacy pairs.
    usable = complete()
    blocks.sort(key=lambda b: (b['name'] in usable, b['nodes']))
    for block in blocks:
        try:
            build(block, preferred_window)
        except Exception as error:
            state('chromosome_error_continuing_queue', error=str(error))
            (OUT / f"{block['name']}.ERROR.json").write_text(json.dumps(dict(error=str(error)), indent=2) + '\n')
            clear_disposable_files(block['name'])
    indexes = complete()
    missing = [b['name'] for b in MANIFEST if b['name'] not in indexes]
    pending_haplotype_aware = [b['name'] for b in MANIFEST
                             if not indexes.get(b['name'], {}).get('haplotype_aware')]
    summary = dict(completed_at_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                   active_indexes=indexes, missing_blocks=missing,
                   pending_haplotype_aware_blocks=pending_haplotype_aware,
                   resource_requirements={}, errors={})
    for name in pending_haplotype_aware:
        for suffix, category in [('RESOURCE_REQUIRED.json', 'resource_requirements'), ('ERROR.json', 'errors')]:
            path = OUT / f'{name}.{suffix}'
            if path.exists():
                summary[category][name] = json.loads(path.read_text())
    (OUT / 'queue-result.json').write_text(json.dumps(summary, indent=2) + '\n')
    if not pending_haplotype_aware:
        (OUT / 'ALL_COMPLETE.json').write_text(json.dumps(summary, indent=2) + '\n')
    state('queue_finished', all_blocks_usable=not missing,
          all_haplotype_aware_complete=not pending_haplotype_aware,
          missing_blocks=missing, resource_requirements=summary['resource_requirements'], errors=summary['errors'])

if __name__ == '__main__':
    main()
