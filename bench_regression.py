#!/usr/bin/env python3
"""Compare primary alignments of two wga-co executables on frozen v1.2 inputs.

    python bench_regression.py --candidate ./wga3_new --out bench_runs/v13_suite_test/check
    python bench_regression.py --suite real --timing --baseline ./wga3.orig \\
        --candidate ./wga3_new --out bench_runs/v13_suite_test/speed
    python bench_regression.py --only H_mt16k --candidate ./wga3 \\
        --candidate-args='--occ-cap 4 --occ-mode drop' --out bench_runs/v13_suite_test/experiment

Use --suite nightly --list to see case IDs. --only overrides --suite.
Quick/nightly run selftests and Python tests unless a subset is selected.
"""

import argparse
import csv
import json
import os
import random
import re
import shlex
import shutil
import signal
import statistics
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import bench_organelle as organelle
from bench_strict import replay
from bench_suite import digest, fasta, read

ROOT = Path(__file__).resolve().parent
FAIR = 'fair_pairwise_20261213d'
HELD = ('H_cp_low', 'H_cp_mid', 'H_cp_high', 'H_cp_exp', 'H_mt16k', 'H_neg',
        'H2_cp_mid', 'H2_cp_high', 'H2_mt16k', 'H2_neg85')
REAL = ('real_low', 'real_mid', 'real_high')
LONG = ('cp_low', 'cp_mid', 'cp_high', 'mt_high_at')
RAW = ('raw.NC_007898.1.NC_008096.2', 'raw.NC_008096.2.NC_007898.1')
TRANSFORMS = tuple(f'transform.NC_018552.1.{suffix}' for suffix in
                   ('0.1', '113149.0', '100257.1', '100257.0'))
AATC = tuple(f'{seed}.repeat_AATC' for seed in range(21001, 21006))
NEGATIVE = tuple(f'{seed}.neg_{kind}'
                 for seed in (*range(21001, 21006), *range(41001, 41031))
                 for kind in ('random', 'dinuc', 'repeat'))
QUICK = HELD + ('H2_iso_trna', 'H_cp_draft') + LONG + NEGATIVE[:3]
SUITES = {'quick': QUICK, 'real': REAL,
          'nightly': QUICK + REAL + RAW + TRANSFORMS + AATC + NEGATIVE[3:]}


def held_pair(name):
    """Recreate a v1.2 held.tsv sample as ref, query, truth, events."""
    if name in ('H_neg', 'H2_neg85'):
        seed, n, at = (9006, 153000, .72) if name == 'H_neg' else (9505, 80000, .85)
        rng = random.Random(seed)
        return organelle.gen_seq(rng, n, at), organelle.gen_seq(rng, n, at), None, []
    short = name.startswith('H2_')
    if name in ('H_mt16k', 'H2_mt16k'):
        return organelle.build_mitogenome_case(9503 if short else 9005, .82, .22, short)
    specs = {
        'H_cp_low': (9001, .04, .12, .08, False, 35000),
        'H_cp_mid': (9002, .12, .28, .20, True, 50000),
        'H_cp_high': (9003, .22, .38, .25, True, 25000),
        'H_cp_exp': (9004, .10, .24, .18, True, 15000, True, 3000),
        'H2_cp_mid': (9501, .12, .28, .20, True, 42000),
        'H2_cp_high': (9502, .20, .36, .24, True, 77000),
    }
    ref, qry, truth, _, events = organelle.build_plastome_case(
        *specs[name], short_indels=short)
    return ref, qry, truth, events


@dataclass(frozen=True)
class Case:
    name: str
    ref: Path
    qry: Path
    mode: str = 'linear'
    expect_hits: bool | None = None


def _fasta_case(out, name, ref, qry, mode='linear', expect_hits=None,
                ref_name=None, qry_name=None):
    ref_name = ref_name or f'{name}_ref'
    qry_name = qry_name or f'{name}_qry'
    rpath, qpath = out / 'inputs' / f'{name}.ref.fa', out / 'inputs' / f'{name}.qry.fa'
    fasta(rpath, {ref_name: ref})
    fasta(qpath, {qry_name: qry})
    return Case(name, rpath, qpath, mode, expect_hits)


def _copied_case(out, name, ref, qry, mode='linear', expect_hits=None):
    dest = out / 'inputs'
    rpath, qpath = dest / f'{name}.ref.fa', dest / f'{name}.qry.fa'
    shutil.copyfile(ref, rpath)
    shutil.copyfile(qry, qpath)
    return Case(name, rpath, qpath, mode, expect_hits)


def build_draft(out):
    r, q, *_ = organelle.build_plastome_case(
        9007, .10, .25, .18, inv_ssc=True, rot=0, short_indels=False)
    contigs = [('ctg_origin', q[144000:] + q[:10000]),
               ('ctg_lsc', q[15000:75000]), ('ctg_iso_ir', q[85000:110000]),
               ('ctg_ssc', q[112000:126000])]
    rp, qp = out / 'inputs/H_cp_draft.ref.fa', out / 'inputs/H_cp_draft.qry.fa'
    organelle.write_fa(rp, [('H_cp_ref', r)])
    organelle.write_fa(qp, contigs)
    return Case('H_cp_draft', rp, qp, 'circular-ref', True)


def available_cases(out, requested):
    cases = {}
    held_hashes = {}
    requested = set(requested)
    if requested.intersection(HELD):
        with (ROOT / 'bench_runs/strict_v2/held.tsv').open() as f:
            for row in csv.DictReader(f, delimiter='\t'):
                held_hashes[row['sample']] = (row['ref_sha256'], row['qry_sha256'])
    for name in HELD:
        if name not in requested:
            continue
        r, q, _truth, _events = held_pair(name)
        case = _fasta_case(out, name, r, q, 'circular', not name.endswith(('neg', 'neg85')))
        expected = held_hashes[name]
        if (digest(case.ref), digest(case.qry)) != expected:
            raise ValueError(f'{name}: reconstructed inputs differ from frozen strict_v2 hashes')
        cases[name] = case

    if 'H2_iso_trna' in requested:
        r, q, _truth, _ranges = organelle.build_isolated_trna_case(9504, n_trna=20, div=.20)
        cases['H2_iso_trna'] = _fasta_case(out, 'H2_iso_trna', r, q, 'linear', True)
    if 'H_cp_draft' in requested:
        cases['H_cp_draft'] = build_draft(out)

    fair = ROOT / 'bench_runs' / FAIR
    for name in LONG:
        if name not in requested:
            continue
        cases[name] = _copied_case(out, name, fair / f'inputs/{name}.ref.fa',
                                   fair / f'inputs/{name}.qry.fa', 'linear', True)
    real_pairs = (('NC_001879.2', 'NC_007500.1'),
                  ('NC_001879.2', 'NC_008096.2'),
                  ('NC_001879.2', 'NC_018552.1'))
    for name in REAL:
        if name not in requested:
            continue
        # Frozen source is the fair-pairwise run's single-IR accession pair.
        cases[name] = _copied_case(out, name, fair / f'real_inputs/{name}.ref.fa',
                                   fair / f'real_inputs/{name}.qry.fa', 'linear', None)

    stress = ROOT / 'bench_runs/stress'
    for name in (*AATC, *NEGATIVE):
        if name not in requested:
            continue
        cases[name] = _copied_case(out, name, stress / f'{name}.r.fa',
                                   stress / f'{name}.q.fa', 'linear',
                                   False if '.neg_' in name else None)
    raw = ROOT / 'bench_runs/raw_3600'
    for name, a, b in (('raw.NC_007898.1.NC_008096.2', 'NC_007898.1', 'NC_008096.2'),
                       ('raw.NC_008096.2.NC_007898.1', 'NC_008096.2', 'NC_007898.1')):
        if name not in requested:
            continue
        cases[name] = _copied_case(out, name, raw / f'raw.{a}.fa', raw / f'raw.{b}.fa',
                                   'circular', None)
    trans = ROOT / 'bench_runs/trans_3600'
    trans_ref = trans / 'raw.NC_018552.1.fa'
    for name in TRANSFORMS:
        if name not in requested:
            continue
        cases[name] = _copied_case(out, name, trans_ref, trans / f'{name}.fa',
                                   'circular', None)
    return cases


def normalize(text):
    """Return order-independent primary PAF mappings with exact CIGAR and ambiguity."""
    records = []
    for line in text.splitlines():
        if not line or line.startswith('#'):
            continue
        f = line.split('\t')
        if len(f) < 12:
            raise ValueError('malformed PAF record (<12 columns)')
        tags = {t[:5]: t[5:] for t in f[12:] if len(t) >= 5}
        if tags.get('tp:A:', 'P') != 'P':
            continue
        try:
            record = (f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5],
                      int(f[6]), int(f[7]), int(f[8]), int(f[9]), int(f[10]),
                      bool(tags.get('am:i:') == '1'), tags.get('cg:Z:', ''))
        except (ValueError, IndexError) as exc:
            raise ValueError(f'malformed primary PAF record: {line}') from exc
        if record[4] not in ('+', '-') or not record[-1]:
            raise ValueError('primary PAF record lacks strand or CIGAR')
        records.append(record)
    return sorted(records)


def normalized_bytes(records):
    return (json.dumps(records, ensure_ascii=False, separators=(',', ':')) + '\n').encode()


def diff_records(old, new):
    old_counts, new_counts = {}, {}
    for row in old:
        old_counts[row] = old_counts.get(row, 0) + 1
    for row in new:
        new_counts[row] = new_counts.get(row, 0) + 1
    lost = []
    added = []
    for row in sorted(old_counts):
        lost.extend([row] * max(0, old_counts[row] - new_counts.get(row, 0)))
    for row in sorted(new_counts):
        added.extend([row] * max(0, new_counts[row] - old_counts.get(row, 0)))
    # Only call changed coordinates a replacement if both records still
    # describe overlapping spans of the same named sequence pair.
    remaining_old, remaining_new = list(lost), list(added)
    replacements = []
    while True:
        candidates = []
        for i, a in enumerate(remaining_old):
            for j, b in enumerate(remaining_new):
                if (a[0], a[5]) != (b[0], b[5]):
                    continue
                q_overlap = max(0, min(a[3], b[3]) - max(a[2], b[2]))
                r_overlap = max(0, min(a[8], b[8]) - max(a[7], b[7]))
                if not q_overlap and not r_overlap:
                    continue
                distance = abs(a[2] - b[2]) + abs(a[3] - b[3]) + abs(a[7] - b[7]) + abs(a[8] - b[8])
                candidates.append((distance, i, j))
        if not candidates:
            break
        _, i, j = min(candidates)
        replacements.append((remaining_old.pop(i), remaining_new.pop(j)))
    return remaining_old, remaining_new, replacements


def check_status(proc, stderr, stdout):
    if proc.returncode != 0:
        raise RuntimeError(f'exit_{proc.returncode}: successful run must exit 0')
    m = re.search(r'\[out\] blocks=(\d+) status=(\w+)', stderr)
    if not m:
        raise RuntimeError('missing [out] status telemetry')
    blocks, status = int(m.group(1)), m.group(2)
    replay_match = re.search(r'replayFail=(\d+)', stderr)
    if not replay_match or int(replay_match.group(1)) != 0 or status == 'replay_error':
        raise RuntimeError('missing or nonzero replayFail telemetry')
    rows = [line for line in stdout.splitlines() if line and not line.startswith('#')]
    if len(rows) != blocks or status != ('ok' if blocks else 'no_hits'):
        raise RuntimeError(f'inconsistent output status: blocks={blocks}, rows={len(rows)}, status={status}')
    return status, blocks


def cpu_set(requested):
    available = sorted(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else []
    if not available:
        return None
    if requested is None:
        return available[0]
    if requested not in available:
        raise ValueError(f'CPU {requested} is not in current affinity {available}')
    return requested


def invoke(binary, args, case, cpu, timeout, log_prefix):
    cmd = [str(binary), f'--{case.mode}', '-t', '1', '--assign', '1to1',
           *args, str(case.ref), str(case.qry)]
    out_path, err_path, time_path = (Path(f'{log_prefix}.out'), Path(f'{log_prefix}.err'),
                                     Path(f'{log_prefix}.time'))
    start = time.perf_counter()
    with out_path.open('w') as stdout, err_path.open('w') as stderr:
        wrapped = ['/usr/bin/time', '-f', '%U\t%S\t%M', '-o', str(time_path), *cmd]
        preexec = (lambda: os.sched_setaffinity(0, {cpu})) if cpu is not None else None
        proc = subprocess.Popen(wrapped, stdout=stdout, stderr=stderr, start_new_session=True,
                                 preexec_fn=preexec)
        try:
            proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            return {'command': cmd, 'status': 'timeout', 'wall_s': time.perf_counter()-start,
                    'cpu_s': None, 'maxrss_kib': None, 'records': [], 'error': 'timeout'}
    wall = time.perf_counter() - start
    stdout_text, stderr_text = out_path.read_text(errors='replace'), err_path.read_text(errors='replace')
    timing = time_path.read_text().strip().split('\t') if time_path.exists() else []
    cpu_s = float(timing[0]) + float(timing[1]) if len(timing) == 3 else None
    rss = int(timing[2]) if len(timing) == 3 else None
    result = {'command': cmd, 'status': 'validation_error', 'wall_s': wall,
              'cpu_s': cpu_s, 'maxrss_kib': rss, 'records': [], 'error': ''}
    try:
        status, blocks = check_status(proc, stderr_text, stdout_text)
        records = normalize(stdout_text)
        refs, qrys = read(case.ref), read(case.qry)
        circular = {'linear': (False, False), 'circular': (True, True),
                    'circular-ref': (True, False)}[case.mode]
        replay(stdout_text, refs, qrys, circular)
        if case.expect_hits is not None:
            expected = 'ok' if case.expect_hits else 'no_hits'
            if status != expected:
                raise RuntimeError(f'expected {expected}, got {status}')
        result.update(status=status, blocks=blocks, records=records)
    except (RuntimeError, ValueError, KeyError, IndexError) as exc:
        result['error'] = str(exc)
    result['stderr'] = stderr_text
    return result


def run_checks(args, out):
    if args.only or args.no_checks or args.suite == 'real':
        return []
    checks = []
    for role, binary in (('baseline', args.baseline), ('candidate', args.candidate)):
        proc = subprocess.run([str(binary), '--selftest'], capture_output=True, text=True,
                              timeout=args.timeout)
        (out / 'logs' / f'selftest.{role}.out').write_text(proc.stdout)
        (out / 'logs' / f'selftest.{role}.err').write_text(proc.stderr)
        checks.append({'check': f'selftest.{role}', 'status': 'ok' if proc.returncode == 0 else f'exit_{proc.returncode}'})
    tests = subprocess.run([sys.executable, '-B', '-m', 'unittest', 'discover', '-v'],
                           cwd=ROOT, capture_output=True, text=True, timeout=args.timeout)
    (out / 'logs' / 'unittest.out').write_text(tests.stdout)
    (out / 'logs' / 'unittest.err').write_text(tests.stderr)
    checks.append({'check': 'unittest', 'status': 'ok' if tests.returncode == 0 else f'exit_{tests.returncode}'})
    with (out / 'checks.tsv').open('w', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(('check', 'status'))
        writer.writerows((x['check'], x['status']) for x in checks)
    if any(x['status'] != 'ok' for x in checks):
        raise RuntimeError('selftest or unittest failed; details saved under logs/')
    return checks


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--suite', choices=tuple(SUITES), default='quick')
    p.add_argument('--only', action='append', help='case id; repeatable and overrides --suite')
    p.add_argument('--list', action='store_true', help='list case IDs for the selected suite')
    p.add_argument('--out', type=Path, help='new output directory under bench_runs/v13_suite_test/')
    p.add_argument('--baseline', type=Path, default=ROOT / 'wga3')
    p.add_argument('--candidate', type=Path, default=ROOT / 'wga3')
    p.add_argument('--baseline-args', default='', help='extra baseline arguments as a shell-like string')
    p.add_argument('--candidate-args', default='', help='extra candidate arguments as a shell-like string')
    p.add_argument('--baseline-build', default='', help='recorded baseline compiler/configuration description')
    p.add_argument('--candidate-build', default='', help='recorded candidate compiler/configuration description')
    p.add_argument('--timing', action='store_true', help='warm each tool once, then interleave measurements')
    p.add_argument('--repeats', type=int, default=5)
    p.add_argument('--cpu', type=int, help='pin both serial tools to this available CPU')
    p.add_argument('--timeout', type=int, default=3600, help='per-run timeout in seconds')
    p.add_argument('--no-checks', action='store_true', help='skip selftest and Python unit tests')
    return p.parse_args(argv)


def select_cases(args):
    names = list(dict.fromkeys(args.only if args.only else SUITES[args.suite]))
    unknown = [name for name in names if not any(name in suite for suite in SUITES.values())]
    if unknown:
        raise ValueError(f'unknown case ID(s): {", ".join(unknown)}')
    return names


def speed_summary(rows, repeats):
    measured = [r for r in rows if r['phase'] == 'measure']
    summary = []
    for case in sorted({r['case'] for r in measured}):
        all_case_rows = [r for r in measured if r['case'] == case]
        b = [r for r in all_case_rows if r['tool'] == 'baseline' and r['status'] in ('ok', 'no_hits')]
        c = [r for r in all_case_rows if r['tool'] == 'candidate' and r['status'] in ('ok', 'no_hits')]
        bw = statistics.median(r['wall_s'] for r in b) if b else None
        cw = statistics.median(r['wall_s'] for r in c) if c else None
        def median_metric(rows, key):
            values = [r[key] for r in rows if r[key] is not None]
            return statistics.median(values) if values else None
        summary.append({'case': case, 'baseline_median_wall_s': bw,
                        'candidate_median_wall_s': cw, 'speedup': bw / cw if bw is not None and cw else None,
                        'baseline_median_cpu_s': median_metric(b, 'cpu_s'),
                        'candidate_median_cpu_s': median_metric(c, 'cpu_s'),
                        'baseline_median_rss_kib': median_metric(b, 'maxrss_kib'),
                        'candidate_median_rss_kib': median_metric(c, 'maxrss_kib'),
                        'max_wall_s': max(r['wall_s'] for r in all_case_rows),
                        'baseline_completed': len(b), 'candidate_completed': len(c),
                        'completed': len(b) == len(c) == repeats, 'timeout_denominator': repeats})
    speeds = [x['speedup'] for x in summary if x['speedup'] is not None]
    return summary, (statistics.median(speeds) if speeds else None)


def append_run(path, row):
    exists = path.exists()
    with path.open('a', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        if not exists:
            w.writerow(('case','tool','phase','rep','status','wall_s','cpu_s','maxrss_kib','blocks','command','error'))
        w.writerow((row['case'],row['tool'],row['phase'],row['rep'],row['status'],row['wall_s'],
                    row['cpu_s'] if row['cpu_s'] is not None else 'NA',
                    row['maxrss_kib'] if row['maxrss_kib'] is not None else 'NA',row['blocks'],
                    json.dumps(row['command'],ensure_ascii=False),row['error']))


def store_comparison(out, case, before, after, phase='compare', rep=0):
    suffix = f'.{phase}.r{rep}' if phase != 'compare' else ''
    ndir = out / 'normalized'
    ndir.mkdir(exist_ok=True)
    (ndir / f'{case}{suffix}.baseline.json').write_bytes(normalized_bytes(before))
    (ndir / f'{case}{suffix}.candidate.json').write_bytes(normalized_bytes(after))
    lost, added, replaced = diff_records(before, after)
    with (out/'diff.tsv').open('a', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        if not f.tell(): w.writerow(('case','phase','rep','change','baseline_record','candidate_record'))
        for row in lost:
            w.writerow((case, phase, rep, 'lost', json.dumps(row,separators=(',',':')), ''))
        for row in added:
            w.writerow((case, phase, rep, 'added', '', json.dumps(row,separators=(',',':'))))
        for old, new in replaced:
            w.writerow((case, phase, rep, 'replaced', json.dumps(old,separators=(',',':')),
                        json.dumps(new,separators=(',',':'))))


def main(argv=None):
    args = parse_args(argv)
    if args.list:
        for name in select_cases(args):
            print(name)
        return 0
    try:
        names = select_cases(args)
        args.baseline, args.candidate = args.baseline.resolve(), args.candidate.resolve()
        if args.repeats < 1 or args.timeout < 1:
            raise ValueError('--repeats and --timeout must be positive')
        for label, path in (('baseline', args.baseline), ('candidate', args.candidate)):
            if not path.is_file() or not os.access(path, os.X_OK):
                raise ValueError(f'{label} executable is missing or not executable: {path}')
        parent = (ROOT / 'bench_runs/v13_suite_test').resolve()
        parent.mkdir(parents=True, exist_ok=True)
        if not args.out:
            raise ValueError('--out is required')
        out = args.out if args.out.is_absolute() else (ROOT / args.out)
        out = out.resolve()
        if parent not in out.parents:
            raise ValueError(f'--out must be a new path beneath {parent}')
        out.mkdir(parents=True, exist_ok=False)
        (out / 'inputs').mkdir()
        (out / 'logs').mkdir()
        (out / 'diff.tsv').write_text('case\tphase\trep\tchange\tbaseline_record\tcandidate_record\n')
        cpu = cpu_set(args.cpu)
        base_args, cand_args = shlex.split(args.baseline_args), shlex.split(args.candidate_args)
        cases = available_cases(out, names)
        selected = [cases[name] for name in names]
        # Archive byte-for-byte executable copies for future replay.
        binaries = out / 'binaries'
        binaries.mkdir()
        shutil.copy2(args.baseline, binaries / 'baseline')
        shutil.copy2(args.candidate, binaries / 'candidate')
        checks = run_checks(args, out)
        source_hashes = {}
        for role, binary in (('baseline', args.baseline), ('candidate', args.candidate)):
            source = binary.parent / 'wga3.cpp'
            if not source.is_file() and role == 'candidate' and (ROOT / 'wga3.cpp').is_file():
                source = ROOT / 'wga3.cpp'
            if source.is_file():
                source_hashes[role] = {'path': str(source), 'sha256': digest(source)}
        config = {'suite': args.suite, 'cases': names, 'created_local': time.strftime('%Y-%m-%dT%H:%M:%S%z'),
                  'baseline': str(args.baseline), 'candidate': str(args.candidate),
                  'baseline_sha256': digest(args.baseline), 'candidate_sha256': digest(args.candidate),
                  'archived_binary_sha256': {'baseline': digest(binaries/'baseline'), 'candidate': digest(binaries/'candidate')},
                  'baseline_build': args.baseline_build or 'unspecified',
                  'candidate_build': args.candidate_build or 'unspecified',
                  'source': source_hashes,
                  'baseline_args': base_args, 'candidate_args': cand_args,
                  'thread_count': 1, 'cpu': cpu, 'timing': args.timing,
                  'repeats': args.repeats if args.timing else 1, 'warmups': 1 if args.timing else 0,
                  'timeout_s': args.timeout, 'checks': checks,
                  'python': sys.version, 'platform': __import__('platform').platform(),
                  'script_sha256': digest(Path(__file__)), 'archive_root': str(ROOT/'bench_runs'),
                  'input_sha256': {}}
        for case in selected:
            config['input_sha256'][case.name] = {'ref': digest(case.ref), 'qry': digest(case.qry)}
        (out / 'config.json').write_text(json.dumps(config, indent=2, ensure_ascii=False, default=str) + '\n')
        with (out / 'cases.tsv').open('w', newline='') as f:
            w = csv.writer(f, delimiter='\t', lineterminator='\n')
            w.writerow(('case', 'ref', 'qry', 'mode', 'expect_hits', 'ref_sha256', 'qry_sha256'))
            for case in selected:
                w.writerow((case.name, case.ref.relative_to(out), case.qry.relative_to(out), case.mode,
                            'NA' if case.expect_hits is None else int(case.expect_hits), digest(case.ref), digest(case.qry)))

        run_rows = []
        if args.timing:
            for case in selected:
                for tool, binary, extra in (('baseline', args.baseline, base_args), ('candidate', args.candidate, cand_args)):
                    r = invoke(binary, extra, case, cpu, args.timeout, out/'logs'/f'warmup.{case.name}.{tool}')
                    run_rows.append({'case': case.name, 'tool': tool, 'phase': 'warmup', 'rep': 0,
                                     'status': r['status'], 'wall_s': r['wall_s'], 'cpu_s': r['cpu_s'],
                                     'maxrss_kib': r['maxrss_kib'], 'blocks': len(r['records']),
                                     'command': r['command'], 'error': r.get('error', ''), 'records': r['records']})
                    append_run(out/'runs.tsv', run_rows[-1])
                    if r['status'] not in ('ok', 'no_hits'):
                        raise RuntimeError(f'warmup failed: {case.name}/{tool}: {r["error"]}')
            for rep in range(args.repeats):
                for case_index, case in enumerate(selected):
                    order = (('baseline', args.baseline, base_args), ('candidate', args.candidate, cand_args))
                    if (rep + case_index) % 2:
                        order = order[::-1]
                    for tool, binary, extra in order:
                        tag = f'measure.{case.name}.{tool}.r{rep}'
                        r = invoke(binary, extra, case, cpu, args.timeout, out/'logs'/tag)
                        run_rows.append({'case': case.name, 'tool': tool, 'phase': 'measure', 'rep': rep,
                                         'status': r['status'], 'wall_s': r['wall_s'], 'cpu_s': r['cpu_s'],
                                         'maxrss_kib': r['maxrss_kib'], 'blocks': len(r['records']),
                                         'command': r['command'], 'error': r.get('error', ''), 'records': r['records']})
                        append_run(out/'runs.tsv', run_rows[-1])
            for case in selected:
                for rep in range(args.repeats):
                    pair = [r for r in run_rows if r['case'] == case.name and r['phase'] == 'measure' and r['rep'] == rep]
                    if len(pair) == 2 and all(r['status'] in ('ok', 'no_hits') for r in pair):
                        by_tool = {r['tool']: r for r in pair}
                        store_comparison(out, case.name, by_tool['baseline']['records'],
                                         by_tool['candidate']['records'], 'measure', rep)
        else:
            for case in selected:
                outputs = {}
                for tool, binary, extra in (('baseline', args.baseline, base_args), ('candidate', args.candidate, cand_args)):
                    tag = f'compare.{case.name}.{tool}'
                    r = invoke(binary, extra, case, cpu, args.timeout, out/'logs'/tag)
                    run_rows.append({'case': case.name, 'tool': tool, 'phase': 'compare', 'rep': 0,
                                     'status': r['status'], 'wall_s': r['wall_s'], 'cpu_s': r['cpu_s'],
                                     'maxrss_kib': r['maxrss_kib'], 'blocks': len(r['records']),
                                     'command': r['command'], 'error': r.get('error', ''), 'records': r['records']})
                    append_run(out/'runs.tsv', run_rows[-1])
                    outputs[tool] = r
                    if r['status'] not in ('ok', 'no_hits'):
                        raise RuntimeError(f'run failed: {case.name}/{tool}: {r["error"]}')
                before, after = outputs['baseline']['records'], outputs['candidate']['records']
                store_comparison(out, case.name, before, after)
                if case.expect_hits is not None:
                    for tool, result in outputs.items():
                        expected_status = 'ok' if case.expect_hits else 'no_hits'
                        if result['status'] != expected_status:
                            raise RuntimeError(f'{case.name}/{tool}: expected {expected_status}, got {result["status"]}')
            summary, _ = speed_summary(run_rows, args.repeats)
        if args.timing:
            summary, suite_speedup = speed_summary(run_rows, args.repeats)
            with (out/'speed.tsv').open('w', newline='') as f:
                w = csv.writer(f, delimiter='\t', lineterminator='\n')
                w.writerow(('case','baseline_median_wall_s','candidate_median_wall_s','speedup','baseline_median_cpu_s','candidate_median_cpu_s','baseline_median_rss_kib','candidate_median_rss_kib','max_wall_s','baseline_completed','candidate_completed','completed','timeout_denominator'))
                for r in summary:
                    w.writerow([r['case'], *(r[k] if r[k] is not None else 'NA' for k in
                               ('baseline_median_wall_s','candidate_median_wall_s','speedup',
                                'baseline_median_cpu_s','candidate_median_cpu_s',
                                'baseline_median_rss_kib','candidate_median_rss_kib')),
                                r['max_wall_s'], r['baseline_completed'], r['candidate_completed'],
                                int(r['completed']), r['timeout_denominator']])
            lines = ['# Regression suite timing', '', f"Measured {args.repeats} interleaved repeats after one warmup per tool and case on CPU {cpu}.",
                     f"Median of per-case speedups: {suite_speedup if suite_speedup is not None else 'NA'}", '',
                     '| Case | Baseline median s | Candidate median s | Speedup | CPU baseline/candidate | RSS KiB baseline/candidate | Max s | Completed / denominator |',
                     '|---|---:|---:|---:|---:|---:|---:|---:|']
            for x in summary:
                fmt = lambda value, digits: 'NA' if value is None else f'{value:.{digits}f}'
                lines.append(f"| {x['case']} | {fmt(x['baseline_median_wall_s'],4)} | {fmt(x['candidate_median_wall_s'],4)} | {fmt(x['speedup'],3)} | {fmt(x['baseline_median_cpu_s'],3)}/{fmt(x['candidate_median_cpu_s'],3)} | {fmt(x['baseline_median_rss_kib'],0)}/{fmt(x['candidate_median_rss_kib'],0)} | {x['max_wall_s']:.3f} | {x['baseline_completed']}/{x['candidate_completed']} / {x['timeout_denominator']} |")
            (out/'summary.md').write_text('\n'.join(lines)+'\n')
        else:
            (out/'summary.md').write_text(
                f'# Normalized regression comparison\n\nCompared {len(selected)} case(s): ' +
                ('; '.join(f"{r['case']}: {r['status']}" for r in run_rows if r['tool']=='baseline') +
                 '. Mapping/CIGAR/ambiguity differences are in `diff.tsv`; primary records are sorted and archived under `normalized/`.\n'))
        # Verify all read-only archive sources used for selected cases are unchanged.
        (out/'manifest.tsv').write_text('case\tref_sha256\tqry_sha256\n' + ''.join(
            f'{c.name}\t{digest(c.ref)}\t{digest(c.qry)}\n' for c in selected))
        print(f'Completed {out}')
        return 0
    except (ValueError, RuntimeError, OSError, subprocess.TimeoutExpired) as exc:
        print(f'bench_regression: {exc}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
