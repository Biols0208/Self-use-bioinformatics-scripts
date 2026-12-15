#!/usr/bin/env python3
"""Exploratory SNP/INDEL hard-filter threshold evaluation (not truth-set validation).

Input: raw VCF/VCF.GZ/BCF via bcftools, or the legacy 14-column TSV.
Output: separate SNP/ and INDEL/ reports, plots and GATK argument arrays.
No variants or genotypes are modified. Only canonical biallelic SNPs and
length-changing sequence alleles are assessed; symbolic/multiallelic records
and equal-length multi-base substitutions are outside the scope.
"""
import argparse
from contextlib import contextmanager
import csv
import gzip
import itertools
import math
from pathlib import Path
import random
import re
import subprocess
import sys

import numpy as np

# Legacy table column order is unchanged.
TAGS = ['QUAL', 'QD', 'MQ', 'FS', 'SOR', 'MQRankSum', 'ReadPosRankSum']
ANNOTATIONS = TAGS + ['INFO_DP']
SNP_SPECS = {
    'QUAL': ('low', 30., [20, 30, 50, 100]),
    'QD': ('low', 2., [1, 2, 3, 5, 8]),
    'MQ': ('low', 40., [30, 40, 45, 50, 55]),
    'FS': ('high', 60., [30, 40, 60, 100, 150]),
    'SOR': ('high', 3., [2, 2.5, 3, 4, 5]),
    'MQRankSum': ('low', -12.5, [-15, -12.5, -8, -5, -3]),
    'ReadPosRankSum': ('low', -8., [-12, -8, -5, -3, -2]),
}
INDEL_SPECS = {
    'QUAL': ('low', 30., [20, 30, 50, 100]),
    'QD': ('low', 2., [1, 2, 3, 5, 8]),
    'FS': ('high', 200., [60, 100, 150, 200, 300]),
    'ReadPosRankSum': ('low', -20., [-30, -20, -15, -10, -5]),
}
# Optional scan only; it is not part of the default GATK INDEL reference.
INDEL_SOR = ('high', None, [3, 5, 7, 10, 15])
BASES = re.compile(r'^[ACGT]+$')
TRANSITIONS = {('A', 'G'), ('G', 'A'), ('C', 'T'), ('T', 'C')}
LENGTH_BINS = [('1', 1, 1), ('2', 2, 2), ('3-5', 3, 5),
               ('6-10', 6, 10), ('11-20', 11, 20),
               ('21-50', 21, 50), ('>50', 51, math.inf)]
MIN_SITES = 200
MIN_SPLIT = 100
BLOCK_SIZE = 1000000
METRICS = ['n', 'retention', 'unusable', 'missing', 'titv']


def number(s):
    if s in ('', '.', 'NA', 'nan'):
        return np.nan
    v = float(s)
    return v if math.isfinite(v) else np.nan


def variant_type(ref, alt):
    if ref == alt or not BASES.fullmatch(ref) or not BASES.fullmatch(alt):
        return None
    if len(ref) == len(alt) == 1:
        return 'SNP'
    if len(ref) != len(alt):
        return 'INDEL'
    return None


def filter_specs(kind, indel_sor=False):
    if kind == 'SNP':
        return SNP_SPECS.copy()
    specs = INDEL_SPECS.copy()
    if indel_sor:
        specs['SOR'] = INDEL_SOR
    return specs


def run_header(a):
    cmd = [a.bcftools, 'view', '-h', a.vcf]
    try:
        header = subprocess.run(cmd, check=True, stdout=subprocess.PIPE,
                                text=True, encoding='utf-8').stdout
    except FileNotFoundError:
        raise ValueError(f'BCFtools executable not found: {a.bcftools}') from None
    except subprocess.CalledProcessError as e:
        raise ValueError(f'Cannot read VCF header (bcftools exit {e.returncode})') from None
    sample_lines = [line for line in header.splitlines() if line.startswith('#CHROM\t')]
    if len(sample_lines) != 1:
        raise ValueError('VCF header does not contain a unique #CHROM line')
    samples = sample_lines[0].split('\t')[9:]
    if not samples:
        raise ValueError('Input VCF contains no genotype samples')
    if a.samples is not None and a.samples != len(samples):
        raise ValueError('--samples disagrees with the VCF header')
    a.samples = len(samples)
    info = {}
    formats = set()
    for line in header.splitlines():
        m = re.match(r'##(INFO|FORMAT)=<ID=([^,>]+),', line)
        if not m:
            continue
        group, tag = m.groups()
        if group == 'FORMAT':
            formats.add(tag)
        else:
            nm = re.search(r',Number=([^,>]+)', line)
            tp = re.search(r',Type=([^,>]+)', line)
            info[tag] = (nm.group(1) if nm else '', tp.group(1) if tp else '')
    missing = {'GT', 'DP', 'GQ'} - formats
    if missing:
        raise ValueError('VCF lacks required FORMAT fields: ' + ', '.join(sorted(missing)))
    # A missing optional site annotation is represented by a literal dot.
    # Refuse vector-valued or non-numeric versions of standard scalar annotations.
    fields = ['%CHROM', '%POS', '%REF', '%ALT', '%QUAL']
    integer_tags = set()
    unavailable = []
    for tag in ANNOTATIONS[1:]:
        vcf_tag = 'DP' if tag == 'INFO_DP' else tag
        if vcf_tag not in info:
            unavailable.append(tag)
            fields.append('.')
            continue
        num, typ = info[vcf_tag]
        if num != '1' or typ not in ('Float', 'Integer'):
            raise ValueError(f'INFO/{vcf_tag} must be a scalar Float or Integer')
        if typ == 'Integer':
            integer_tags.add(tag)
        fields.append('%INFO/' + vcf_tag)
    fields.extend(['%N_PASS(GT!="mis")',
                   f'%N_PASS(GT!="mis" & FMT/DP>={a.min_dp} & FMT/GQ>={a.min_gq}'
                   ' & FMT/DP!="." & FMT/GQ!=".")'])
    query_fmt = r'\t'.join(fields) + r'\n'
    if unavailable:
        print('WARNING: missing INFO annotations: ' + ', '.join(unavailable), file=sys.stderr)
    return query_fmt, integer_tags, unavailable


@contextmanager
def input_stream(a, query_fmt):
    if a.vcf is None:
        if a.table == '-':
            yield sys.stdin
        else:
            opener = gzip.open if a.table.endswith('.gz') else open
            with opener(a.table, 'rt', encoding='utf-8') as fh:
                yield fh
        return
    types = {'SNP': 'snps', 'INDEL': 'indels', 'BOTH': 'snps,indels'}[a.type]
    view = [a.bcftools, 'view', '--threads', str(a.threads), '-m2', '-M2',
            '-v', types, '-Ou', a.vcf]
    query = [a.bcftools, 'query', '-f', query_fmt, '-']
    # The producer is uncompressed BCF; no huge temporary TSV is created.
    # Both subprocess exit codes are checked before using any sampled records.
    with subprocess.Popen(view, stdout=subprocess.PIPE) as p1:
        try:
            with subprocess.Popen(query, stdin=p1.stdout, stdout=subprocess.PIPE,
                                  text=True, encoding='utf-8') as p2:
                p1.stdout.close()
                try:
                    yield p2.stdout
                except BaseException:
                    p2.kill()
                    raise
                finally:
                    p2.stdout.close()
                rc2 = p2.wait()
        except BaseException:
            p1.kill()
            raise
        rc1 = p1.wait()
    if rc1 or rc2:
        raise ValueError(f'BCFtools extraction failed: view={rc1}, query={rc2}. '
                         'Check the input and whether bcftools query supports %N_PASS.')


def sample_input(handle, kinds, limit, seed):
    # Independent reservoir per variant type; BOTH requires only one input pass.
    rng = {k: random.Random(seed + (0 if k == 'SNP' else 1)) for k in kinds}
    samples = {k: [] for k in kinds}
    totals = {k: 0 for k in kinds}
    for lineno, line in enumerate(handle, 1):
        if not line.strip() or line.startswith('#'):
            continue
        if line.startswith('CHROM\tPOS\tREF\tALT\t'):
            continue
        p = line.rstrip('\r\n').split('\t', 4)
        if len(p) != 5 or p[4].count('\t') != 9:
            raise ValueError(f'Line {lineno}: expected 14 tab-delimited columns')
        kind = variant_type(p[2], p[3])
        if kind not in samples:
            continue
        totals[kind] += 1
        bucket = samples[kind]
        if len(bucket) < limit:
            bucket.append(line)
        else:
            j = rng[kind].randrange(totals[kind])
            if j < limit:
                bucket[j] = line
    return samples, totals


def parse_sample(lines, samples):
    values, blocks, ts, delta, missing, unusable = [], [], [], [], [], []
    for line in lines:
        r = line.rstrip('\r\n').split('\t')
        try:
            pos = int(r[1])
            if pos < 1:
                raise ValueError('POS must be positive')
            called, good = int(r[12]), int(r[13])
            if not 0 <= good <= called <= samples:
                raise ValueError('expected 0 <= N_GOOD <= N_CALLED <= sample count')
            values.append([number(x) for x in r[4:12]])
        except ValueError as e:
            raise ValueError(f'Invalid row {r[0]}:{r[1]}: {e}') from None
        blocks.append((r[0], (pos - 1) // BLOCK_SIZE))
        ts.append((r[2], r[3]) in TRANSITIONS)
        delta.append(len(r[3]) - len(r[2]))
        missing.append(1 - called / samples)
        unusable.append(1 - good / samples)
    arr = np.array(values, dtype=float)
    full = {t: arr[:, i] for i, t in enumerate(ANNOTATIONS)}
    full.update(ts=np.array(ts, dtype=bool), delta=np.array(delta, dtype=np.int64),
                missing=np.array(missing), unusable=np.array(unusable))
    return full, blocks


def split_data(full, blocks, seed):
    unique = sorted(set(blocks))
    rng = random.Random(seed + 10)
    rng.shuffle(unique)
    test_blocks = set(unique[:max(1, round(len(unique) * .2))]) if len(unique) >= 5 else set()
    test = np.array([b in test_blocks for b in blocks], dtype=bool)
    train = ~test
    if test.sum() < MIN_SPLIT or train.sum() < MIN_SPLIT:
        train = np.ones(len(blocks), dtype=bool)
        test = ~train
    tune = {k: v[train] for k, v in full.items()}
    hold = {k: v[test] for k, v in full.items()} if test.any() else None
    return tune, hold, int(train.sum()), int(test.sum())


def write_tsv(path, rows, columns):
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: ('NA' if v is None or isinstance(v, (float, np.floating))
                                 and not np.isfinite(v) else v) for k, v in row.items()})


def passed(x, direction, cutoff):
    if cutoff is None:
        return np.ones(len(x), dtype=bool)
    # Missing annotations pass, consistent with GATK's default missing-value policy.
    return ~np.isfinite(x) | (x >= cutoff if direction == 'low' else x <= cutoff)


def evaluate(mask, data, kind):
    n = int(mask.sum())
    if not n:
        return dict(n=0, retention=0., unusable=np.nan, missing=np.nan, titv=np.nan)
    ts = int(np.count_nonzero(mask & data['ts'])) if kind == 'SNP' else 0
    return dict(n=n, retention=n / len(mask),
                unusable=float(np.sum(data['unusable'], where=mask) / n),
                missing=float(np.sum(data['missing'], where=mask) / n),
                titv=ts / (n - ts) if kind == 'SNP' and n > ts else np.nan)


def combo_mask(thresholds, data, specs):
    mask = np.ones(len(data['unusable']), dtype=bool)
    for t, v in thresholds.items():
        if v is not None:
            mask &= passed(data[t], specs[t][0], v)
    return mask


def eval_combo(thresholds, data, kind, specs):
    return evaluate(combo_mask(thresholds, data, specs), data, kind)


def write_args(path, thresholds, specs, kind, status, integer_tags):
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(f'# {kind}: {status}\n')
        fh.write('# GATK VariantFiltration arguments; source from Bash.\n')
        fh.write('# Apply only to the matching variant type, not the mixed raw VCF.\n')
        fh.write('FILTER_ARGS=(\n')
        for t, v in thresholds.items():
            if v is None:
                continue
            op = '<' if specs[t][0] == 'low' else '>'
            val = str(int(v)) if t in integer_tags else f'{v:.12g}'
            fh.write(f'    --filter-expression "{t} {op} {val}" --filter-name "Auto_{t}"\n')
        fh.write(')\n')


def threshold_scan(data, specs, kind, integer_tags):
    summary, scan, grid, baseline = [], [], {}, {}
    qnames = ['min', 'p01', 'p02', 'p05', 'p25', 'median', 'p75', 'p95', 'p98', 'p99', 'max']
    for tag in ANNOTATIONS:
        x = data[tag]
        finite = x[np.isfinite(x)]
        q = np.quantile(finite, [0, .01, .02, .05, .25, .5, .75, .95, .98, .99, 1]) if len(finite) else [np.nan] * 11
        summary.append(dict(tag=tag, n_valid=len(finite), missing_fraction=1-len(finite)/len(x),
                            role='scan' if tag in specs else 'diagnostic_only',
                            **dict(zip(qnames, q))))
        if tag not in specs:
            continue
        direction, ref, fixed = specs[tag]
        if not len(finite):
            baseline[tag] = None
            grid[tag] = [None]
            continue
        def cutoff(v):
            if v is None:
                return None
            # Standard GATK annotations are floats, but support integer-typed tags.
            if tag in integer_tags:
                return float(math.ceil(v) if direction == 'low' else math.floor(v))
            # Use exactly the numeric threshold exported to GATK.
            return float(f'{float(v):.12g}')
        baseline[tag] = cutoff(ref)
        empirical = cutoff(q[2 if direction == 'low' else 8])
        vals = sorted(set(cutoff(v) for v in fixed + [empirical] + ([ref] if ref is not None else [])))
        scan.append(dict(tag=tag, threshold=None, **evaluate(passed(x, direction, None), data, kind)))
        for v in vals:
            scan.append(dict(tag=tag, threshold=v, **evaluate(passed(x, direction, v), data, kind)))
        relaxed = min(fixed) if direction == 'low' else max(fixed)
        # At most 3 * 4^6 = 12288 SNP profiles. Include an OFF state,
        # reference, relaxed and empirical; QUAL omits the relaxed choice.
        if ref is None:  # optional INDEL SOR
            choices = [None, 10., relaxed, empirical]
        else:
            choices = [None, ref, empirical] + ([] if tag == 'QUAL' else [relaxed])
        grid[tag] = list(dict.fromkeys(cutoff(v) for v in choices))
    return summary, scan, grid, baseline


def joint_scan(grid, data, kind, specs, raw):
    tags = list(specs)
    masks = {t: {v: passed(data[t], specs[t][0], v) for v in grid[t]} for t in tags}
    combos = []
    for vals in itertools.product(*(grid[t] for t in tags)):
        m = np.ones(len(data['unusable']), dtype=bool)
        for t, v in zip(tags, vals):
            if v is not None:
                m &= masks[t][v]
        r = evaluate(m, data, kind)
        r.update(dict(zip(tags, vals)))
        r['gain'] = raw['unusable'] - r['unusable']
        combos.append(r)
    return combos


def select_candidate(combos, baseline, specs, a):
    feasible = [r for r in combos if r['retention'] >= a.min_retain and np.isfinite(r['gain'])]
    if not feasible:
        return None
    best = max(r['gain'] for r in feasible)
    if best <= 0 or best < a.min_gain:
        return None
    candidates = [r for r in feasible if r['gain'] >= max(a.min_gain, a.gain_fraction * best)]
    # Prefer higher retention, then quality gain, then fewer departures from reference.
    pick = max(candidates, key=lambda r: (r['retention'], r['gain'],
                                        -sum(r[t] != baseline[t] for t in specs)))
    return {t: pick[t] for t in specs}


def make_plots(out, data, scan, combos, base, recommended, specs, baseline, kind):
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError:
        return False
    fig, axes = plt.subplots(2, 4, figsize=(15, 7))
    for ax, tag in zip(axes.flat, ANNOTATIONS):
        x = data[tag]
        x = x[np.isfinite(x)]
        if len(x):
            lo, hi = np.quantile(x, [.005, .995])
            y = x[(x >= lo) & (x <= hi)]
            ax.hist(y, bins=50)
            if baseline.get(tag) is not None:
                ax.axvline(baseline[tag], linestyle='--', label='GATK')
            if recommended and recommended.get(tag) is not None:
                ax.axvline(recommended[tag], linestyle=':', label='Candidate')
            if ax.get_legend_handles_labels()[0]:
                ax.legend(fontsize=8)
        else:
            ax.text(.5, .5, 'No annotation', transform=ax.transAxes, ha='center')
        ax.set_title(tag + ' (central 99%)')
    fig.suptitle(f'{kind}: tuning set annotation distributions')
    fig.tight_layout()
    fig.savefig(out / 'annotation_distributions.png', dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(2, 4, figsize=(15, 7))
    for ax, tag in zip(axes.flat, specs):
        rows = sorted([r for r in scan if r['tag'] == tag and r['threshold'] is not None],
                      key=lambda r: r['threshold'])
        if rows:
            x = [r['threshold'] for r in rows]
            ax.plot(x, [r['retention'] * 100 for r in rows], 'o-')
            ax2 = ax.twinx()
            ax2.plot(x, [r['unusable'] * 100 for r in rows], 's--', color='tab:orange')
            ax2.set_ylabel('Unusable GT (%)', fontsize=8)
        ax.set_title(tag)
        ax.set_ylabel('Retention (%)', fontsize=8)
    for ax in list(axes.flat)[len(specs):]:
        ax.axis('off')
    fig.suptitle(f'{kind}: single-threshold scan')
    fig.tight_layout()
    fig.savefig(out / 'single_threshold_scan.png', dpi=150)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(8, 5))
    valid = [r for r in combos if r['n'] > 0]
    if valid:
        ax.scatter([r['retention'] * 100 for r in valid],
                   [r['unusable'] * 100 for r in valid], s=8, alpha=.25, label='Grid')
    if base['n']:
        ax.scatter(base['retention'] * 100, base['unusable'] * 100,
                   marker='x', s=90, label='GATK reference')
    if recommended:
        r = eval_combo(recommended, data, kind, specs)
        ax.scatter(r['retention'] * 100, r['unusable'] * 100,
                   marker='*', s=140, label='Tuning candidate')
    ax.set_xlabel(f'{kind} retention (%)')
    ax.set_ylabel('Unusable genotypes (%)')
    if ax.get_legend_handles_labels()[0]:
        ax.legend()
    fig.tight_layout()
    fig.savefig(out / 'parameter_tradeoff.png', dpi=150)
    plt.close(fig)
    return True


def indel_diagnostics(out, full, profiles, specs, plotted):
    delta = full['delta']
    size = np.abs(delta)
    lengths, directions = [], []
    for name, th in profiles:
        mask = combo_mask(th, full, specs)
        for label, low, high in LENGTH_BINS:
            group = (size >= low) & (size <= high)
            raw_n = int(group.sum())
            n = int((group & mask).sum())
            lengths.append(dict(profile=name, length_bp=label, raw_n=raw_n, n=n,
                                retention=n / raw_n if raw_n else np.nan))
        raw_i, raw_d = int((delta > 0).sum()), int((delta < 0).sum())
        n_i, n_d = int((mask & (delta > 0)).sum()), int((mask & (delta < 0)).sum())
        directions.append(dict(profile=name, raw_insertions=raw_i, raw_deletions=raw_d,
                               insertions=n_i, deletions=n_d,
                               insertion_retention=n_i / raw_i if raw_i else np.nan,
                               deletion_retention=n_d / raw_d if raw_d else np.nan,
                               insertion_deletion_ratio=n_i / n_d if n_d else np.nan))
    write_tsv(out / 'indel_length_retention.tsv', lengths,
              ['profile', 'length_bp', 'raw_n', 'n', 'retention'])
    write_tsv(out / 'insertion_deletion_summary.tsv', directions,
              ['profile', 'raw_insertions', 'raw_deletions', 'insertions', 'deletions',
               'insertion_retention', 'deletion_retention', 'insertion_deletion_ratio'])
    if not plotted:
        return
    import matplotlib.pyplot as plt
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(10, 8))
    labels = [b[0] for b in LENGTH_BINS]
    x = np.arange(len(labels))
    width = .8 / len(profiles)
    for i, (name, _) in enumerate(profiles):
        rows = [r for r in lengths if r['profile'] == name]
        ax.bar(x + (i-(len(profiles)-1)/2)*width, [r['n'] for r in rows],
               width=width, label=name)
        ax2.plot(x, [r['retention'] * 100 for r in rows], 'o-', label=name)
    ax.set_xticks(x, labels)
    ax.set_ylabel('Sampled INDEL count')
    ax.legend()
    ax2.set_xticks(x, labels)
    ax2.set_xlabel('Absolute net length change (bp)')
    ax2.set_ylabel('Retention within bin (%)')
    ax2.set_ylim(0, 105)
    ax2.legend()
    fig.tight_layout()
    fig.savefig(out / 'indel_length_distribution.png', dpi=150)
    plt.close(fig)


def assess(kind, lines, total, out, a, integer_tags, unavailable):
    out.mkdir()
    specs = filter_specs(kind, a.indel_sor)
    result = dict(type=kind, total_sites=total, sampled_sites=len(lines), samples=a.samples,
                  tuning_sites=0, holdout_sites=0, grid_size=0, status='NO_SITES')
    if not lines:
        (out / 'report.txt').write_text(f'No eligible canonical biallelic {kind} records.\n', encoding='utf-8')
        print(f'{kind}: no eligible sites; skipped.')
        return result
    full, blocks = parse_sample(lines, a.samples)
    data, hold, n_tune, n_hold = split_data(full, blocks, a.seed)
    result.update(tuning_sites=n_tune, holdout_sites=n_hold)
    summary, scan, grid, baseline = threshold_scan(data, specs, kind, integer_tags)
    no_filters = {t: None for t in specs}
    raw = eval_combo(no_filters, data, kind, specs)
    base = eval_combo(baseline, data, kind, specs)
    combos, recommended = [], None
    if len(lines) < MIN_SITES:
        status = 'INSUFFICIENT_SITES'
    else:
        combos = joint_scan(grid, data, kind, specs, raw)
        recommended = select_candidate(combos, baseline, specs, a)
        status = 'NO_CANDIDATE' if recommended is None else 'TUNING_ONLY'
    profiles = [('raw', no_filters), ('GATK_reference', baseline)]
    if recommended is not None:
        profiles.append(('candidate', recommended))
    validation = []
    # ALL is diagnostic only; threshold selection is based on TUNE, never HOLDOUT.
    for split, d in [('tune', data), ('holdout', hold), ('sampled_all', full)]:
        if d is None:
            continue
        rawsplit = eval_combo(no_filters, d, kind, specs)
        for name, th in profiles:
            r = eval_combo(th, d, kind, specs)
            validation.append(dict(split=split, profile=name, **th, **r,
                                   gain=rawsplit['unusable'] - r['unusable']))
    warnings = []
    core = ['QUAL', 'QD', 'MQ', 'FS', 'SOR'] if kind == 'SNP' else ['QUAL', 'QD', 'FS']
    for r in summary:
        if r['tag'] in core and r['missing_fraction'] > .05:
            warnings.append(f"{r['tag']}: {r['missing_fraction']:.1%} missing in tuning data; inspect annotations.")
    if unavailable:
        warnings.append('INFO fields absent from VCF header: ' + ', '.join(unavailable))
    if hold is None:
        warnings.append('No sufficiently large genomic-block holdout. No validated candidate will be exported.')
    if not any(v is not None for v in baseline.values()):
        warnings.append('No usable default hard-filter annotations; GATK reference profile is unfiltered.')
    if recommended is not None:
        relaxed = [t for t, ref in baseline.items() if ref is not None and
                   (recommended[t] is None or (recommended[t] < ref if specs[t][0] == 'low'
                                               else recommended[t] > ref))]
        if relaxed:
            warnings.append('Candidate relaxes/disables GATK thresholds: ' + ', '.join(relaxed) +
                            '. Same-read quality proxies cannot establish safety of relaxation.')
        if hold is not None:
            r = next(v for v in validation if v['split'] == 'holdout' and v['profile'] == 'candidate')
            result.update(holdout_retention=r['retention'], holdout_gain=r['gain'])
            if r['retention'] >= a.min_retain and np.isfinite(r['gain']) and r['gain'] >= a.min_gain and r['gain'] > 0:
                status = 'HOLDOUT_PROXY_PASS'
            else:
                status = 'HOLDOUT_PROXY_FAIL'
                warnings.append('Candidate fails retention or gain criterion on holdout; do not apply automatically.')
        r = next(v for v in validation if v['split'] == 'tune' and v['profile'] == 'candidate')
        result.update(candidate_retention=r['retention'], candidate_gain=r['gain'])
    result.update(grid_size=len(combos), status=status, raw_unusable=raw['unusable'],
                  gatk_retention=base['retention'], gatk_unusable=base['unusable'])
    write_tsv(out / 'annotation_summary.tsv', summary, list(summary[0]))
    write_tsv(out / 'single_threshold_scan.tsv', scan, ['tag', 'threshold'] + METRICS)
    write_tsv(out / 'joint_grid.tsv', sorted(combos, key=lambda r: (r['retention'] >= a.min_retain,
              r['gain'] if np.isfinite(r['gain']) else -math.inf), reverse=True), list(specs) + METRICS + ['gain'])
    write_tsv(out / 'validation.tsv', validation, ['split', 'profile'] + list(specs) + METRICS + ['gain'])
    write_args(out / 'gatk_reference.args.sh', baseline, specs, kind,
               'GATK generic reference (available annotations only)', integer_tags)
    if recommended is not None:
        filename = 'candidate.args.sh' if status == 'HOLDOUT_PROXY_PASS' else 'exploratory.args.sh'
        write_args(out / filename, recommended, specs, kind, status, integer_tags)
    plotted = False
    if not a.no_plots:
        plotted = make_plots(out, data, scan, combos, base, recommended, specs, baseline, kind)
        if not plotted:
            warnings.append('Matplotlib unavailable; only TSVs were generated.')
    if kind == 'INDEL':
        indel_diagnostics(out, full, profiles, specs, plotted)
    with open(out / 'report.txt', 'w', encoding='utf-8') as fh:
        print(f'Type: {kind}\nTotal eligible sites: {total}\nSampled sites: {len(lines)}\n'
              f'Samples: {a.samples}\nTuning sites: {n_tune}\nHoldout sites: {n_hold}\n'
              f'Grid size: {len(combos)}\nMin retention: {a.min_retain}\n'
              f'Min absolute gain: {a.min_gain}\nGain fraction: {a.gain_fraction}\nSeed: {a.seed}\n'
              f'Genotype proxy: DP >= {a.min_dp}, GQ >= {a.min_gq}; missing GT is unusable.\n'
              f'Status: {status}\nRaw unusable GT fraction (tune): {raw["unusable"]:.6f}\n'
              f'GATK reference retention (tune): {base["retention"]:.6f}\n'
              f'GATK reference unusable GT fraction (tune): {base["unusable"]:.6f}', file=fh)
        if a.table is not None:
            print('TSV mode: DP/GQ cutoffs are labels only; N_GOOD must have been calculated using them.', file=fh)
        if status == 'INSUFFICIENT_SITES':
            print(f'Fewer than {MIN_SITES} eligible sampled sites; no joint optimization.', file=fh)
        if recommended is not None:
            print(f'Tuning candidate: {recommended}', file=fh)
        for w in warnings:
            print('WARNING:', w, file=fh)
        print('Same-read quality proxy, not independent truth. HOLDOUT_PROXY_PASS only establishes\n'
              'proxy generalization to sampled genomic blocks. Missing annotations pass the\n'
              'corresponding filter. Ti/Tv (SNP) and net length/direction (INDEL) are diagnostics,\n'
              'not optimization targets. INDEL length/direction tables use all sampled sites,\n'
              'not exact whole-callset counts. Review depth, allele balance, repeat/mapping\n'
              'bias, allele frequencies and group-specific missingness independently.', file=fh)
    print((out / 'report.txt').read_text(encoding='utf-8'), end='')
    return result


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='Legacy TSV (14 columns): CHROM POS REF ALT QUAL QD MQ FS SOR MQRankSum '
               'ReadPosRankSum INFO_DP N_CALLED N_GOOD. Tab-delimited; --samples required.')
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument('--vcf', help='Raw VCF, VCF.GZ or BCF; not stdin')
    src.add_argument('--table', help='Legacy TSV, TSV.GZ, or - for stdin')
    p.add_argument('--type', type=str.upper, choices=['SNP', 'INDEL', 'BOTH'], default='BOTH')
    p.add_argument('--samples', type=int, help='Sample count (required in TSV mode; auto in VCF mode)')
    p.add_argument('--bcftools', default='bcftools', help='BCFtools executable path')
    p.add_argument('--threads', type=int, default=4, help='BCFtools worker threads; uncompressed query is mainly serial')
    p.add_argument('--min-dp', type=int, default=5, help='Minimum FORMAT/DP for N_GOOD')
    p.add_argument('--min-gq', type=int, default=20, help='Minimum FORMAT/GQ for N_GOOD')
    p.add_argument('--out', required=True, help='New output directory (must not already exist)')
    p.add_argument('--max-sites', type=int, default=100000, help='Reservoir size per variant type')
    p.add_argument('--seed', type=int, default=42)
    p.add_argument('--min-retain', type=float, default=.90)
    p.add_argument('--min-gain', type=float, default=.002, help='Minimum absolute reduction in unusable genotype fraction')
    p.add_argument('--gain-fraction', type=float, default=.95)
    p.add_argument('--indel-sor', action='store_true', help='Include optional SOR threshold in INDEL grid (off by default)')
    p.add_argument('--no-plots', action='store_true', help='Write TSV reports without Matplotlib plots')
    a = p.parse_args(argv)
    if a.table is not None and (a.samples is None or a.samples <= 0):
        p.error('--samples must be a positive integer in TSV mode')
    if a.vcf == '-':
        p.error('VCF stdin is not supported because its header is read first; use --table -')
    if not (a.max_sites >= MIN_SITES and a.threads >= 0 and a.min_dp >= 0 and a.min_gq >= 0 and
            0 < a.min_retain <= 1 and 0 < a.gain_fraction <= 1 and 0 <= a.min_gain <= 1):
        p.error('Invalid scan settings')
    out = Path(a.out)
    if out.exists():
        p.error(f'Output path already exists: {out}')
    kinds = ['SNP', 'INDEL'] if a.type == 'BOTH' else [a.type]
    try:
        query_fmt, integer_tags, unavailable = run_header(a) if a.vcf else (None, set(), [])
        with input_stream(a, query_fmt) as stream:
            samples, totals = sample_input(stream, kinds, a.max_sites, a.seed)
        out.mkdir(parents=True, exist_ok=False)
        results = [assess(k, samples[k], totals[k], out / k, a, integer_tags, unavailable) for k in kinds]
        write_tsv(out / 'summary.tsv', results, ['type', 'status', 'samples', 'total_sites',
                  'sampled_sites', 'tuning_sites', 'holdout_sites', 'grid_size', 'raw_unusable',
                  'gatk_retention', 'gatk_unusable', 'candidate_retention', 'candidate_gain',
                  'holdout_retention', 'holdout_gain'])
        print(f'Combined summary: {out / "summary.tsv"}')
    except (ValueError, OSError) as e:
        p.exit(1, f'ERROR: {e}\n')
    return 0


if __name__ == '__main__':
    sys.exit(main())
