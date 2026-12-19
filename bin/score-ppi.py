#!/usr/bin/env python3
"""Independent implementation of published cytoHubba metrics; NOT Cytoscape automation.
Reference: Chin et al. 2014, doi:10.1186/1752-0509-8-S4-S11.
Only Python standard library required. Human STRING connected undirected graph input.
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import random
import shutil
import statistics
import sys
import time
import xml.etree.ElementTree as ET

ALGORITHMS = ('MCC', 'DMNC', 'Degree', 'EPC', 'MNC')
IMPLEMENTATION = 'Independent Python implementation of published cytoHubba metric definitions; not Cytoscape plugin output'

def components(adj, nodes=None):
    remaining = set(adj if nodes is None else nodes)
    result = []
    while remaining:
        first = min(remaining)
        todo = [first]
        remaining.remove(first)
        found = {first}
        while todo:
            v = todo.pop()
            fresh = adj[v] & remaining
            remaining.difference_update(fresh)
            found.update(fresh)
            todo.extend(sorted(fresh))
        result.append(found)
    return result

def maximal_cliques(adj):
    """Bron-Kerbosch with pivot; deterministic enumeration of maximal cliques."""
    def visit(r, p, x):
        if not p and not x:
            yield r
            return
        pool = p | x
        u = min(pool, key=lambda v: (-len(p & adj[v]), v)) if pool else None
        for v in sorted(p - (adj[u] if u is not None else set())):
            yield from visit(r | {v}, p & adj[v], x & adj[v])
            p.remove(v)
            x.add(v)
    yield from visit(set(), set(adj), set())

def read_graphml(path):
    ns = {'g': 'http://graphml.graphdrawing.org/xmlns'}
    root = ET.parse(path).getroot()
    keys = {x.attrib['id']: (x.attrib.get('for'), x.attrib.get('attr.name')) for x in root.findall('g:key', ns)}
    graph = root.find('g:graph', ns)
    if graph is None or graph.attrib.get('edgedefault') != 'undirected':
        raise ValueError('Expected undirected GraphML graph')
    names = {}
    for node in graph.findall('g:node', ns):
        fields = {keys.get(d.attrib.get('key'), (None, None))[1]: d.text for d in node.findall('g:data', ns)}
        name = (fields.get('name') or fields.get('Gene') or '').strip()
        if not name or name in names.values():
            raise ValueError('Missing or duplicated gene symbols in GraphML nodes')
        names[node.attrib['id']] = name
    adj = {v: set() for v in names.values()}
    edges = set()
    for edge in graph.findall('g:edge', ns):
        if edge.attrib.get('directed', 'false').lower() not in ('false', '0'):
            raise ValueError('Directed edge is not supported')
        a, b = names[edge.attrib['source']], names[edge.attrib['target']]
        if a == b:
            raise ValueError('Self-loop in input network')
        pair = tuple(sorted((a, b)))
        if pair in edges:
            raise ValueError('Repeated undirected edge in input network')
        fields = {keys.get(d.attrib.get('key'), (None, None))[1]: d.text for d in edge.findall('g:data', ns)}
        if 'Score' in fields and not .4 < float(fields['Score']) <= 1:
            raise ValueError('Input graph contains edge not satisfying STRING Score > 0.4')
        edges.add(pair)
        adj[a].add(b)
        adj[b].add(a)
    if len(adj) < 2 or any(not v for v in adj.values()):
        raise ValueError('Use STRING_GT040_connected.graphml: at least two nodes and no isolated nodes')
    return adj, sorted(edges)

def local_metrics(adj):
    degree = {v: len(adj[v]) for v in adj}
    mcc = {v: 0 for v in adj}
    for clique in maximal_cliques(adj):
        value = math.factorial(len(clique) - 1)
        for v in clique:
            mcc[v] += value
    mnc, dmnc, tie_audit = {}, {}, []
    for v in sorted(adj):
        cs = components(adj, adj[v])
        if not cs:
            mnc[v], dmnc[v] = 0, 0.0
            continue
        def n_edges(c):
            return sum(len(adj[u] & c) for u in c) // 2
        # Maximum neighborhood component size; ties are unspecified by the paper.
        # Deterministic choice: most internal edges, then lexical membership.
        cs.sort(key=lambda c: (-len(c), -n_edges(c), tuple(sorted(c))))
        c = cs[0]
        mnc[v] = len(c)
        dmnc[v] = n_edges(c) / len(c) ** 1.7
        tied = [s for s in cs if len(s) == len(c)]
        if len(tied) > 1:
            tie_audit.append({'Gene': v, 'Component_size': len(c), 'Tied_components': len(tied),
                              'Internal_edges_options': ';'.join(str(n_edges(s)) for s in tied),
                              'Chosen_members': ';'.join(sorted(c))})
    return {'MCC': mcc, 'DMNC': dmnc, 'Degree': degree, 'MNC': mnc}, tie_audit

def epc(adj, edges, iterations, remove_probability, seed):
    """Paper's EPC = sum_k component_size_k(v) / original_node_count.
    Includes self connectivity. No division by iterations (paper scale).
    """
    if iterations < 1 or not 0 <= remove_probability <= 1:
        raise ValueError('Invalid EPC parameters')
    rng = random.Random(seed)
    total = {v: 0 for v in adj}
    for _ in range(iterations):
        reduced = {v: set() for v in adj}
        for a, b in edges:
            if rng.random() >= remove_probability:
                reduced[a].add(b)
                reduced[b].add(a)
        for c in components(reduced):
            n = len(c)
            for v in c:
                total[v] += n
    return {v: total[v] / len(adj) for v in adj}

def top_nodes(scores, top_n):
    return sorted(scores, key=lambda g: (-scores[g], g))[:min(top_n, len(scores))]

def write_csv(path, rows, fieldnames):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + '.part')
    with tmp.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)

def analyze_branch(base, branch, args):
    folder = base / branch
    graph = folder / 'networks' / 'STRING_GT040_connected.graphml'
    adj, edges = read_graphml(graph)
    scores, ties = local_metrics(adj)
    scores['EPC'] = epc(adj, edges, args.iterations, args.remove_probability, args.seed)
    export = folder / 'cytoHubba'
    export.mkdir(parents=True, exist_ok=True)
    existing = [export / (a + '.csv') for a in ALGORITHMS] + [export / 'node_scores.csv']
    existing = [p for p in existing if p.exists()]
    if existing:
        backup = export / ('before_auto_' + time.strftime('%Y%m%d_%H%M%S') + '_' + str(time.time_ns()))
        backup.mkdir()
        for p in existing:
            shutil.copy2(p, backup / p.name)
    for a in ALGORITHMS:
        write_csv(export / (a + '.csv'), [{'Gene': v, 'Score': scores[a][v]} for v in sorted(adj)], ['Gene', 'Score'])
    write_csv(export / 'node_scores.csv', [{'Gene': v, **{a: scores[a][v] for a in ALGORITHMS}} for v in sorted(adj)], ['Gene', *ALGORITHMS])
    provenance = {'implementation': IMPLEMENTATION, 'reference_doi': '10.1186/1752-0509-8-S4-S11',
                  'graph': str(graph.resolve()), 'graph_MD5': hashlib.md5(graph.read_bytes()).hexdigest(),
                  'graph_SHA256': hashlib.sha256(graph.read_bytes()).hexdigest(), 'nodes': len(adj), 'edges': len(edges),
                  'undirected': True, 'weighted': False, 'top_n': args.top_n, 'DMNC_epsilon': 1.7,
                  'MNC_component_tie_rule': 'largest size, most internal edges, alphabetical members',
                  'EPC_iterations': args.iterations, 'EPC_edge_removal_probability': args.remove_probability,
                  'EPC_seed': args.seed, 'EPC_normalization': 'sum(component_sizes) / original_N; includes self',
                  'EPC_matches_plugin_bitwise': False, 'top_boundary_tie_rule': 'score descending then gene alphabetical',
                  'python': sys.version, 'created': time.strftime('%Y-%m-%d %H:%M:%S')}
    (export / 'AUTO_IMPLEMENTATION.json').write_text(json.dumps(provenance, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')
    (folder / 'IMPLEMENTATION_PROVENANCE.txt').write_text(
        IMPLEMENTATION + '\nMethods must not state that the Cytoscape plugin was used for these scores.\n'
        'MCC/Degree/MNC/DMNC follow published definitions. EPC is a seeded Monte Carlo implementation.\n'
        'No plugin equivalence has been established. Review component/boundary tie and EPC stability tables.\n', encoding='utf-8')
    write_csv(folder / 'tables' / '05_auto_MNC_component_ties.csv', ties,
              ['Gene', 'Component_size', 'Tied_components', 'Internal_edges_options', 'Chosen_members'])
    samples = [scores['EPC']]
    for r in range(1, args.stability_repeats):
        samples.append(epc(adj, edges, args.iterations, args.remove_probability, args.seed + 1009 * r))
    top_sets = [set(top_nodes(s, args.top_n)) for s in samples]
    ranks = [{g: i + 1 for i, g in enumerate(sorted(s, key=lambda g: (-s[g], g)))} for s in samples]
    stability = []
    for g in sorted(adj):
        vals = [s[g] for s in samples]
        stability.append({'Gene': g, 'EPC_primary': scores['EPC'][g], 'EPC_mean': statistics.mean(vals),
                          'EPC_SD': statistics.stdev(vals) if len(vals) > 1 else 0,
                          'Rank_min': min(r[g] for r in ranks), 'Rank_max': max(r[g] for r in ranks),
                          'Top15_fraction': sum(g in s for s in top_sets) / len(top_sets),
                          'Independent_seeds': len(samples)})
    write_csv(folder / 'tables' / '05_auto_EPC_stability.csv', stability, list(stability[0]))
    sets = {a: set(top_nodes(scores[a], args.top_n)) for a in ALGORITHMS}
    final = sorted(set.intersection(*sets.values()))
    write_csv(folder / 'tables' / '05_auto_preview_intersection.csv', [{'Gene': g} for g in final], ['Gene'])
    print('[%s] %s: nodes=%d edges=%d; five-way Top%d intersection=%d (%s)' % (
        time.strftime('%Y-%m-%d %H:%M:%S'), branch, len(adj), len(edges), args.top_n, len(final), ', '.join(final)), flush=True)
    return provenance

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--branch', choices=('both', 'Efferocytosis', 'Ferroaging'), default='both')
    p.add_argument('--iterations', type=int, default=1000)
    p.add_argument('--seed', type=int, default=20261019)
    p.add_argument('--remove-probability', type=float, default=.5)
    p.add_argument('--top-n', type=int, default=15)
    p.add_argument('--stability-repeats', type=int, default=10)
    args = p.parse_args()
    if args.top_n != 15:
        p.error('This patch preserves the reference Top15 protocol; use a separate output/protocol for sensitivity changes')
    if args.stability_repeats < 1:
        p.error('--stability-repeats must be positive')
    for b in ('Efferocytosis', 'Ferroaging') if args.branch == 'both' else (args.branch,):
        analyze_branch(args.out, b, args)

if __name__ == '__main__':
    main()
