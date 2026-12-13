"""Adversarial end-to-end verification suite for the Single-Chain Dual-Cut Max-Flow solver.

Tests 8 diverse adversarial graph families (29 instances) in parallel against an
independent exact Dinic oracle, verifying exact integer flow == min-cut AND live
mathematical invariants on every step (with assertions strictly enabled).
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import os
from pathlib import Path
from random import Random
import time

from oracle_dinic import dinic_maxflow, verify_certificate
from solver_e2e import solve_maxflow_single_chain


def run_one_case(spec):
    family, name, n, arcs, s, t, seed, depth, mode, use_sparsifier = spec
    if t is None:
        t = n - 1
    t0 = time.time()
    ref_val, _, _ = dinic_maxflow(n, arcs, s, t)
    F, flow, cut_s, stats = solve_maxflow_single_chain(
        n, arcs, s=s, t=t, seed=seed, depth=depth,
        mode=mode, use_sparsifier=use_sparsifier, audit_invariants=True
    )
    dt = time.time() - t0
    verify_certificate(n, arcs, s, t, F, flow, cut_s)
    assert F == ref_val, f'{name}: got F={F}, Dinic ref={ref_val}'
    return {
        'family': family,
        'name': name,
        'n': n,
        'm': len(arcs),
        'F': F,
        'ref': ref_val,
        'mode': mode,
        'use_sparsifier': use_sparsifier,
        'steps': stats['total_steps'],
        'ovf': stats['window_overflows'],
        'mv': [stats['move_0'], stats['move_1'], stats['move_2']],
        'nz': stats['nonzero_init_layers'],
        'diff': stats['diff_clusters'],
        'sp': stats['random_sampled_clusters'],
        'alerts': stats['alerts'],
        'cache_updates': stats['cache_updates'],
        'time_s': round(dt, 2),
    }


def build_specs():
    specs = []

    def add(family, name, n, arcs, s=0, t=None, seed=101, depth=2,
            mode='accelerated_e2e', use_sparsifier=True):
        specs.append((family, name, n, arcs, s, t, seed, depth, mode, use_sparsifier))

    # Family 1: Edge Cases & Small Exactness
    f1 = 'Family 1: Edge Cases & Small Exactness'
    add(f1, 'single_arc', 2, [(0, 1, 3)], seed=111)
    add(f1, 'triangle_classic', 3, [(0, 1, 4), (1, 2, 2), (0, 2, 1)], seed=109)
    add(f1, 'disconnected_zero', 4, [(0, 1, 5), (2, 3, 7)], seed=12)
    add(f1, 'zero_cap_arcs', 4, [(0, 1, 0), (0, 2, 4), (2, 3, 3), (1, 3, 9)], seed=13)
    add(f1, 'parallel_and_reverse', 4, [
        (0, 1, 5), (0, 1, 3), (1, 0, 7), (1, 2, 6), (2, 1, 4), (2, 3, 5), (0, 3, 2)
    ], seed=14)
    add(f1, 'diamond_antiparallel', 4, [
        (0, 1, 10), (0, 2, 10), (1, 2, 1), (2, 1, 1), (1, 3, 10), (2, 3, 10)
    ], seed=15)

    # Family 2: Counterexample N (4r Path + Matching Chords — breaks MST!)
    f2 = 'Family 2: Counterexample N (4r Path + Matching Chords)'
    for r in (2, 3, 4):
        n = 4 * r
        arcs = [(i, i + 1, 2) for i in range(n - 1)] + [(i, i + 2 * r, 1) for i in range(2 * r)]
        add(f2, f'counterex_N_r{r}', n, arcs, seed=200 + r, depth=2)

    # Family 3: Serial Bottleneck DAGs (Hidden Downstream Bottlenecks)
    f3 = 'Family 3: Serial Bottleneck DAGs'
    for stages in (3, 5, 7):
        n = 2 * stages + 2
        arcs = [(0, 1, 20), (0, 2, 20)]
        for k in range(stages - 1):
            u1, u2 = 2 * k + 1, 2 * k + 2
            v1, v2 = 2 * k + 3, 2 * k + 4
            cap = 15 if k < stages - 2 else 3
            arcs.extend([(u1, v1, cap), (u2, v2, cap), (u1, v2, 2), (u2, v1, 2)])
        arcs.extend([(n - 3, n - 1, 2), (n - 2, n - 1, 3)])
        add(f3, f'serial_dag_k{stages}', n, arcs, seed=300 + stages, depth=2)

    # Family 4: Multi-Scale Extreme Capacity Ratios
    f4 = 'Family 4: Multi-Scale Extreme Capacity Ratios'
    add(f4, 'multiscale_6v', 6, [
        (0, 1, 1000), (1, 2, 1000), (2, 5, 1),
        (0, 3, 500), (3, 4, 17), (4, 5, 500),
        (1, 4, 250), (3, 2, 64), (0, 5, 3)
    ], seed=401, depth=2)
    add(f4, 'multiscale_8v', 8, [
        (0, 1, 2048), (0, 2, 1024), (1, 3, 512), (2, 3, 1),
        (3, 4, 256), (3, 5, 128), (4, 6, 3), (5, 6, 64),
        (1, 5, 32), (2, 4, 16), (6, 7, 1000), (4, 7, 7), (0, 7, 5)
    ], seed=402, depth=2)

    # Family 5: Dense Layered / Bipartite Graphs
    f5 = 'Family 5: Dense Layered / Bipartite Graphs'
    rng = Random(501)
    arcs = [(0, u, rng.randint(5, 15)) for u in range(1, 5)]
    for u in range(1, 5):
        for v in range(5, 9):
            arcs.append((u, v, rng.randint(1, 6)))
    arcs.extend((v, 9, rng.randint(5, 15)) for v in range(5, 9))
    add(f5, 'dense_bipartite_10v', 10, arcs, seed=501, depth=2)

    # Family 6: Random Directed Multigraphs (10 instances)
    f6 = 'Family 6: Random Directed Multigraphs (10 instances)'
    rng6 = Random(600)
    for idx in range(10):
        n = rng6.randint(5, 10)
        m = rng6.randint(n + 2, 2 * n + 4)
        arcs = [(rng6.randrange(n), rng6.randrange(n), rng6.randint(0, 25)) for _ in range(m)]
        add(f6, f'random_digraph_{idx}', n, arcs, seed=610 + idx, depth=2)

    # Family 7: Strict Full-Theory Grid (S^48, full [-4b, 8b] stages, live 32*J^2*dQ >= 1)
    f7 = 'Family 7: Strict Full-Theory Grid (S^48, live dQ>=1/(32J^2))'
    add(f7, 'strict_grid_single', 2, [(0, 1, 3)], seed=701, depth=2, mode='strict_grid')
    add(f7, 'strict_grid_triangle', 3, [(0, 1, 4), (1, 2, 2), (0, 2, 1)], seed=702, depth=2, mode='strict_grid')
    add(f7, 'strict_grid_diamond_4v', 4, [
        (0, 1, 3), (0, 2, 2), (1, 2, 1), (1, 3, 2), (2, 3, 3)
    ], seed=703, depth=2, mode='strict_grid')

    # Family 8: Dense Parallel Multigraph (exercises M151 diffusion + random sparsifier p < 1)
    f8 = 'Family 8: Dense Multigraph (M151 Diffusion + Random Sparsifier)'
    dense_arcs = []
    for u, v in [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3), (0, 3)]:
        for _ in range(8):
            dense_arcs.append((u, v, 2))
    add(f8, 'dense_multigraph_sparsifier', 4, dense_arcs, seed=801, depth=2, use_sparsifier=True)
    add(f8, 'dense_multigraph_exact_quot', 4, dense_arcs, seed=802, depth=2, use_sparsifier=False)
    return specs


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Must run with assertions enabled!')
    t_start = time.time()
    specs = build_specs()
    results_map = {}
    workers = min(12, os.cpu_count() or 8)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futs = {pool.submit(run_one_case, sp): i for i, sp in enumerate(specs)}
        for fut in as_completed(futs):
            idx = futs[fut]
            r = fut.result()
            results_map[idx] = r
            mv = r['mv']
            print(
                f"[PASS {len(results_map):2d}/{len(specs)}] {r['name']:30s} | n={r['n']:2d} m={r['m']:3d} | "
                f"F=cut={r['F']:5d} | steps={r['steps']:6d} | ovf={r['ovf']:4d} | "
                f"mv=({mv[0]},{mv[1]},{mv[2]}) | nz={r['nz']:4d} | "
                f"diff={r['diff']:3d} sp={r['sp']:2d} | {r['time_s']:.2f}s",
                flush=True
            )
    results = [results_map[i] for i in range(len(specs))]

    print('\n--- Ordered Summary by Family ---')
    cur_fam = None
    for r in results:
        if r['family'] != cur_fam:
            cur_fam = r['family']
            print(f'\n=== {cur_fam} ===')
        mv = r['mv']
        print(
            f"[PASS] {r['name']:30s} | n={r['n']:2d} m={r['m']:3d} | F=cut={r['F']:5d} | "
            f"steps={r['steps']:6d} | ovf={r['ovf']:4d} | mv=({mv[0]},{mv[1]},{mv[2]}) | "
            f"nz={r['nz']:4d} | diff={r['diff']:3d} sp={r['sp']:2d} | {r['time_s']:.2f}s"
        )

    # Check global coverage assertions across the suite!
    tot_mv1 = sum(r['mv'][1] for r in results)
    tot_mv2 = sum(r['mv'][2] for r in results)
    tot_nz = sum(r['nz'] for r in results)
    tot_diff = sum(r['diff'] for r in results)
    tot_sp = sum(r['sp'] for r in results)
    tot_ovf = sum(r['ovf'] for r in results)
    assert tot_mv1 > 0 and tot_mv2 > 0, (tot_mv1, tot_mv2)
    assert tot_nz > 0 and tot_ovf > 0 and tot_diff > 0, (tot_nz, tot_ovf, tot_diff)

    out_path = Path(__file__).resolve().parent / 'results_summary.json'
    out_path.write_text(json.dumps({
        'total_cases': len(results),
        'wall_time_s': round(time.time() - t_start, 2),
        'totals': {
            'move_0': sum(r['mv'][0] for r in results),
            'move_1': tot_mv1,
            'move_2': tot_mv2,
            'window_overflows': tot_ovf,
            'nonzero_init_layers': tot_nz,
            'diff_clusters': tot_diff,
            'random_sampled_clusters': tot_sp,
        },
        'cases': results,
    }, indent=2))
    print(f'\nALL {len(results)} ADVERSARIAL E2E CASES ACROSS 8 FAMILIES PASSED in {time.time() - t_start:.2f}s!')
    print(f'Coverage totals: mv1={tot_mv1}, mv2={tot_mv2}, ovf={tot_ovf}, nz={tot_nz}, diff={tot_diff}, sp={tot_sp}')
