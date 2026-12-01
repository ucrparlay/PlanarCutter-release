#!/usr/bin/env python3
"""Running times of the InertialFlowCutter baselines at 112 threads, from the console's logs.

    scripts/baselines.py [RUN_DIR ...]      default: results/logs/scaling_base; writes results/baselines/<method>_time_t112.tsv

Every RUN_DIR holds the logs of one run per graph and method: <graph>.<method>.t112.log (as written by
run_scaling_baselines.sh with SCALE_THREADS=112) or <graph>.<method>.log. Methods:
  ifc   flow_cutter_set geo_pos_ordering_cutter_count 8, reorder_nodes_in_accelerated_flow_cutter_cch_order   (InertialFlowCutter)
  if    reorder_nodes_in_inertial_flow_cch_order 0.2                                                        (IF-CCH)
  fc3   flow_cutter_set cutter_count 3, reorder_nodes_in_flow_cutter_cch_order                              (FlowCutter, 3 cutters)
The time is the console's own "running time" (microseconds, wall clock) of the ordering command. The output has one
column per RUN_DIR; make_tables.py takes the median.
"""
import os, re, sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
GRAPHS = os.environ.get('GRAPHS', 'NY FLA CAL E W CTR USA germany asia europe australia south-america africa north-america '
                        'europe-osm planet').split()
METHODS = ['ifc', 'if', 'fc3']
THREADS = 112
run_dirs = sys.argv[1:] or [os.path.join(ROOT, 'results', 'logs', 'scaling_base')]


def running_time(d, graph, method):  # seconds, or None without a finished log
    for name in (f'{graph}.{method}.t{THREADS}.log', f'{graph}.{method}.log'):
        try:
            m = re.search(r'running time : (\d+)musec', open(os.path.join(d, name)).read())
        except OSError:
            continue
        if m:
            return int(m.group(1)) / 1e6
    return None


out_dir = os.path.join(ROOT, 'results', 'baselines')
os.makedirs(out_dir, exist_ok=True)
for method in METHODS:
    lines = ['graph\t' + '\t'.join(f'run {i + 1} (s)' for i in range(len(run_dirs)))]
    for g in GRAPHS:
        times = [running_time(d, g, method) for d in run_dirs]
        lines.append(g + '\t' + '\t'.join('' if t is None else f'{t:.6f}' for t in times))
    path = os.path.join(out_dir, f'{method}_time_t{THREADS}.tsv')
    open(path, 'w').write('\n'.join(lines) + '\n')
    print(path)
