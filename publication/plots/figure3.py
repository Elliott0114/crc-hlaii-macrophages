"""Patient effects and equal-study intervals for Figure 3."""

import csv
import math

import numpy as np


PROGRAMS = ('resident_associated', 'inflammatory')
ENDPOINTS = ('legacy_HLAII', 'DR')


def read_effects(path):
    """Index the estimates by scientific keys, preserving every patient effect."""
    groups = {p: {} for p in PROGRAMS}
    summaries = {}
    with path.open(encoding='utf-8-sig', newline='') as stream:
        for row in csv.DictReader(stream):
            name = row['Figure panel']
            if name not in ('Figure_3A', 'Figure_3B', 'Figure_3C', 'Figure_3D'):
                continue
            panel = name[-1]
            score = row['target'] or row['program']
            endpoint = row['endpoint']
            if row['donor_id']:
                assert (panel, endpoint, row['analysis']) == ('A', 'legacy_HLAII', 'matched')
                donor = (row['study_id'], row['donor_id'])
                assert donor not in groups[score]
                groups[score][donor] = float(row['effect'])
                continue
            key = (panel, score, endpoint, row['cohort'] if panel == 'D' else '')
            triplet = tuple(float(row[k]) for k in ('estimate', 'ci_low', 'ci_high'))
            assert key not in summaries and triplet[1] < triplet[0] < triplet[2], key
            summaries[key] = triplet
            if panel == 'A' and endpoint == ENDPOINTS[0]:
                assert int(row['n_units']) == dict(zip(PROGRAMS, (43, 46)))[score]
    assert len(summaries) == 22 and [len(groups[p]) for p in PROGRAMS] == [43, 46]
    effects = {p: np.array([group[k] for k in sorted(group)]) for p, group in groups.items()}
    return effects, summaries


def swarm_positions(ax, values, row):
    """Offset points vertically to avoid overlap. All x coordinates stay exact."""
    ax.figure.canvas.draw()
    transform = ax.transData
    x = transform.transform(np.column_stack([values, np.zeros(len(values))]))[:, 0]
    unit = abs(transform.transform((0, 1))[1] - transform.transform((0, 0))[1])
    gap = 3.56 * ax.figure.dpi / 72
    offsets = np.zeros(len(values))
    placed = []
    for i in np.argsort(x, kind='stable'):
        near = [k for k in placed if abs(x[k] - x[i]) < gap]
        candidates = [0.]
        for k in near:
            dy = math.sqrt(max(0, gap**2 - (x[i] - x[k])**2))
            candidates.extend([offsets[k] + dy, offsets[k] - dy])
        offsets[i] = next(
            y for y in sorted(candidates, key=lambda y: (abs(y), y))
            if all((x[k] - x[i])**2 + (offsets[k] - y)**2 >= gap**2 - .001 for k in near)
        )
        placed.append(i)
    positions = row + (offsets - (offsets.max() + offsets.min()) / 2) / unit
    assert max(abs(positions - row)) < .43
    return positions
