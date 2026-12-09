import os
for key in ['OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS']:
    os.environ[key] = '1'
import argparse
import json
from pathlib import Path
import numpy as np


def verify():
    rng = np.random.default_rng(20261209)
    records = []
    for n in [1, 2, 4, 8]:
        for case in range(12):
            mu = rng.uniform(0, .3, n)
            h = rng.normal(size=n)
            b = rng.normal(size=n)
            lower, upper = sorted(rng.uniform(.1, 10, 2))
            rl = 1 / (1 + lower - mu)
            ru = 1 / (1 + upper - mu)
            delta = rl ** 2 - ru ** 2
            centre = -.5 * np.sum(h * b * (rl ** 2 + ru ** 2))
            radius = .5 * np.sqrt(np.sum(h * h * delta) * np.sum(b * b * delta))
            parameter = np.linspace(lower, upper, 101)
            derivative = -np.sum(h[:, None] * b[:, None] / (1 + parameter[None, :] - mu[:, None]) ** 2, axis=0)
            excess = max(float(np.max(centre - radius - derivative)), float(np.max(derivative - centre - radius)), 0)
            assert excess < 1e-12
            if n == 1:
                assert max(abs(min(derivative) - (centre - radius)), abs(max(derivative) - (centre + radius))) < 1e-12
            records.append({'dimension': n, 'case': case, 'coverage_excess': excess})
    mu = np.array([.1, .1, .2, .2])
    h = rng.normal(size=4)
    b = rng.normal(size=4)
    rotation = np.eye(4)
    for start in [0, 2]:
        angle = rng.uniform(0, 6.28)
        rotation[start:start + 2, start:start + 2] = [[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]]

    def interval(gradient, load):
        rl = 1 / (1 + .1 - mu)
        ru = 1 / (1 + 10 - mu)
        delta = rl ** 2 - ru ** 2
        return np.array([-.5 * np.sum(gradient * load * (rl ** 2 + ru ** 2)), .5 * np.sqrt(np.sum(gradient * gradient * delta) * np.sum(load * load * delta))])

    drift = float(np.max(abs(interval(h, b) - interval(h @ rotation, rotation.T @ b))))
    assert drift < 1e-12
    return {'status': 'PASS', 'cases': 48, 'derivative_samples': 4848, 'scalar_endpoint_exactness_checks': 12, 'repeated_eigenspace_rotation_drift': drift, 'maximum_coverage_excess': max(item['coverage_excess'] for item in records), 'records': records}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    result = verify()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2), encoding='utf-8')
    print(json.dumps({key: value for key, value in result.items() if key != 'records'}, indent=2))
