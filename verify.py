import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
from decimal import Decimal
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SHA256 = '1d9aad1c7d6706becd425da892ba9874ba7572dd57b4831ccc35006c133f0283'
RE = '326.0'
COUNTS = (6, 5, 4, 4, 3, 1)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def number(value):
    return type(value) in (int, float) and math.isfinite(value) and abs(value) <= 1e15


def monomial(term, width, low, high):
    require(type(term) is list and len(term) == width, 'wrong monomial width')
    require(all(type(power) is int and 0 <= power <= high for power in term), 'bad exponent')
    require(low <= sum(term) <= high, 'wrong degree')
    return tuple(term)


def polynomial(terms, width, correction=False):
    require(type(terms) is list and len(terms) <= 400000, 'bad polynomial')
    seen = set()
    for coefficient, term in terms:
        require(number(coefficient), 'bad coefficient')
        key = monomial(term, width, 2 if correction else 0, 3 if correction else 2)
        require(key not in seen and not key[-1] % 2, 'repeated term or odd q power')
        seen.add(key)


def validate(data):
    require(set(data) == {'Re', 'd', 'epsilon', 'modes', 'P', 'young', 'r', 's', 'sos'}, 'keys')
    require(data['Re'] == RE and data['d'] == 2 and data['epsilon'] == '0.000001', 'parameters')
    labels = [[harmonic, branch] for harmonic, count in enumerate(COUNTS) for branch in range(count)]
    require(data['modes'] == labels, 'mode list')
    size = 2 * sum(COUNTS) - COUNTS[0]
    require(size <= 40 and data['r'] == [[] for _ in range(size)], 'Young formulation')
    require(len(data['young']) == len(data['s']) == size, 'amplitude count')
    for weight in data['young']:
        require(isinstance(weight, str) and Decimal('1e-9') <= Decimal(weight) <= 10**9, 'weight')
    polynomial(data['P'], size + 1, True)
    for bound in data['s']:
        polynomial(bound, size + 1)
    sos = data['sos']
    require(set(sos) == {'C1', 'C2', 'C3', 'C4', 'C5p', 'C5m'}, 'SOS keys')
    require(sos['C4'] == data['r'], 'unexpected matrix bound')
    groups = [sos[name] for name in ('C1', 'C2', 'C3')]
    for name in ('C5p', 'C5m'):
        require(len(sos[name]) == size, 'bound count')
        groups.extend(sos[name])
    entries = blocks = work = 0
    for group in groups:
        require(type(group) is list, 'bad block list')
        for block in group:
            require(set(block) == {'basis', 'gram'}, 'block keys')
            basis, gram = block['basis'], block['gram']
            order = len(basis)
            require(1 <= order <= 6000, 'block size')
            require(len({monomial(term, size + 1, 0, 2) for term in basis}) == order, 'basis')
            require(len(gram) == order * (order + 1) // 2 and all(map(number, gram)), 'triangle')
            blocks += 1
            entries += len(gram)
            work += order**3
    require(blocks <= 20000 and entries <= 30000000 and work <= 18 * 10**12, 'work limit')
    return {'Re': RE, 'amplitudes': size, 'blocks': blocks, 'entries': entries, 'sha256': SHA256}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--checker', type=Path)
    args = parser.parse_args()
    directory = ROOT / 'submission'
    path = directory / 'certificate.json'
    require(not path.is_symlink() and path.stat().st_size <= 200 * 2**20, 'certificate file')
    raw = path.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == SHA256, 'SHA-256 mismatch')
    print(json.dumps(validate(json.loads(raw))), flush=True)
    if args.checker:
        env = dict(os.environ, RSI_CHECK_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
        run = subprocess.run([sys.executable, '-IB', args.checker.resolve(), directory],
                             env=env, stdout=subprocess.PIPE, text=True, check=True, timeout=3600)
        print(run.stdout, end='')
        verdict = json.loads(run.stdout.splitlines()[-1])
        require(verdict['valid'] is True and verdict['Re'] == float(RE)
                and verdict['milestone'] == 'L3', 'checker did not confirm the result')


if __name__ == '__main__':
    main()
