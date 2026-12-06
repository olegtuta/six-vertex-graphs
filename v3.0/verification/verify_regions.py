"""Verify the finite F47 regions and the F48 component bound."""

import json
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import comb, isqrt
from pathlib import Path

from verify import labelled_masks, pairs


ROOT = Path(__file__).resolve().parent


def subdivide(coefficients):
    a = [coefficients[0]]
    b = [coefficients[-1]]
    while len(coefficients) > 1:
        coefficients = [(x+y)/2 for x, y in zip(coefficients, coefficients[1:])]
        a.append(coefficients[0])
        b.append(coefficients[-1])
    return a, b[::-1]


def nonnegative(coefficients, depth=10):
    if min(coefficients) > 0:
        return True
    if depth == 0 or min(coefficients[0], coefficients[-1]) <= 0:
        return False
    return all(nonnegative(child, depth-1) for child in subdivide(coefficients))


def square_root_upper(value):
    scale = 1000
    a = isqrt(value.numerator*scale**2//value.denominator)
    if Q(a, scale)**2 < value:
        a += 1
    return Q(a, scale)


def bound(sum_terms, size, radius):
    count = len(sum_terms)
    centered = [sum(i in t for t in sum_terms)-Q(size*count, 10) for i in range(10)]
    gradient = square_root_upper(sum(d*d for d in centered))
    incidence = {k: Counter(p for t in sum_terms for p in combinations(t, k)) for k in range(2, size+1)}
    pair = [[incidence[2][tuple(sorted((i, j)))] for j in range(10)] for i in range(10)]
    degree = list(map(sum, pair))
    centered_hessian = [[100*pair[i][j]-10*(degree[i]+degree[j])+sum(degree) for j in range(10)]
                        for i in range(10)]
    curvature = Q(1+max(centered_hessian[i][i]+sum(abs(centered_hessian[i][j])
                      for j in range(10) if j != i) for i in range(10)), 100)
    power_bound = Q(count, 10**size)+gradient*radius/10**(size-1)+curvature*radius**2/(2*10**(size-2))
    for k in range(3, size+1):
        norm = square_root_upper(Q(comb(10, k), 10**k)*sum(m*m for m in incidence[k].values()))
        power_bound += norm*radius**k/10**(size-k)
    mean = Q(1, 10) + {3: Q(484,1000), 4: Q(388,1000), 5: Q(317,1000)}[size]*radius
    remainder = Q((size-1)*(10-size),20)*count*mean**(size-2)*radius**2
    mean_bound = Q(count,10**size)+gradient*radius/10**(size-1)+remainder
    return min(power_bound, count*mean**size, mean_bound)


def quadratic_max(a,b,c):
    edge = max(a,b,c)/4
    if 2*max(a,b,c) >= a+b+c:
        return edge
    return max(edge, a*b*c/(2*(a*b+a*c+b*c)-(a*a+b*b+c*c)))


def f47_tables():
    radius = Q(11,200)
    motif = labelled_masks(((0,2),(0,3),(0,4),(1,3),(1,5),(4,5)))
    g6 = (ROOT / "f47-core-templates.json").read_text(encoding="ascii")
    rows = json.loads(g6)
    assert len(rows) == len({row for row, _ in rows}) == 737
    six = list(combinations(range(13), 6))
    for row, core in rows:
        assert row[0] == "L" and len(row) == 14 and len(set(core)) == 10
        indices = {v: i for i,v in enumerate(core)}
        others = sorted(set(range(13))-set(core))
        adjacency = [[0]*13 for _ in range(13)]
        for k, (j,i) in enumerate((j,i) for i in range(13) for j in range(i)):
            bit = ((ord(row[1+k//6])-63) >> (5-k%6)) & 1
            adjacency[j][i] = adjacency[i][j] = bit
        assert all(sum(adjacency[i][j] for j in core)==3 for i in core)
        assert all(sum(adjacency[i][v]*adjacency[j][v] for v in core)==1-adjacency[i][j]
                   for i,j in combinations(core,2))
        families = {t: [] for k in range(4) for t in combinations(others,k)}
        for subset in six:
            mask = sum(adjacency[subset[i]][subset[j]] << k for k,(i,j) in enumerate(pairs(6)))
            if mask in motif:
                exterior = tuple(v for v in subset if v not in indices)
                families[exterior].append(tuple(sorted(indices[v] for v in subset if v in indices)))
        assert sum(map(len, families.values())) == 166 and len(families[()]) == 60
        a = max(bound(families[t],5,radius) for t in combinations(others,1))
        b = quadratic_max(*(bound(families[t],4,radius) for t in combinations(others,2)))
        c = bound(families[tuple(others)],3,radius)
        polynomial = [12-33333*a,30-33333*b,40-33333*c/27,Q(30),Q(12)]
        bernstein = [sum(polynomial[j]*Q(comb(k,j),comb(4,j)) for j in range(k+1)) for k in range(5)]
        assert nonnegative(bernstein), row
        assert all(sum(comb(i,j)*polynomial[i] for i in range(j,5))>0 for j in range(5)), row
    print("F47: all 737 regional certificates verified at radius 11/200.", flush=True)


def f48_table():
    target = Q(125,576)
    data = [(Q(6*(n-1)*(n-2),n**3), Q(n-1,n)) for n in range(1,20)]
    data.append((Q(6*19*18,20**3),Q(1)))
    cases = 0
    for i,j in combinations_with_replacement(range(len(data)), 2):
        h,e = data[i]
        g,d = data[j]
        if (i,j) == (5,5):
            assert 15*h*e*Q(1,16)*Q(1,2)==target
            continue
        coefficients = [target]*7
        coefficients[2] -= e*g
        coefficients[4] -= h*d
        assert nonnegative(coefficients,20), (i,j)
        cases += 1
    assert cases==209
    print("F48: all 209 competing component pairs verified.", flush=True)


if __name__ == "__main__":
    f48_table()
    f47_tables()
