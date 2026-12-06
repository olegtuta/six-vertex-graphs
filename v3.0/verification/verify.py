"""Recount induced densities in the rational constructions. Standard library only."""

import argparse
import csv
import json
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations
from math import factorial, lcm, prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent


@cache
def pairs(n):
    return tuple(combinations(range(n), 2))


@cache
def labelled_masks(edges):
    bit = {pair: 1 << i for i, pair in enumerate(pairs(6))}
    return frozenset(sum(bit[tuple(sorted((p[i], p[j])))] for i, j in edges)
                     for p in permutations(range(6)))


@cache
def partitions(vertices):
    if not vertices:
        return ((),)
    first, *rest = vertices
    result = []
    for parts in partitions(tuple(rest)):
        result.append(((first,),) + parts)
        for i, block in enumerate(parts):
            result.append(parts[:i] + ((first,) + block,) + parts[i+1:])
    return tuple(result)


class Graphon:
    def __init__(self, record):
        self.constant = Fraction(record["constant"]) if "constant" in record else None
        self.thinning = record.get("thinning")
        self.xor_clique = record.get("xor_clique")
        if self.xor_clique:
            self.clique_size, inner = self.xor_clique
            assert self.clique_size > 0
            self.xor_base = Graphon(inner)
            return
        if self.thinning:
            p, cells = self.thinning
            self.retention = Fraction(p)
            self.candidates = tuple(sum(1 << i for i, bit in enumerate(row) if bit) for row in cells)
            assert 0 <= self.retention <= 1 and set(sum(cells, [])) <= {0, 1}
            assert all(len(row) == len(cells) for row in cells)
            assert all(cells[i][j] == cells[j][i] for i, j in pairs(len(cells)))
            return
        if self.constant is not None:
            assert 0 <= self.constant <= 1
            return
        weights = tuple(map(Fraction, record["weights"]))
        assert weights and min(weights) >= 0 and sum(weights) > 0
        self.weights = tuple(w / sum(weights) for w in weights)
        n = len(weights)
        self.matrix = tuple(tuple(map(Fraction, row)) for row in record["matrix"])
        assert len(self.matrix) == n and all(len(row) == n for row in self.matrix)
        assert all(0 <= self.matrix[i][j] == self.matrix[j][i] <= 1 for i, j in pairs(n))
        children = record.get("children", [{"constant": str(self.matrix[i][i])} for i in range(n)])
        assert len(children) == n
        self.children = tuple(self if child == "repeat" else Graphon(child) for child in children)
        assert sum(w for w, child in zip(self.weights, self.children) if child is self and w > 0) <= 1
        assert all(not (w == 1 and child is self) for w, child in zip(self.weights, self.children))

    @cache
    def labelled(self, order, code):
        if order <= 1:
            return Fraction(1)
        if self.xor_clique:
            total = Fraction()
            for partition in partitions(tuple(range(order))):
                group_count = len(partition)
                if group_count > self.clique_size:
                    continue
                groups = {v: i for i, block in enumerate(partition) for v in block}
                mask = sum((groups[i] != groups[j]) << k for k, (i,j) in enumerate(pairs(order)))
                weight = prod(range(self.clique_size-group_count+1, self.clique_size+1))
                total += weight*self.xor_base.labelled(order, code ^ mask)
            return total/self.clique_size**order
        if self.thinning:
            return self.thinned_probability(order, code)
        if self.constant is not None:
            count = code.bit_count()
            return self.constant**count * (1-self.constant)**(len(pairs(order))-count)
        edge = [[False]*order for _ in range(order)]
        for bit, (i, j) in enumerate(pairs(order)):
            edge[i][j] = edge[j][i] = bool(code >> bit & 1)
        total = Fraction()
        carry = sum(w**order for w, child in zip(self.weights, self.children) if child is self)
        for blocks in partitions(tuple(range(order))):
            inner_codes = [sum(edge[block[i]][block[j]] << b
                               for b, (i, j) in enumerate(pairs(len(block)))) for block in blocks]
            sizes = [len(block) for block in blocks]
            cross = [[(sum(edge[u][v] for u in a for v in b), len(a)*len(b)) for b in blocks]
                     for a in blocks]
            options = []
            for size, inner_code in zip(sizes, inner_codes):
                choices = []
                for i, w in enumerate(self.weights):
                    child = self.children[i]
                    if not w or (size == order and child is self):
                        continue
                    value = w**size * child.labelled(size, inner_code)
                    if value:
                        choices.append((i, value))
                options.append(choices)

            def assign(chosen, used, value):
                k = len(chosen)
                if k == len(blocks):
                    return value
                result = Fraction()
                for cell, mass in options[k]:
                    if used >> cell & 1:
                        continue
                    factor = mass
                    for j, other in enumerate(chosen):
                        p = self.matrix[cell][other]
                        e, count = cross[k][j]
                        if p in (0, 1):
                            if e != p*count:
                                factor = 0
                                break
                        else:
                            factor *= p**e * (1-p)**(count-e)
                    if factor:
                        result += assign((*chosen, cell), used | 1 << cell, value*factor)
                return result

            total += assign((), 0, Fraction(1))
        return total/(1-carry)

    def thinned_probability(self, order, code):
        marked = {pair for bit, pair in enumerate(pairs(order)) if code >> bit & 1}
        marked |= {(j, i) for i, j in marked}
        vertices = []
        while len(vertices) < order:
            next_vertex = max((i for i in range(order) if i not in vertices),
                              key=lambda i: (sum((i, j) in marked for j in vertices),
                                             sum((i, j) in marked for j in range(order))))
            vertices.append(next_vertex)
        links = [tuple(j for j in range(i) if (vertices[i], vertices[j]) in marked) for i in range(order)]
        counts = [0]*16
        all_cells = (1 << len(self.candidates))-1

        def extend(chosen, original_edges):
            i = len(chosen)
            if i == order:
                counts[original_edges] += 1
                return
            legal = all_cells
            for j in links[i]:
                legal &= self.candidates[chosen[j]]
            while legal:
                bit = legal & -legal
                cell = bit.bit_length()-1
                legal ^= bit
                added = sum(bool(self.candidates[j] & bit) for j in chosen)
                extend((*chosen, cell), original_edges+added)

        extend((), 0)
        found = code.bit_count()
        return (self.retention**found * sum(count*(1-self.retention)**(k-found)
                for k, count in enumerate(counts) if count) / len(self.candidates)**order)


def prime(edges):
    adjacency = set(edges) | {(b, a) for a, b in edges}
    for size in range(2, 6):
        for group in combinations(range(6), size):
            if all(sum((u, v) in adjacency for v in group) in (0, size)
                   for u in range(6) if u not in group):
                return False
    return True


def density(edges, record):
    if "complement" in record:
        return density(tuple(sorted(set(pairs(6))-set(edges))), record["complement"])
    if "rook" in record:
        rows, columns, noise = record["rook"]
        allowed = labelled_masks(edges)
        edge_count = len(edges)
        wanted = next(iter(allowed))
        p = Fraction(noise)
        assert 0 <= p <= 1
        # Row and column labels are independent, with equiprobable values.
        def equality_profiles(size):
            for parts in partitions(tuple(range(6))):
                if len(parts) <= size:
                    same = {frozenset((i, j)) for block in parts for i, j in combinations(block, 2)}
                    code = sum((frozenset(pair) in same) << bit for bit, pair in enumerate(pairs(6)))
                    yield code, prod(range(size-len(parts)+1, size+1))

        coefficients = [0]*16
        col_profiles = tuple(equality_profiles(columns))
        for r, count_r in equality_profiles(rows):
            for c, count_c in col_profiles:
                formed = r | c
                if formed & ~wanted == 0:
                    coefficients[edge_count-formed.bit_count()] += count_r*count_c
        numerator = sum(count*p**i for i, count in enumerate(coefficients) if count)
        return len(allowed)*numerator*(1-p)**(15-edge_count)/(rows*columns)**6
    graphon = Graphon(record)
    masks = labelled_masks(edges)
    children = record.get("children")
    if children and all(child == "repeat" for child in children) and prime(edges):
        weights, matrix = graphon.weights, graphon.matrix
        if all(matrix[i][j] in (0, 1) for i, j in pairs(len(weights))):
            simple = tuple(tuple(map(int, row)) for row in matrix)
            uniform = len(set(weights)) == 1
            numerator = 0
            for s in combinations(range(len(weights)), 6):
                code = sum(simple[s[i]][s[j]] << k for k, (i, j) in enumerate(pairs(6)))
                if code in masks:
                    numerator += 1 if uniform else prod(weights[i] for i in s)
            if uniform:
                numerator = Fraction(numerator, len(weights)**6)
            return 720*numerator/(1-sum(w**6 for w in weights))
    edge_set = set(edges)
    code = sum(1 << k for k, pair in enumerate(pairs(6)) if pair in edge_set)
    if (graphon.constant is None and not graphon.thinning and not graphon.xor_clique
            and all(child.constant in (0, 1) for child in graphon.children)):
        size = len(graphon.weights)
        denominator = lcm(*(w.denominator for w in graphon.weights))
        masses = [int(w*denominator) for w in graphon.weights]
        if all(graphon.matrix[i][j] in (0, 1) for i, j in pairs(size)):
            cells = [[int(prob) for prob in row] for row in graphon.matrix]
            for i, child in enumerate(graphon.children):
                cells[i][i] = int(child.constant)
            numerator = 0
            for slots in combinations_with_replacement(range(size), 6):
                image = sum(cells[slots[i]][slots[j]] << k for k, (i, j) in enumerate(pairs(6)))
                if image in masks:
                    numerator += 720//prod(map(factorial, Counter(slots).values()))*prod(masses[i] for i in slots)
            return Fraction(numerator, denominator**6)
    result = len(masks) * graphon.labelled(6, code)
    Graphon.labelled.cache_clear()
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("labels", nargs="*", help="recount only the named F-number labels")
    parser.add_argument("--csv", type=Path, help="write the exact comparison")
    args = parser.parse_args()
    rows = json.loads((ROOT / "constructions.json").read_text(encoding="ascii"))["rows"]
    assert [row["label"] for row in rows] == [f"F{i:02}" for i in range(78)]
    covered = set()
    output = []
    for row in rows:
        edges = tuple(map(tuple, row["edges"]))
        orbit = labelled_masks(edges)
        dual = {32767 ^ code for code in orbit}
        assert not covered.intersection(orbit | dual)
        covered.update(orbit | dual)
        label = row["label"]
        if args.labels and label not in args.labels:
            continue
        value = density(edges, row["construction"])
        assert value == Fraction(row["density"]), label
        comparison = row.get("v4_printed_lower")
        status = "above" if comparison and value > Fraction(comparison)+Fraction(1, 20000000000) else ""
        output.append((label, str(value), comparison, row.get("v4_printed_numerical_upper"), status))
        print(f"{label}  {float(value):.12f}  {status}", flush=True)
    assert len(covered) == 32768
    if args.labels:
        assert {row[0] for row in output} == set(args.labels)
    if args.csv:
        with args.csv.open("w", encoding="ascii", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("motif", "exact_construction_density", "v4_printed_lower",
                             "v4_printed_numerical_upper", "above_printed_lower_at_table_precision"))
            writer.writerows(output)


if __name__ == "__main__":
    main()
