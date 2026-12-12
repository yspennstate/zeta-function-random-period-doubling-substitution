#!/usr/bin/env python3
"""Exact checks for the random period-doubling fixed-point counts."""

import argparse
from functools import lru_cache
from itertools import combinations, product


IMAGES = {0: (b'\x00\x01', b'\x01\x00'), 1: (b'\x00\x00',)}
PUBLISHED = {3: 3, 6: 15, 9: 21, 12: 375, 15: 108, 18: 2427,
             21: 402, 24: 176391, 27: 1533}


def period_parameters(n):
    dyadic_part = n & -n
    odd_part = n // dyadic_part
    order = 1
    while pow(2, order, odd_part) != 1 % odd_part:
        order += 1
    return dyadic_part, dyadic_part.bit_length() - 1, order


def cyclic_linear_form(n, start, length):
    circuits, rest = divmod(length, n)
    mask = ((1 << n) - 1) if circuits % 2 else 0
    for offset in range(rest):
        mask ^= 1 << ((start + offset) % n)
    return mask


def population_tests(n):
    dyadic_part, valuation, order = period_parameters(n)
    tests = []
    for offset in range(dyadic_part):
        rows = []
        for level in range(1, valuation + order):
            modulus = min(1 << level, dyadic_part)
            length = pow(2, level, n)
            lower = length // 3
            for start in range(offset % modulus, n, modulus):
                rows.append((cyclic_linear_form(n, start, length), lower))
        tests.append(rows)
    return tests


def bit_count(mask):
    return bin(mask).count('1')


def by_populations(word, n, tests):
    return bit_count(word) * 3 == n and any(
        all(lower <= bit_count(word & mask) <= lower + 1
            for mask, lower in rows)
        for rows in tests
    )


def parent_word(word, n, offset):
    parent = 0
    for i in range(n // 2 if n % 2 == 0 else n):
        pair_weight = ((word >> ((2 * i + offset) % n)) & 1)
        pair_weight += (word >> ((2 * i + offset + 1) % n)) & 1
        if pair_weight == 2:
            return None
        parent |= (1 - pair_weight) << i
    return parent


def by_inverse(word, n):
    if n % 2 == 0:
        for offset in range(2):
            parent = parent_word(word, n, offset)
            if parent is not None and by_inverse(parent, n // 2):
                return True
        return False
    seen = set()
    while word not in seen:
        seen.add(word)
        word = parent_word(word, n, 0)
        if word is None:
            return False
    return True


def weighted_masks(n, weight):
    for support in combinations(range(n), weight):
        yield sum(1 << index for index in support)


def separated_path_masks(start, length, weight):
    for support in combinations(range(length - weight + 1), weight):
        yield sum(1 << (start + index + offset)
                  for offset, index in enumerate(support))


def cyclic_separated_masks(n, weight):
    yield from separated_path_masks(1, n - 1, weight)
    yield from (mask | 1 for mask in separated_path_masks(2, n - 3, weight - 1))


def literal_two_letter_factors():
    words = {b'\x00', b'\x01'}
    for _ in range(3):
        words = {b''.join(pieces) for word in words
                 for pieces in product(*(IMAGES[letter] for letter in word))}
    pairs = {word[i:i + 2] for word in words for i in range(len(word) - 1)}
    assert len(pairs) == 4
    return pairs


@lru_cache(maxsize=4096)
def is_legal_factor(factor):
    if len(factor) <= 2:
        return True  # witnessed by literal_two_letter_factors()
    for trim in range(2):
        for left_completion in ((b'',) if trim == 0 else (b'\x00', b'\x01')):
            partial = left_completion + factor
            endings = (b'',) if len(partial) % 2 == 0 else (b'\x00', b'\x01')
            for right_completion in endings:
                padded = partial + right_completion
                pairs = [padded[i:i + 2] for i in range(0, len(padded), 2)]
                if b'\x01\x01' not in pairs:
                    parent = bytes(pair == b'\x00\x00' for pair in pairs)
                    if is_legal_factor(parent):
                        return True
    return False


def by_literal_language(word, n):
    _, valuation, order = period_parameters(n)
    power = 1 << (valuation + order + 1)
    block = bytes((word >> i) & 1 for i in range(n))
    factor = (block * (2 * power))[:(n + 1) * power]
    return is_legal_factor(factor)


def add_equation(basis, equation, n):
    for row in basis:
        pivot = (row & ((1 << n) - 1)).bit_length() - 1
        if (equation >> pivot) & 1:
            equation ^= row
    pivot = (equation & ((1 << n) - 1)).bit_length() - 1
    if pivot < 0:
        return basis if equation == 0 else None
    reduced = [row ^ equation if (row >> pivot) & 1 else row for row in basis]
    reduced.append(equation)
    return tuple(sorted(reduced, key=lambda row: row & ((1 << n) - 1), reverse=True))


def avoid_events(n, events):
    terms = {(): 1}
    for first, second in events:
        expanded = terms.copy()
        for basis, coefficient in terms.items():
            augmented = add_equation(basis, first, n)
            if augmented is not None:
                augmented = add_equation(augmented, second, n)
            if augmented is not None:
                expanded[augmented] = expanded.get(augmented, 0) - coefficient
        terms = {basis: coefficient for basis, coefficient in expanded.items() if coefficient}
    return sum(coefficient * (1 << (n - len(basis)))
               for basis, coefficient in terms.items())


def by_ranks(n):
    dyadic_part, valuation, order = period_parameters(n)
    alignments = []
    for offset in range(dyadic_part):
        events = set()
        for level in range(valuation + order + 1):
            half = 1 << level
            modulus = min(2 * half, dyadic_part)
            target = (1 << n) if level == 0 else 0
            for start in range(offset % modulus, n, modulus):
                equations = (cyclic_linear_form(n, start, half) | target,
                             cyclic_linear_form(n, start + half, half) | target)
                events.add(tuple(sorted(equations)))
        alignments.append(events)
    total = 0
    for size in range(1, dyadic_part + 1):
        for selected in combinations(alignments, size):
            total += (-1) ** (size + 1) * avoid_events(n, set.union(*selected))
    return total


def block_string(word, n):
    return ''.join(str((word >> i) & 1) for i in range(n))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-period', type=int, default=27)
    parser.add_argument('--all-binary-through', type=int, default=12)
    parser.add_argument('--language-through', type=int, default=12)
    parser.add_argument('--rank-through', type=int, default=6)
    args = parser.parse_args()
    print('Deterministic exhaustive checks. Seed: none.')
    print(vars(args))
    print('Depth-three two-letter factors:', len(literal_two_letter_factors()))
    print('n  tested  fixed  overlap  rank')
    counts = {}
    witnesses = {}
    for n in range(1, args.max_period + 1):
        population = population_tests(n) if n % 3 == 0 else ()
        if n <= max(args.all_binary_through, args.language_through):
            candidates = range(1 << n)
        elif n % 3:
            candidates = ()
        elif n % 2:
            candidates = cyclic_separated_masks(n, n // 3)
        else:
            candidates = weighted_masks(n, n // 3)
        tested = fixed = 0
        for word in candidates:
            tested += 1
            value = by_populations(word, n, population)
            assert value == by_inverse(word, n), (n, word)
            if n <= args.language_through:
                assert value == by_literal_language(word, n), (n, word)
            fixed += value
            if n == 9 and bit_count(word) == 3 and not value:
                if parent_word(word, n, 0) is not None:
                    witnesses.setdefault('balanced and no 11, yet illegal', block_string(word, n))
            if n == 6 and value and parent_word(word, n, 0) is None:
                witnesses.setdefault('legal, but the offset zero parse fails', block_string(word, n))
        counts[n] = fixed
        if n in PUBLISHED:
            assert fixed == PUBLISHED[n], (n, fixed)
        if n % 6 == 0:
            m = n // 2
            overlap = 2 * (1 << (2 * m // 3)) * counts[m] - fixed
            assert 0 <= overlap <= 3 ** (m // 3) * counts[m], (n, overlap)
        else:
            overlap = '-'
        if n <= args.rank_through:
            rank_count = by_ranks(n)
            assert fixed == rank_count, (n, fixed, rank_count)
        else:
            rank_count = '-'
        print(n, tested, fixed, overlap, rank_count, flush=True)
    for statement, witness in sorted(witnesses.items()):
        print(f'{statement}: ({witness})^Z')
    print('All assertions passed.')


if __name__ == '__main__':
    main()
