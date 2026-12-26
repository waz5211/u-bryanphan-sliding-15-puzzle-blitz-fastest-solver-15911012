#!/usr/bin/env python3
"""Optimal 15-puzzle solver.

Exact bucket A* search guided by additive (disjoint) pattern databases.
Tiles are split into groups of five; for each group a precomputed table
(tables.txt, lzma-compressed and base64-encoded) gives, for every placement
of the group's tiles, the fewest moves of those tiles needed to bring them
home (minimised over the blank's starting cell), stored as
(value - Manhattan sum) // 2 packed two entries per byte.  The sum over the
three groups of a division is an admissible, consistent heuristic; several
divisions are used (each stored division and its transpose, which reuses
the same tables) and the heuristic is their maximum.  A* therefore proves
optimality: it returns only when the solved board is taken from the lowest
f bucket, i.e. no shorter solution can exist.
"""

import base64
import lzma
import os
import sys

# Each base division partitions tiles 1..15 into three groups of five.
BASE_DIVISIONS = [
    [[1, 2, 5, 13, 9], [3, 4, 7, 8, 6], [10, 11, 12, 14, 15]],
    [[1, 2, 5, 6, 9], [3, 4, 7, 8, 12], [10, 11, 13, 14, 15]],
    [[1, 2, 3, 4, 7], [5, 6, 9, 10, 13], [8, 11, 12, 14, 15]],
    [[5, 7, 15, 11, 3], [1, 4, 13, 8, 12], [9, 2, 6, 10, 14]],
    [[14, 15, 1, 6, 2], [3, 9, 4, 8, 12], [10, 13, 11, 7, 5]],
    [[1, 2, 6, 7, 11], [3, 4, 8, 12, 15], [5, 9, 10, 13, 14]],
]

# Divisions kept per board: the ones whose root heuristic is largest.
# (Each base division also gives its transpose, so there are twice as many
# candidate divisions as base divisions; keeping the best few trades a
# little search for much cheaper heuristic updates.)
KEEP_DIVISIONS = 6

NEIGHBORS = []
for _p in range(16):
    _r, _c = divmod(_p, 4)
    _ns = []
    if _r > 0:
        _ns.append(_p - 4)
    if _r < 3:
        _ns.append(_p + 4)
    if _c > 0:
        _ns.append(_p - 1)
    if _c < 3:
        _ns.append(_p + 1)
    NEIGHBORS.append(tuple(_ns))

TRANSPOSE = [(p % 4) * 4 + p // 4 for p in range(16)]
IDENTITY = list(range(16))
GOAL_BC = 0x0FEDCBA987654321


def load_tables():
    """Return list of bytes tables, one per (base division, group).

    Entry [code] is the residual (value - Manhattan sum) // 2 for the
    placement encoded by code (one nibble per tile slot, slot order as in
    BASE_DIVISIONS).  The file holds the nibble-packed tables concatenated,
    lzma-compressed and base64-encoded as text.
    """
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "tables.txt")
    with open(path, "rb") as fh:
        blob = fh.read()
    raw = lzma.decompress(base64.b64decode(b"".join(blob.split())))
    tables = []
    packed_len = (1 << 20) // 2
    low = bytes(b & 15 for b in range(256))
    high = bytes(b >> 4 for b in range(256))
    for i in range(len(BASE_DIVISIONS) * 3):
        packed = raw[i * packed_len:(i + 1) * packed_len]
        table = bytearray(1 << 20)
        table[0::2] = packed.translate(low)
        table[1::2] = packed.translate(high)
        tables.append(bytes(table))
    return tables


class Solver:
    def __init__(self, tables):
        self.tables = tables
        # Divisions: for each base division, identity and transpose.
        # A division is (transform, groups) where groups[g] lists the actual
        # tiles tracked in each slot; the code nibble for a slot is
        # transform[position of tile], and the table is the base group's.
        self.divisions = []
        for base in BASE_DIVISIONS:
            self.divisions.append((IDENTITY, base))
            transposed = [[TRANSPOSE[t - 1] + 1 for t in group] for group in base]
            self.divisions.append((TRANSPOSE, transposed))
        self.nd = len(self.divisions)
        # Per tile, per division: (flat group index, shift, transform,
        # table, md-by-cell tuple for that slot).
        self.tile_slots = {}
        for tile in range(1, 16):
            slots = []
            for d, (transform, groups) in enumerate(self.divisions):
                base = BASE_DIVISIONS[d // 2]
                for g, group in enumerate(groups):
                    if tile in group:
                        slot = group.index(tile)
                        base_tile = base[g][slot]
                        goal_r, goal_c = divmod(base_tile - 1, 4)
                        md_by_cell = tuple(
                            abs(goal_r - transform[cell] // 4)
                            + abs(goal_c - transform[cell] % 4)
                            for cell in range(16)
                        )
                        table = tables[(d // 2) * 3 + g]
                        md_delta = tuple(md_by_cell[a] - md_by_cell[b]
                                         for a in range(16) for b in range(16))
                        slots.append((d * 3 + g, 4 * slot, tuple(transform),
                                      table, md_delta))
            self.tile_slots[tile] = tuple(slots)

    def solve(self, board):
        pos = [0] * 16
        for p, t in enumerate(board):
            pos[t] = p
        bc0 = 0
        for p, t in enumerate(board):
            bc0 |= t << (4 * p)
        if bc0 == GOAL_BC:
            return 0
        # Root heuristic for every candidate division, then keep the best few.
        root = []
        for d, (transform, groups) in enumerate(self.divisions):
            base = BASE_DIVISIONS[d // 2]
            codes = []
            gvals = []
            gmds = []
            ph = 0
            for g, group in enumerate(groups):
                code = 0
                md = 0
                for slot, tile in enumerate(group):
                    cell = pos[tile]
                    code |= transform[cell] << (4 * slot)
                    base_tile = base[g][slot]
                    md += (abs((base_tile - 1) // 4 - transform[cell] // 4)
                           + abs((base_tile - 1) % 4 - transform[cell] % 4))
                value = md + 2 * self.tables[(d // 2) * 3 + g][code]
                codes.append(code)
                gmds.append(md)
                gvals.append(value)
                ph += value
            root.append((ph, d, codes, gvals, gmds))
        root.sort(key=lambda item: -item[0])
        kept = root[:KEEP_DIVISIONS]
        h0 = kept[0][0]
        codes0 = []
        gvals0 = []
        gmds0 = []
        ph0 = []
        # Compact per-tile slot list over kept divisions only.
        tile_slots = {tile: [] for tile in range(1, 16)}
        for compact_d, (ph, d, codes, gvals, gmds) in enumerate(kept):
            codes0.extend(codes)
            gvals0.extend(gvals)
            gmds0.extend(gmds)
            ph0.append(ph)
            for tile in range(1, 16):
                for idx, shift, transform, table, md_delta in self.tile_slots[tile]:
                    if idx // 3 == d:
                        tile_slots[tile].append(
                            (compact_d * 3 + idx % 3, compact_d, shift,
                             transform, table, md_delta))
        # Bucket A*: buckets indexed by f = g + h, LIFO inside a bucket.
        # The heuristic is admissible but not consistent (each table is
        # minimised over the blank's cell), so a child can land in a lower
        # bucket than its parent; the bucket pointer then moves back.
        # State: (board code, blank, prev blank, g, codes, gvals, gmds, ph)
        buckets = [[] for _ in range(256)]
        buckets[h0].append((bc0, pos[0], -1, 0, codes0, gvals0, gmds0, ph0))
        best = {bc0: 0}
        neighbors = NEIGHBORS
        f = h0
        while f < 256:
            bucket = buckets[f]
            lower = -1
            while bucket:
                bc, blank, prev, g, codes_t, gvals_t, gmds_t, ph_t = bucket.pop()
                if best.get(bc, 999) < g:
                    continue
                if bc == GOAL_BC:
                    return g
                ng = g + 1
                neigh = []
                for nb in neighbors[blank]:
                    if nb == prev:
                        continue
                    tile = (bc >> (4 * nb)) & 15
                    new_codes = list(codes_t)
                    new_gvals = list(gvals_t)
                    new_gmds = list(gmds_t)
                    new_ph = list(ph_t)
                    delta_index = blank * 16 + nb
                    for idx, cd, shift, transform, table, md_delta in tile_slots[tile]:
                        new_code = (codes_t[idx] & ~(15 << shift)) | (transform[blank] << shift)
                        new_md = gmds_t[idx] + md_delta[delta_index]
                        new_value = new_md + 2 * table[new_code]
                        new_codes[idx] = new_code
                        new_gmds[idx] = new_md
                        new_ph[cd] += new_value - gvals_t[idx]
                        new_gvals[idx] = new_value
                    neigh.append((max(new_ph), nb, tile, new_codes,
                                  new_gvals, new_gmds, new_ph))
                neigh.sort(key=lambda item: -item[0])
                for nh, nb, tile, ncodes, ngvals, ngmds, nph in neigh:
                    nbc = bc ^ (tile << (4 * nb)) ^ (tile << (4 * blank))
                    if best.get(nbc, 999) <= ng:
                        continue
                    best[nbc] = ng
                    nf = ng + nh
                    buckets[nf].append((nbc, nb, blank, ng, ncodes,
                                        ngvals, ngmds, nph))
                    if nf < f and (lower < 0 or nf < lower):
                        lower = nf
                if lower >= 0:
                    break
            f = lower if lower >= 0 else f + 1
        raise RuntimeError("no solution found")


def solve_text(text, solver):
    numbers = [int(tok) for tok in text.split()]
    answers = []
    for i in range(0, len(numbers) - 15, 16):
        answers.append(str(solver.solve(numbers[i:i + 16])))
    return "".join(answer + "\n" for answer in answers)


def main():
    solver = Solver(load_tables())
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = []
    try:
        names = sorted(name for name in os.listdir(in_dir) if name.endswith(".in"))
    except OSError:
        names = []
    if names:
        os.makedirs(out_dir, exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
                text = fh.read()
            out_name = name[:-3] + ".out"
            with open(os.path.join(out_dir, out_name), "w", encoding="utf-8") as fh:
                fh.write(solve_text(text, solver))
    else:
        sys.stdout.write(solve_text(sys.stdin.read(), solver))


if __name__ == "__main__":
    main()
