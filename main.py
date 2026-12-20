"""Futoshiki Blitz solver -- bitmask domains, propagation, MRV search.

Why this is fast (the whole design in one paragraph)
----------------------------------------------------
The expensive part of Futoshiki is search, and search is only fast if
contradictions surface early.  So instead of filling cells one by one
and checking clues against filled neighbours (which discovers trouble
very late), every cell carries the set of values it can still take,
packed into one small integer bitmask (bit v-1 set = value v possible).
Four cheap deductions then run to a fixed point before any guessing:

1. Singleton elimination -- a cell reduced to one value removes that
   value from its row and column (the Latin-square rule), one AND per
   peer.
2. Inequality bounds -- for a clue a < b, a loses every value at or
   above b's largest remaining value and b loses every value at or
   below a's smallest.  This pushes information through empty cells
   along clue chains, which a filled-cells-only check cannot do.
3. Hidden singles -- if a value fits in exactly one cell of a row or
   column, that cell takes it.  Found with two bitmask accumulators
   per unit (seen / seen-twice), no per-value loops.
4. Naked pairs -- if two cells of a unit hold the same two values,
   those values leave every other cell of the unit.

Before propagation even starts, each cell's lo/hi bounds from clue
chains and givens are relaxed to a fixed point, so domains start
pre-trimmed instead of rediscovering bounds one hop at a time.

Only when propagation stalls does the solver guess, branching on the
undecided cell with the fewest candidates (MRV), ties broken toward
the cell in the most inequality clues.  Branching is binary -- assign
the favoured value (the direction the cell's clues lean), else ban
it -- so the ban branch keeps every other candidate alive for
propagation instead of re-guessing value by value.  Wrong guesses
therefore die near the top of the tree.  The full state is one flat
list of ints, so copying it for a guess is a single cheap list copy
-- no undo trail to maintain or get wrong at N <= 8.

Constant-factor choices that matter at this size (a whole batch is
milliseconds, so per-operation overhead *is* the score):

* Domains are < 256, so popcount / highest / lowest set bit and the
  inequality keep-masks are precomputed 256-entry tables -- table
  lookups instead of method calls and shifts in the inner loops.
* Clue adjacency is split into "I am smaller" / "I am larger" lists,
  so the bound loop needs no per-clue flag test; branch-cell degree
  and value lean are read off those lists' lengths only when needed,
  so setup builds no extra per-cell arrays.
* Hot-loop structures are bound as default arguments of the inner
  functions, turning closure/global lookups into local ones.
* Only rows/columns touched by a shrink are rescanned for hidden
  singles and naked pairs (dirty-unit flags); a unit nothing shrank
  in cannot gain a new single or pair, so the initial scan covers
  just the units holding givens or chain-trimmed cells, not all 2N.
* Naked-pair duplicates are counted in one pass with a small dict
  instead of list.count per pair mask.

Every puzzle has exactly one solution, so there is no "unsolvable"
or "many solutions" case to report; the solver just finds the grid,
deterministically.  In grading it reads the single file in /input
and writes the matching file in /output; run by hand with no /input
it falls back to stdin/stdout for checking the public sample.
"""

import os
import sys

# Precomputed tables for domain masks (N <= 8, so masks are < 256):
# POP = candidate count, HI = largest value in the mask (bit_length),
# LO = smallest value in the mask.  ABOVE[lo] keeps values > lo,
# BELOW[hi] keeps values < hi -- the two inequality bound masks.
POP = tuple(bin(i).count("1") for i in range(256))
HI = tuple(i.bit_length() for i in range(256))
LO = tuple((i & -i).bit_length() if i else 0 for i in range(256))
ABOVE = tuple(~((1 << lo) - 1) for lo in range(10))
BELOW = tuple((1 << (hi - 1)) - 1 if hi else 0 for hi in range(10))
DIGITS = ("0", "1", "2", "3", "4", "5", "6", "7", "8")
RANGE_MASK = tuple(
    tuple(((1 << hi) - 1) & ~((1 << (lo - 1)) - 1) if lo >= 1 and hi >= lo else 0
          for hi in range(10))
    for lo in range(10))
BITS = tuple(tuple(1 << i for i in range(8) if mask >> i & 1) for mask in range(256))

# Per-size structures cached across puzzles of the same N in one batch:
# peers[i] = cells sharing a row/column with i, units = rows + columns,
# row_of/col_unit_of = the two unit indices cell i belongs to.
_CACHE = {}


def structures(n):
    got = _CACHE.get(n)
    if got is not None:
        return got
    peers = []
    for r in range(n):
        for c in range(n):
            ps = [r * n + cc for cc in range(n) if cc != c]
            ps += [rr * n + c for rr in range(n) if rr != r]
            peers.append(tuple(ps))
    units = [tuple(r * n + c for c in range(n)) for r in range(n)]
    units += [tuple(r * n + c for r in range(n)) for c in range(n)]
    row_of = [i // n for i in range(n * n)]
    col_unit_of = [n + i % n for i in range(n * n)]
    got = (tuple(peers), tuple(units), row_of, col_unit_of)
    _CACHE[n] = got
    return got


def solve_one(n, grid, clues):
    peers, units, row_of, col_unit_of = structures(n)
    nn = n * n
    dom = [(1 << n) - 1] * nn  # candidate bitmask per cell
    smaller_than = [[] for _ in range(nn)]  # cells I must be below
    larger_than = [[] for _ in range(nn)]  # cells I must be above
    for a, b in clues:  # a < b, flat indices
        smaller_than[a].append(b)
        larger_than[b].append(a)

    def propagate(dom, stack, dirty, peers=peers, smaller_than=smaller_than, larger_than=larger_than, units=units, row_of=row_of, col_unit_of=col_unit_of, n=n, ABOVE=ABOVE, BELOW=BELOW, LO=LO, HI=HI, POP=POP):
        """Run all four deductions to a fixed point, mutating dom.

        stack: cells whose domain just shrank.  dirty: bytearray of
        unit flags needing a hidden-single / naked-pair rescan.
        Returns False the moment any domain empties (contradiction).
        """
        while True:
            while stack:
                i = stack.pop()
                d = dom[i]
                if d == 0:
                    return False
                if d & (d - 1) == 0:
                    # Singleton: its value leaves the row and column.
                    nd = ~d
                    for j in peers[i]:
                        dj = dom[j]
                        if dj & d:
                            dj &= nd
                            if dj == 0:
                                return False
                            dom[j] = dj
                            stack.append(j)
                            dirty[row_of[j]] = 1
                            dirty[col_unit_of[j]] = 1
                # i < j: j must exceed i's smallest remaining value.
                keep_mask = ABOVE[LO[d]]
                for j in smaller_than[i]:
                    dj = dom[j]
                    keep = dj & keep_mask
                    if keep != dj:
                        if keep == 0:
                            return False
                        dom[j] = keep
                        stack.append(j)
                        dirty[row_of[j]] = 1
                        dirty[col_unit_of[j]] = 1
                # j < i: j must stay below i's largest remaining value.
                keep_mask = BELOW[HI[d]]
                for j in larger_than[i]:
                    dj = dom[j]
                    keep = dj & keep_mask
                    if keep != dj:
                        if keep == 0:
                            return False
                        dom[j] = keep
                        stack.append(j)
                        dirty[row_of[j]] = 1
                        dirty[col_unit_of[j]] = 1
            todo = [u for u in range(2 * n) if dirty[u]]
            if not todo:
                return True
            for u in todo:
                dirty[u] = 0
            for u in todo:
                unit = units[u]
                seen = 0
                seen_twice = 0
                pair_masks = []
                for i in unit:
                    d = dom[i]
                    seen_twice |= seen & d
                    seen |= d
                    if POP[d] == 2:
                        pair_masks.append(d)
                # Hidden singles: values possible in exactly one cell.
                singles = seen & ~seen_twice
                if singles:
                    for i in unit:
                        d = dom[i]
                        if d & (d - 1) and d & singles:
                            bit = d & singles
                            if bit & (bit - 1):
                                return False  # two values, one cell
                            dom[i] = bit
                            stack.append(i)
                            dirty[row_of[i]] = 1
                            dirty[col_unit_of[i]] = 1
                # Naked pairs: same two values in two cells of the
                # unit are spoken for; remove them elsewhere.
                if len(pair_masks) > 1:
                    counts = {}
                    for mask in pair_masks:
                        counts[mask] = counts.get(mask, 0) + 1
                    for mask, cnt in counts.items():
                        if cnt != 2:
                            continue
                        nmask = ~mask
                        for i in unit:
                            d = dom[i]
                            if d != mask and d & mask:
                                nd = d & nmask
                                if nd == 0:
                                    return False
                                dom[i] = nd
                                stack.append(i)
                                dirty[row_of[i]] = 1
                                dirty[col_unit_of[i]] = 1

    # Chain bounds: lo/hi per cell from clue chains and givens,
    # relaxed to a fixed point, so domains start pre-trimmed and
    # propagation does not rediscover bounds one hop at a time.
    lo = [1] * nn
    hi = [n] * nn
    for i, v in enumerate(grid):
        if v:
            lo[i] = v
            hi[i] = v
    changed = True
    while changed:
        changed = False
        for a, b in clues:
            if lo[b] <= lo[a]:
                lo[b] = lo[a] + 1
                changed = True
            if hi[a] >= hi[b]:
                hi[a] = hi[b] - 1
                changed = True
    stack = []
    dirty = bytearray(2 * n)
    for i in range(nn):
        mask = RANGE_MASK[lo[i]][hi[i]] if lo[i] <= hi[i] else 0
        if mask == 0:
            return None
        if mask != dom[i]:
            dom[i] = mask
            stack.append(i)
            dirty[row_of[i]] = 1
            dirty[col_unit_of[i]] = 1
    if not propagate(dom, stack, dirty):
        return None

    def search(dom, smaller_than=smaller_than, larger_than=larger_than, row_of=row_of, col_unit_of=col_unit_of, n=n, nn=nn, POP=POP, BITS=BITS):
        # Branch on the undecided cell with fewest candidates (MRV);
        # ties go to the cell in the most inequality clues.
        best = -1
        best_size = n + 1
        best_degree = -1
        for i, d in enumerate(dom):
            s = POP[d]
            if 1 < s < best_size:
                best_size = s
                best_degree = len(smaller_than[i]) + len(larger_than[i])
                best = i
            elif s == best_size:
                deg = len(smaller_than[i]) + len(larger_than[i])
                if deg > best_degree:
                    best_degree = deg
                    best = i
        if best < 0:
            return dom  # every cell decided: the unique solution
        bits = BITS[dom[best]]
        if len(larger_than[best]) > len(smaller_than[best]):
            bits = bits[::-1]
        bit = bits[0]
        # Binary branching: assign the favoured value, else ban it.
        for assign in (True, False):
            child = dom[:]
            child[best] = bit if assign else dom[best] & ~bit
            dirty = bytearray(2 * n)
            dirty[row_of[best]] = 1
            dirty[col_unit_of[best]] = 1
            if propagate(child, [best], dirty):
                got = search(child)
                if got is not None:
                    return got
        return None

    solved = search(dom)
    return [HI[d] for d in solved]


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 1
    out_lines = []
    for _ in range(nums[0]):
        n, k = nums[pos], nums[pos + 1]
        pos += 2
        grid = nums[pos:pos + n * n]
        pos += n * n
        clues = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            clues.append((r1 * n + c1, r2 * n + c2))
        sol = solve_one(n, grid, clues)
        for r in range(n):
            out_lines.append(" ".join(DIGITS[v] for v in sol[r * n:(r + 1) * n]))
    return "\n".join(out_lines) + "\n"


def main():
    # Grading mounts one file in /input (MAKEFUN_INPUT_DIR under the
    # local process driver) and expects the answer in /output; run by
    # hand with neither, fall back to stdin/stdout.
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = run(data)
        os.makedirs(out_dir, exist_ok=True)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(result)
    else:
        sys.stdout.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
