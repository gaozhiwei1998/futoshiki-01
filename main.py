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

Only when propagation stalls does the solver guess, branching on the
undecided cell with the fewest candidates (MRV), ties broken toward
the cell in the most inequality clues, and trying values in the
direction its clues lean (a cell that must be smaller than its
neighbours tries small values first).  Wrong guesses therefore die
near the top of the tree.  The full state is one flat list of ints,
so copying it for a guess is a single cheap list copy -- no undo
trail to maintain or get wrong at N <= 8.

Work is never repeated blindly: a stack holds cells whose domain
just shrank, and only rows/columns touched by a shrink are rescanned
for hidden singles and naked pairs (dirty-unit flags).

Every puzzle has exactly one solution, so there is no "unsolvable"
or "many solutions" case to report; the solver just finds the grid,
deterministically.  In grading it reads the single file in /input
and writes the matching file in /output; run by hand with no /input
it falls back to stdin/stdout for checking the public sample.
"""

import os
import sys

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
            peers.append(ps)
    units = [[r * n + c for c in range(n)] for r in range(n)]
    units += [[r * n + c for r in range(n)] for c in range(n)]
    row_of = [i // n for i in range(n * n)]
    col_unit_of = [n + i % n for i in range(n * n)]
    got = (peers, units, row_of, col_unit_of)
    _CACHE[n] = got
    return got


def solve_one(n, grid, clues):
    peers, units, row_of, col_unit_of = structures(n)
    dom = [(1 << n) - 1] * (n * n)  # candidate bitmask per cell
    ineq = [[] for _ in range(n * n)]  # (other cell, I am the smaller)
    degree = [0] * (n * n)  # inequality clues touching each cell
    for a, b in clues:  # a < b, flat indices
        ineq[a].append((b, True))
        ineq[b].append((a, False))
        degree[a] += 1
        degree[b] += 1

    def propagate(dom, stack, dirty):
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
                    for j in peers[i]:
                        dj = dom[j]
                        if dj & d:
                            dj &= ~d
                            if dj == 0:
                                return False
                            dom[j] = dj
                            stack.append(j)
                            dirty[row_of[j]] = 1
                            dirty[col_unit_of[j]] = 1
                for j, i_is_smaller in ineq[i]:
                    dj = dom[j]
                    if i_is_smaller:
                        # i < j: j must exceed i's smallest value.
                        lo = (d & -d).bit_length()
                        keep = dj & ~((1 << lo) - 1)
                    else:
                        # j < i: j must stay below i's largest value.
                        hi = d.bit_length()
                        keep = dj & ((1 << (hi - 1)) - 1)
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
            changed = False
            for u in todo:
                unit = units[u]
                seen = 0
                seen_twice = 0
                pair_masks = []
                for i in unit:
                    d = dom[i]
                    seen_twice |= seen & d
                    seen |= d
                    if d.bit_count() == 2:
                        pair_masks.append(d)
                # Hidden singles: values possible in exactly one cell.
                singles = seen & ~seen_twice
                if singles:
                    for i in unit:
                        d = dom[i]
                        if d & (d - 1) and d & singles:
                            bit = d & singles
                            dom[i] = bit & -bit
                            stack.append(i)
                            dirty[row_of[i]] = 1
                            dirty[col_unit_of[i]] = 1
                            changed = True
                # Naked pairs: same two values in two cells of the
                # unit are spoken for; remove them elsewhere.
                done = set()
                for mask in pair_masks:
                    if mask in done:
                        continue
                    done.add(mask)
                    if pair_masks.count(mask) == 2:
                        for i in unit:
                            d = dom[i]
                            if d != mask and d & mask:
                                nd = d & ~mask
                                if nd == 0:
                                    return False
                                dom[i] = nd
                                stack.append(i)
                                dirty[row_of[i]] = 1
                                dirty[col_unit_of[i]] = 1
                                changed = True
            if not changed and not stack:
                return True

    stack = []
    for i, v in enumerate(grid):
        if v:
            dom[i] = 1 << (v - 1)
            stack.append(i)
    # Seed clue endpoints too, so bounds flow along chains that no
    # given number touches.
    for a, b in clues:
        stack.append(a)
        stack.append(b)
    if not propagate(dom, stack, bytearray(b"\x01") * (2 * n)):
        return None

    def search(dom):
        # Branch on the undecided cell with fewest candidates (MRV);
        # ties go to the cell in the most inequality clues.
        best = -1
        best_size = n + 1
        best_degree = -1
        for i, d in enumerate(dom):
            s = d.bit_count()
            if 1 < s < best_size or (s == best_size and degree[i] > best_degree):
                best_size = s
                best_degree = degree[i]
                best = i
        if best < 0:
            return dom  # every cell decided: the unique solution
        bits = []
        d = dom[best]
        while d:
            bit = d & -d
            d ^= bit
            bits.append(bit)
        # Try values in the direction this cell's clues lean: mostly
        # "greater than" neighbours means large values first.
        smaller = sum(1 for _, is_smaller in ineq[best] if is_smaller)
        if len(ineq[best]) - smaller > smaller:
            bits.reverse()
        for bit in bits:
            child = dom[:]  # flat int list: copy is the undo trail
            child[best] = bit
            dirty = bytearray(2 * n)
            dirty[row_of[best]] = 1
            dirty[col_unit_of[best]] = 1
            if propagate(child, [best], dirty):
                got = search(child)
                if got is not None:
                    return got
        return None

    solved = search(dom)
    return [d.bit_length() for d in solved]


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
            out_lines.append(" ".join(map(str, sol[r * n:(r + 1) * n])))
    return "\n".join(out_lines) + "\n"


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = run(data)
        os.makedirs("/output", exist_ok=True)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open("/output/" + out_name, "w") as fh:
            fh.write(result)
    else:
        sys.stdout.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
