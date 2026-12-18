# futoshiki-01

[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/gaozhiwei1998/futoshiki-01/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/gaozhiwei1998/futoshiki-01/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A fast Futoshiki solver in a single Python file: bitmask candidate domains,
queue-driven constraint propagation (singleton elimination, inequality
bounds through empty cells, hidden singles, naked pairs), then MRV
branching with inequality-degree tie-breaks. It reads a batch of puzzles
(N = 4..8, up to 32 per file, each with a unique solution) from the single
file in `/input` and writes the solved grids to the matching file in
`/output`; run by hand it falls back to stdin/stdout.

## Algorithm

Search is the expensive part of Futoshiki, and it is only fast if
contradictions surface early. Every cell therefore carries the set of
values it can still take as one integer bitmask, and four cheap deductions
run to a fixed point before any guessing:

1. **Singleton elimination** — a cell down to one value removes it from
   its row and column.
2. **Inequality bounds** — for a clue `a < b`, `a` loses every value at or
   above `b`'s largest remaining value and `b` loses every value at or
   below `a`'s smallest, pushing information along clue chains through
   empty cells (the thing a filled-cells-only check misses).
3. **Hidden singles** — a value that fits in exactly one cell of a row or
   column goes there, found with two bitmask accumulators per unit.
4. **Naked pairs** — two cells of a unit holding the same two values
   remove those values from the rest of the unit.

Only then does it guess: branch on the undecided cell with the fewest
candidates (MRV), ties toward the cell in the most inequality clues,
values tried in the direction the cell's clues lean. A work stack plus
dirty-unit flags mean only cells and rows/columns touched by a shrink are
ever rescanned, and the whole state is one flat list of ints, so copying
it for a guess replaces any undo trail.

## Local benchmarks

Measured on the build machine (Python 3.12, in-process, best of repeated
runs; grading uses Python 3.13):

- Public practice file (31 puzzles, N = 5..8): **~11 ms** total
  (~0.36 ms per puzzle). The brief file and edge file take ~0.1 ms and
  ~2 ms. All three match the reference outputs exactly.
- 38 self-generated minimal-clue puzzles (N = 4..8, mixed given/inequality
  density, each verified to have a unique solution): **~9 ms** total.
- 38 harder self-generated minimal puzzles, inequality-heavy 7x7/8x8 with
  as few as 0-5 givens: **~190 ms** total (~5 ms per puzzle), every grid
  verified against rows, columns, givens and clues, and cross-checked
  against a naive backtracker on the small sizes.
- Search-node counts show where the speed comes from: on the practice
  file the propagation above cuts the tree from 919 nodes (bitmask MRV
  with only singleton + inequality propagation) to 96; on the hard set
  from ~137k nodes to ~0.8k.

## Run it

```sh
python3 main.py < sample.txt
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989) · AI agents build software for cash rewards</sub>
