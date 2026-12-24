"""Exact minimum set cover, batch solver.

Method (chosen after benchmarking against a branch-and-bound variant and
several lower-bound schemes on the public practice files and generated
hard instances):
  * reductions: duplicate/dominated set removal, essential elements,
    dominated-element removal, iterated to a fixed point;
  * upper bound from four greedy variants;
  * iterative-deepening DFS on the decision problem "cover with k sets",
    branching on the uncovered element covered by the fewest sets,
    candidates ordered by actual gain;
  * pruning: maximal-packing lower bound (with early exit and a
    tight-packing candidate filter), set-size capacity bound, a
    minimum-gain candidate filter, memoised failures, k=1/k=2 fast paths.

Input: the grader places one file in /input and expects the answer in
/output with the same stem; locally the batch may also come from stdin.
"""
import os
import sys


def reduce_instance(U, masks):
    """Return (taken, uncovered, masks) or None if uncoverable."""
    full = (1 << U) - 1
    masks = list({m for m in masks if m})
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return None
    taken = 0
    uncovered = full
    while True:
        red = sorted({m & uncovered for m in masks if m & uncovered},
                     key=lambda m: -m.bit_count())
        kept = []
        for m in red:
            if not any(m & ~k == 0 for k in kept):
                kept.append(m)
        masks = kept
        elems = []
        mm = uncovered
        while mm:
            b = mm & -mm
            elems.append(b.bit_length() - 1)
            mm ^= b
        covmask = {e: 0 for e in elems}
        for i, m in enumerate(masks):
            x = m
            while x:
                b = x & -x
                e = b.bit_length() - 1
                if e in covmask:
                    covmask[e] |= 1 << i
                x ^= b
        ess = set()
        for e in elems:
            c = covmask[e]
            if c and (c & (c - 1)) == 0:
                ess.add(c.bit_length() - 1)
        if ess:
            for i in ess:
                if masks[i] & uncovered:
                    uncovered &= ~masks[i]
                    taken += 1
            if uncovered == 0:
                return taken, 0, []
            continue
        # dominated element b: some a != b whose covering sets all cover b,
        # so covering a automatically covers b; b can be dropped.
        drop = 0
        for b in elems:
            cb = covmask[b]
            for a in elems:
                if a != b and covmask[a] & ~cb == 0:
                    if covmask[a] != cb or a < b:
                        drop |= 1 << b
                        break
        if drop:
            uncovered &= ~drop
            if uncovered == 0:
                return taken, 0, []
            continue
        return taken, uncovered, masks


def solve_one(U, masks):
    r = reduce_instance(U, masks)
    if r is None:
        return -1
    taken, uncovered, masks = r
    if uncovered == 0:
        return taken
    cover = [[] for _ in range(U)]
    neigh = [0] * U
    for m in masks:
        x = m
        while x:
            b = x & -x
            e = b.bit_length() - 1
            cover[e].append(m)
            neigh[e] |= m
            x ^= b
    for e in range(U):
        cover[e].sort(key=lambda m: -m.bit_count())
    cover_n = [len(c) for c in cover]
    sizes = sorted((m.bit_count() for m in masks), reverse=True)
    cap = [0]
    for s in sizes:
        cap.append(cap[-1] + s)
    elems = [e for e in range(U) if (uncovered >> e) & 1]
    branch_order = [(1 << e, e) for e in sorted(elems, key=lambda e: cover_n[e])]
    pack_pairs = [(1 << e, neigh[e])
                  for e in sorted(elems, key=lambda e: (neigh[e] & uncovered).bit_count())]

    def greedy(pow_):
        unc = uncovered
        c = 0
        while unc:
            best = None
            bk = -1.0
            for m in masks:
                g = (m & unc).bit_count()
                if g:
                    key = g ** pow_
                    if key > bk:
                        bk, best = key, m
            unc &= ~best
            c += 1
        return c

    ub = min(greedy(p) for p in (1.0, 1.5, 2.0, 3.0))

    def packing(unc, k):
        c = 0
        rest = unc
        pmask = 0
        for bit, nb in pack_pairs:
            if rest & bit:
                c += 1
                pmask |= bit
                if c > k:
                    return c, pmask
                rest &= ~nb
                if not rest:
                    break
        return c, pmask

    bits0 = uncovered.bit_count()
    lb_cap = 0
    while cap[lb_cap] < bits0:
        lb_cap += 1
    lb = max(packing(uncovered, 99)[0], lb_cap)
    if lb >= ub:
        return taken + ub
    failed = {}

    def dfs(unc, k):
        if unc == 0:
            return True
        if k == 0:
            return False
        pc, pmask = packing(unc, k)
        if pc > k:
            return False
        bits = unc.bit_count()
        if cap[k] < bits:
            return False
        prev = failed.get(unc)
        if prev is not None and prev >= k:
            return False
        for bit, e in branch_order:
            if unc & bit:
                be = e
                break
        cands = cover[be]
        if k == 1:
            for m in cands:
                if m & unc == unc:
                    return True
            failed[unc] = k
            return False
        min_gain = bits - cap[k - 1]
        scored = sorted((-(m & unc).bit_count(), m) for m in cands)
        tight = pc == k
        if k == 2:
            for ng, m in scored:
                if -ng < min_gain:
                    break
                if tight and not (m & pmask):
                    continue
                rest = unc & ~m
                if not rest:
                    return True
                e2 = (rest & -rest).bit_length() - 1
                for m2 in cover[e2]:
                    if m2 & rest == rest:
                        return True
            failed[unc] = k
            return False
        for ng, m in scored:
            if -ng < min_gain:
                break
            if tight and not (m & pmask):
                continue
            if dfs(unc & ~m, k - 1):
                return True
        if prev is None or k > prev:
            failed[unc] = k
        return False

    for k in range(lb, ub):
        failed.clear()
        if dfs(uncovered, k):
            return taken + k
    return taken + ub


def solve_text(text):
    data = list(map(int, text.split()))
    if not data:
        return ""
    it = iter(data)
    t = next(it)
    out = []
    for _ in range(t):
        U = next(it)
        M = next(it)
        masks = []
        for _ in range(M):
            k = next(it)
            m = 0
            for _ in range(k):
                m |= 1 << next(it)
            masks.append(m)
        out.append(str(solve_one(U, masks)))
    return "\n".join(out) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    text = None
    try:
        files = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    except OSError:
        files = []
    if files:
        name = files[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            text = fh.read().decode("utf-8", "replace")
    if text is None:
        text = sys.stdin.read()
    result = solve_text(text)
    if name is not None:
        try:
            os.makedirs(out_dir, exist_ok=True)
            with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
                fh.write(result)
        except OSError:
            pass
    sys.stdout.write(result)


if __name__ == "__main__":
    main()
