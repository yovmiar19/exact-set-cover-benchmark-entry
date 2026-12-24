"""Exact minimum set cover solver (Python 3.13, standard library only).

Reads a batch of instances: T, then per case ``U M`` followed by M lines
``k e1 ... ek``.  Writes, per case, the minimum number of subsets covering
{0..U-1}, or -1 if impossible.

Method (exact branch and bound, tuned for U <= 40, M <= 64):
  * bitmask representation (one Python int per subset / uncovered set)
  * duplicate, empty and dominated subsets removed; identical elements
    (same covering subsets) merged; disconnected components solved apart
  * elements relabelled rarest-first, so the lowest set bit of the
    uncovered mask is a minimum-degree branching element and the greedy
    packing lower bound picks rare elements first
  * subsets ordered by size, then by rarity of their elements, which
    orders both greedy tie-breaks and branching candidates well
  * upper bound from greedy plus a few forced-first greedy restarts
  * decision search "cover within r subsets?" for r = ub-1, ub-2, ...
    with popcount / packing lower bounds, forced (degree-1) moves,
    single-subset checks and specialised r <= 2 leaves; when the
    bound gap is large, a fractional packing (dual) bound from
    water-filling weights is added
"""

import os
import sys

sys.setrecursionlimit(10000)


def solve_one(U, masks):
    """Minimum number of masks covering all U elements, or -1."""
    full = (1 << U) - 1
    S = list({s & full for s in masks if s & full})
    union = 0
    for s in S:
        union |= s
    if union != full:
        return -1
    if full in S:
        return 1
    S.sort(key=lambda s: -s.bit_count())
    maxsz = S[0].bit_count()

    # Remove dominated subsets: s is useless if a strictly larger subset
    # contains it (equal-size containment would mean equality, deduped).
    keep = []
    keep_sz = []
    for s in S:
        sz = s.bit_count()
        dominated = False
        for t, tsz in zip(keep, keep_sz):
            if tsz <= sz:
                break
            if s | t == t:
                dominated = True
                break
        if not dominated:
            keep.append(s)
            keep_sz.append(sz)
    S = keep

    # Degrees and neighbourhoods (union of subsets containing e).
    deg = [0] * U
    neigh = [0] * U
    for s in S:
        m = s
        while m:
            b = m & -m
            e = b.bit_length() - 1
            m ^= b
            deg[e] += 1
            neigh[e] |= s

    # Merge identical elements: if two elements are covered by exactly
    # the same subsets, covering one covers the other.
    cover_mask = [0] * U
    for i, s in enumerate(S):
        bit = 1 << i
        m = s
        while m:
            b = m & -m
            cover_mask[b.bit_length() - 1] |= bit
            m ^= b
    if len(set(cover_mask)) < U:
        seen_cm = {}
        remap = [0] * U
        nxt = 0
        for e in range(U):
            cm = cover_mask[e]
            if cm in seen_cm:
                remap[e] = seen_cm[cm]
            else:
                seen_cm[cm] = nxt
                remap[e] = nxt
                nxt += 1
        reduced = []
        for s in S:
            ns = 0
            m = s
            while m:
                b = m & -m
                ns |= 1 << remap[b.bit_length() - 1]
                m ^= b
            reduced.append(ns)
        return solve_one(nxt, reduced)

    # Order subsets by size, then rarity of elements (candidate order).
    inv_deg = [1.0 / d for d in deg]

    def rarity(s):
        t = 0.0
        m = s
        while m:
            b = m & -m
            t += inv_deg[b.bit_length() - 1]
            m ^= b
        return t

    S.sort(key=lambda s: (s.bit_count(), rarity(s)), reverse=True)

    # Relabel elements rarest-first.
    order = sorted(range(U), key=lambda e: deg[e])
    if order != list(range(U)):
        newpos = [0] * U
        for i, e in enumerate(order):
            newpos[e] = i
        relabelled = []
        for s in S:
            ns = 0
            m = s
            while m:
                b = m & -m
                ns |= 1 << newpos[b.bit_length() - 1]
                m ^= b
            relabelled.append(ns)
        S = relabelled
        deg = [0] * U
        neigh = [0] * U
        for s in S:
            m = s
            while m:
                b = m & -m
                e = b.bit_length() - 1
                m ^= b
                deg[e] += 1
                neigh[e] |= s

    coverers = [[] for _ in range(U)]
    for s in S:
        m = s
        while m:
            b = m & -m
            coverers[b.bit_length() - 1].append(s)
            m ^= b

    # Lower bound: packing of pairwise incompatible elements (rarest
    # first) and the size bound.
    cnt = 0
    rem = full
    while rem:
        e = (rem & -rem).bit_length() - 1
        cnt += 1
        rem &= ~neigh[e]
    lb = (U + maxsz - 1) // maxsz
    if cnt > lb:
        lb = cnt

    # Greedy upper bound.
    def greedy_from(first):
        unc = full
        n = 0
        if first is not None:
            unc &= ~first
            n = 1
        while unc:
            bs = 0
            bg = -1
            for s in S:
                g = (s & unc).bit_count()
                if g > bg:
                    bg = g
                    bs = s
            unc &= ~bs
            n += 1
        return n

    ub = greedy_from(None)
    if ub <= lb:
        return ub

    # Split disconnected components (only worth it when there is a gap).
    if U >= 8:
        comp = neigh[0]
        frontier = comp
        while frontier:
            b = frontier & -frontier
            frontier ^= b
            new = neigh[b.bit_length() - 1] & ~comp
            if new:
                comp |= new
                frontier |= new
        if comp != full:
            total = 0
            rest = full
            while rest:
                # one component at a time
                seed = (rest & -rest).bit_length() - 1
                comp = neigh[seed] & rest
                frontier = comp
                while frontier:
                    b = frontier & -frontier
                    frontier ^= b
                    new = neigh[b.bit_length() - 1] & rest & ~comp
                    if new:
                        comp |= new
                        frontier |= new
                elems = []
                m = comp
                while m:
                    b = m & -m
                    elems.append(b.bit_length() - 1)
                    m ^= b
                pos = {e: i for i, e in enumerate(elems)}
                sub = []
                for s in S:
                    part = s & comp
                    if part:
                        ns = 0
                        while part:
                            b = part & -part
                            ns |= 1 << pos[b.bit_length() - 1]
                            part ^= b
                        sub.append(ns)
                ans = solve_one(len(elems), sub)
                if ans < 0:
                    return -1
                total += ans
                rest &= ~comp
            return total

    # Forced-first greedy restarts to tighten the upper bound.
    for first in S[:10]:
        if 1 + (U - first.bit_count() + maxsz - 1) // maxsz >= ub:
            continue
        c = greedy_from(first)
        if c < ub:
            ub = c
            if ub <= lb:
                return ub

    seen = {}
    sort_r = [ub]  # sort candidates only near the root of each decision
    tabs = None
    if ub - lb >= 3:
        set_elems = []
        for s in S:
            els = []
            m = s
            while m:
                b = m & -m
                els.append(b.bit_length() - 1)
                m ^= b
            set_elems.append(els)
        w = [0.0] * U
        active = [True] * U
        slack = [1.0] * len(S)
        nact = U
        while nact:
            dt = 1e100
            tight = []
            for i, els in enumerate(set_elems):
                denom = 0
                for e in els:
                    if active[e]:
                        denom += 1
                if denom:
                    t = slack[i] / denom
                    if t < dt - 1e-15:
                        dt = t
                        tight = [i]
                    elif t < dt + 1e-15:
                        tight.append(i)
            for e in range(U):
                if active[e]:
                    w[e] += dt
            for i, els in enumerate(set_elems):
                d = 0
                for e in els:
                    if active[e]:
                        d += 1
                slack[i] -= d * dt
            for i in tight:
                for e in set_elems[i]:
                    if active[e]:
                        active[e] = False
                        nact -= 1
        tabs = []
        for base in range(0, U, 8):
            tab = [0.0]
            for bit in range(8):
                wv = w[base + bit] if base + bit < U else 0.0
                tab = tab + [x + wv for x in tab]
            tabs.append(tab)

    def dfs(unc, r, neigh=neigh, coverers=coverers, maxsz=maxsz, seen=seen, tabs=tabs):
        # Can unc be covered with at most r subsets?  (unc != 0, r >= 1)
        if r >= 5:
            prev = seen.get(unc, -1)
            if prev >= r:
                return False
            if len(seen) < 300000:
                seen[unc] = r
        pop = unc.bit_count()
        if (pop + maxsz - 1) // maxsz > r:
            return False
        if r >= pop:
            return True
        if tabs is not None:
            ssum = 0.0
            u = unc
            for tab in tabs:
                ssum += tab[u & 255]
                u >>= 8
                if not u:
                    break
            if ssum > r + 1e-9:
                return False
        # Packing lower bound, rarest element first.
        cnt = 0
        rem = unc
        while rem:
            e = (rem & -rem).bit_length() - 1
            cnt += 1
            if cnt > r:
                return False
            rem &= ~neigh[e]
        e = (unc & -unc).bit_length() - 1
        cands = coverers[e]
        if len(cands) == 1:  # forced move
            child = unc & ~cands[0]
            return child == 0 or dfs(child, r - 1)
        if pop <= maxsz:  # maybe one subset finishes it
            for s in cands:
                if s | unc == s:
                    return True
            if r == 1:
                return False
        if r == 2:
            for s in cands:
                child = unc & ~s
                if child == 0:
                    return True
                if child.bit_count() > maxsz:
                    continue
                e2 = (child & -child).bit_length() - 1
                for t in coverers[e2]:
                    if t | child == t:
                        return True
            return False
        lim = r - 1
        if r >= sort_r[0]:
            children = sorted((unc & ~s for s in cands),
                                key=lambda c: c.bit_count())
            for child in children:
                if child == 0:
                    return True
                if (child.bit_count() + maxsz - 1) // maxsz > lim:
                    continue
                if dfs(child, lim):
                    return True
            return False
        for s in cands:
            child = unc & ~s
            if child == 0:
                return True
            if (child.bit_count() + maxsz - 1) // maxsz > lim:
                continue
            if dfs(child, lim):
                return True
        return False

    while ub > lb:
        seen.clear()
        sort_r[0] = ub - 2
        if dfs(full, ub - 1):
            ub -= 1
        else:
            break
    return ub


def solve_text(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    idx = 1
    out = []
    for _ in range(t):
        if idx + 1 >= len(nums):
            break
        U = nums[idx]
        M = nums[idx + 1]
        idx += 2
        masks = []
        for _ in range(M):
            k = nums[idx]
            idx += 1
            mask = 0
            for e in nums[idx:idx + k]:
                mask |= 1 << e
            idx += k
            masks.append(mask)
        out.append(str(solve_one(U, masks)))
    return "\n".join(out) + ("\n" if out else "")


def main():
    # House harness mode: /input/*.in -> /output/<same id>.out.
    # Otherwise plain stdin -> stdout (as in the bounty description).
    try:
        names = [n for n in os.listdir("/input") if n.endswith(".in")]
    except OSError:
        names = []
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in sorted(names):
            with open(os.path.join("/input", name), "rb") as fh:
                result = solve_text(fh.read())
            with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
                fh.write(result)
    else:
        sys.stdout.write(solve_text(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
