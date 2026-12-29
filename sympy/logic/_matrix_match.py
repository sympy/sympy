"""Matching matrices under independent row and column permutations."""
from __future__ import annotations
from collections import Counter, defaultdict


def _matrix_match(a, b):
    """Return permutations r, c with a[i][j] == b[r[i]][c[j]], or None.

    Inputs are nonempty rectangular sequences of hashable entries.
    """
    a, b = tuple(map(tuple, a)), tuple(map(tuple, b))
    if not a or not b or not a[0] or not b[0]:
        raise ValueError('expected nonempty matrices')
    m, n = len(a), len(a[0])
    if any(len(r) != n for r in a) or any(len(r) != len(b[0]) for r in b):
        raise ValueError('expected rectangular matrices')
    if (m, n) != (len(b), len(b[0])):
        return None

    def masks(keys):
        groups = defaultdict(int)
        for i, key in enumerate(keys):
            groups[key] |= 1 << i
        return groups

    def histogram(vector):
        return frozenset(Counter(vector).items())

    def partition(left, right):
        g, h = masks(map(histogram, left)), masks(map(histogram, right))
        if g.keys() == h.keys() and all(
                u.bit_count() == h[key].bit_count() for key, u in g.items()):
            return [(u, h[key]) for key, u in g.items()]
        return None

    ac, bc = tuple(zip(*a)), tuple(zip(*b))
    rows = partition(a, b)
    if rows is None:
        return None
    cols = partition(ac, bc)
    if cols is None:
        return None
    entries = ((list(map(masks, a)), list(map(masks, b))),
               (list(map(masks, ac)), list(map(masks, bc))))
    values = set().union(*(r.keys() for r in entries[0][0]))
    binary = len(values) == 2
    value = next(iter(values)) if binary else None
    sizes = [0]*n
    for u, _ in cols:
        size = u.bit_count()
        while u:
            bit = u & -u
            u ^= bit
            sizes[bit.bit_length()-1] = size
    order = sorted(range(n), key=sizes.__getitem__)

    def smaller(cells):
        k = max(range(len(cells)), key=lambda k: cells[k][0].bit_count())
        return cells[:k] + cells[k+1:]

    def groups(bits, vectors, splitter):
        result = defaultdict(int)
        while bits:
            bit = bits & -bits
            bits ^= bit
            masks = vectors[bit.bit_length()-1]
            if binary:
                key = (masks.get(value, 0) & splitter).bit_count()
            else:
                key = frozenset((v, count) for v, mask in masks.items()
                                if (count := (mask & splitter).bit_count()))
            result[key] |= bit
        return result

    def refine(rows, cols, work):
        cells = [rows, cols]
        pending = set(work)
        while work:
            item = work.pop()
            if item not in pending:
                continue
            pending.remove(item)
            axis, x, y = item
            other = 1-axis
            singleton = not x & (x-1)
            if singleton:
                ma = entries[axis][0][x.bit_length()-1]
                mb = entries[axis][1][y.bit_length()-1]
                if ma.keys() != mb.keys():
                    return None
            else:
                ma, mb = entries[other]
            new = []
            for u, v in cells[other]:
                if singleton:
                    children = []
                    for key, mask in ma.items():
                        p, q = u & mask, v & mb[key]
                        if p.bit_count() != q.bit_count():
                            return None
                        if p:
                            children.append((p, q))
                else:
                    g, h = groups(u, ma, x), groups(v, mb, y)
                    if g.keys() != h.keys() or any(
                            p.bit_count() != h[key].bit_count() for key, p in g.items()):
                        return None
                    children = [(p, h[key]) for key, p in g.items()]
                new.extend(children)
                if len(children) > 1:
                    parent = (other, u, v)
                    # A pending parent must be replaced by all its children.
                    # Otherwise the largest child follows from the parent
                    # and the remaining children by subtraction.
                    if parent in pending:
                        pending.remove(parent)
                        add = children
                    else:
                        add = smaller(children)
                    for p, q in add:
                        child = (other, p, q)
                        pending.add(child)
                        work.append(child)
            cells[other] = new
        return cells

    def component_sizes(cols, side, key):
        # Join unresolved columns containing key in the same row.
        remaining = sum(pair[side] for pair in cols if pair[side].bit_count() > 1)
        sizes = []
        while remaining:
            todo = remaining & -remaining
            size = 0
            while todo:
                bit = todo & -todo
                todo ^= bit
                remaining ^= bit
                size += 1
                rows = entries[1][side][bit.bit_length()-1].get(key, 0)
                while rows:
                    row = rows & -rows
                    rows ^= row
                    todo |= entries[0][side][row.bit_length()-1][key] & remaining
            sizes.append(size)
        return sorted(sizes)


    def search(rows, cols, work):
        state = refine(rows, cols, work)
        if state is None:
            return None
        rows, cols = state
        if len(rows) == m or len(cols) == n:
            return rows, cols
        unresolved = {}
        for k, (u, _) in enumerate(cols):
            if u & (u-1):
                while u:
                    bit = u & -u
                    u ^= bit
                    unresolved[bit.bit_length()-1] = k
        i = next(i for i in order if i in unresolved)
        k = unresolved[i]
        bit = 1 << i
        u, v = cols[k]
        seen = set()
        rest = v
        while rest:
            target = rest & -rest
            rest ^= target
            j = target.bit_length()-1
            if bc[j] in seen:
                continue
            seen.add(bc[j])
            new = cols[:k] + [(bit, target), (u ^ bit, v ^ target)] + cols[k+1:]
            yield rows, new, [(1, bit, target)]
            # After the first failed guess, omit the forced columns on both
            # sides. Any remaining match must preserve component sizes.
            if rest and len(seen) == 1 and binary and len(unresolved) < n:
                # The less frequent entry is more likely to give a sparse graph.
                def frequency(key):
                    return sum(r.get(key, 0).bit_count() for r in entries[0][0])
                key = min(values, key=frequency)
                if component_sizes(cols, 0, key) != component_sizes(cols, 1, key):
                    return None
        return None

    def pairing(cells, size):
        result = [0]*size
        for u, v in cells:
            while u:
                x, y = u & -u, v & -v
                result[x.bit_length()-1] = y.bit_length()-1
                u ^= x
                v ^= y
        return tuple(result)

    # The initial histograms establish agreement on each whole axis.
    work = [(axis, u, v) for axis, cells in enumerate((rows, cols))
            for u, v in smaller(cells)]
    # Resume a parent only after its child subtree has failed. Keeping
    # suspended generators on an explicit stack avoids Python's recursion limit.
    stack = [search(rows, cols, work)]
    result = None
    while stack:
        try:
            child = next(stack[-1])
        except StopIteration as done:
            stack.pop()
            if done.value is not None:
                result = done.value
                break
        else:
            stack.append(search(*child))
    if result is not None:
        rows, cols = result
        return pairing(rows, m), pairing(cols, n)
    return None
