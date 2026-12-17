import os

_CACHE = {}
_POP = [i.bit_count() for i in range(256)]


def _tables(n):
    t = _CACHE.get(n)
    if t is None:
        peers = []
        for r in range(n):
            for c in range(n):
                p = [r * n + cc for cc in range(n) if cc != c]
                p += [rr * n + c for rr in range(n) if rr != r]
                peers.append(tuple(p))
        units = [tuple(r * n + c for c in range(n)) for r in range(n)]
        units += [tuple(r * n + c for r in range(n)) for c in range(n)]
        row_of = [i // n for i in range(n * n)]
        col_of = [n + i % n for i in range(n * n)]
        t = (peers, units, row_of, col_of)
        _CACHE[n] = t
    return t


def solve(n, givens, ineq):
    m = n * n
    full = (1 << n) - 1
    peers, units, row_of, col_of = _tables(n)
    greater = [None] * m
    smaller = [None] * m
    ineq_deg = [0] * m
    for a, b in ineq:
        if greater[a] is None:
            greater[a] = [b]
        else:
            greater[a].append(b)
        if smaller[b] is None:
            smaller[b] = [a]
        else:
            smaller[b].append(a)
        ineq_deg[a] += 1
        ineq_deg[b] += 1
    dom0 = [full] * m
    for i, g in enumerate(givens):
        if g:
            dom0[i] = 1 << (g - 1)

    def search(dom, stack):
        inq = bytearray(m)
        dirty = bytearray(2 * n)
        for i in stack:
            inq[i] = 1
            dirty[row_of[i]] = 1
            dirty[col_of[i]] = 1
        while True:
            while stack:
                i = stack.pop()
                inq[i] = 0
                di = dom[i]
                if not di:
                    return None
                if di & (di - 1) == 0:
                    bit = di
                    for p in peers[i]:
                        dp = dom[p]
                        if dp & bit:
                            dp &= ~bit
                            if not dp:
                                return None
                            dom[p] = dp
                            if not inq[p]:
                                inq[p] = 1
                                stack.append(p)
                                dirty[row_of[p]] = 1
                                dirty[col_of[p]] = 1
                g = greater[i]
                if g:
                    keep = -((di & -di) << 1)
                    for j in g:
                        dj = dom[j]
                        nd = dj & keep
                        if nd != dj:
                            if not nd:
                                return None
                            dom[j] = nd
                            if not inq[j]:
                                inq[j] = 1
                                stack.append(j)
                                dirty[row_of[j]] = 1
                                dirty[col_of[j]] = 1
                s = smaller[i]
                if s:
                    keep = (1 << (di.bit_length() - 1)) - 1
                    for j in s:
                        dj = dom[j]
                        nd = dj & keep
                        if nd != dj:
                            if not nd:
                                return None
                            dom[j] = nd
                            if not inq[j]:
                                inq[j] = 1
                                stack.append(j)
                                dirty[row_of[j]] = 1
                                dirty[col_of[j]] = 1
            changed = False
            for ui in range(2 * n):
                if not dirty[ui]:
                    continue
                dirty[ui] = 0
                unit = units[ui]
                once = 0
                twice = 0
                for i in unit:
                    di = dom[i]
                    twice |= once & di
                    once |= di
                if once != full:
                    return None
                singles = once & ~twice
                if singles:
                    for i in unit:
                        di = dom[i]
                        hit = di & singles
                        if hit and di != hit:
                            if hit & (hit - 1):
                                return None
                            dom[i] = hit
                            changed = True
                            if not inq[i]:
                                inq[i] = 1
                                stack.append(i)
                                dirty[row_of[i]] = 1
                                dirty[col_of[i]] = 1
            if not changed:
                break
        best = -1
        bestsize = 99
        bestdeg = -1
        for i in range(m):
            di = dom[i]
            sz = _POP[di]
            if 1 < sz <= bestsize:
                deg = 0
                for p in peers[i]:
                    dp = dom[p]
                    if dp & (dp - 1):
                        deg += 1
                deg += ineq_deg[i]
                if sz < bestsize or deg > bestdeg:
                    best = i
                    bestsize = sz
                    bestdeg = deg
        if best < 0:
            return dom
        di = dom[best]
        while di:
            bit = di & -di
            di &= di - 1
            nd = dom.copy()
            nd[best] = bit
            r = search(nd, [best])
            if r is not None:
                return r
        return None

    return search(dom0, list(range(m)))


def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for f in os.listdir(inp):
        if f.endswith(".in"):
            name = f
            break
    if name is None:
        name = os.listdir(inp)[0]
    with open(os.path.join(inp, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    pos = 1
    t = nums[0]
    lines = []
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        m = n * n
        givens = nums[pos:pos + m]
        pos += m
        ineq = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos], nums[pos + 1], nums[pos + 2], nums[pos + 3]
            pos += 4
            ineq.append((r1 * n + c1, r2 * n + c2))
        dom = solve(n, givens, ineq)
        for r in range(n):
            base = r * n
            lines.append(" ".join(str(dom[base + c].bit_length()) for c in range(n)))
    stem = name[:-3] if name.endswith(".in") else name
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, stem + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
