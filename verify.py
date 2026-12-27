#!/usr/bin/env python3
"""Exact finite tests for earliest arrival flows and two-unit dispatch.

Run with assertions enabled. The test data are generated here, using only
the standard library. The finite checks do not prove the asymptotic results.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations, product
from random import Random

if not __debug__:
    raise RuntimeError("enable assertions")


def metric(a, b, c):
    return abs(a - b) <= c <= a + b


def potential_checks():
    # Distances on four labels x,z,y,w. Coincident labels allowed.
    count = 0
    for xz, xy, xw, yz, wz, yw in product(range(4), repeat=6):
        if not (metric(xz, xy, yz) and metric(xz, xw, wz)
                and metric(yz, wz, yw) and metric(xy, xw, yw)):
            continue
        for A, u, v in product(range(4), repeat=3):
            a, f, g = xz + A, xy + u, xw + v
            # Integer probability numerators for common/spare.
            ps = (0, 1) if f <= a else (f, a)
            old = 4 * (yw + abs(u-v)) + 2 * (yz-wz)
            assert old >= 0
            for comp in (0, 1):
                total = 0
                for chosen, weight in enumerate(ps):
                    # New spares are y or z and w or z.
                    newdist = ((yw, yz), (wz, 0))[chosen][comp]
                    ages = abs((u, A)[chosen] - (v, A)[comp])
                    new = 4*(newdist+ages) + 2*((xy, xz)[chosen] - (xw, xz)[comp])
                    assert new >= 0
                    total += weight*((a, f)[chosen]+new-old)
                assert total <= 16 * (a, g)[comp] * sum(ps)
                count += 1
    return count


def charge(state, call):
    y, until = state
    r, x, _ = call
    return abs(y-x) + max(0, until-r)


def simulate(calls, start):
    latest = (start[0], 0)
    spare = (start[1], 0)
    dist = {spare: Q(1)}
    total, randomized, queues = 0, Q(0), [[], []]
    cur = 0
    for idx, call in enumerate(calls):
        r, x, s = call
        a = charge(latest, call)
        p = Q(0)
        following = defaultdict(Q)
        for state, weight in dist.items():
            f = charge(state, call)
            prob = Q(1) if f <= a else Q(a, a+f)
            p += weight*prob
            randomized += weight*(prob*f+(1-prob)*a)
            following[latest] += weight*prob
            following[state] += weight*(1-prob)
        if p > Q(3, 4):
            total += charge(spare, call)
            spare = latest
            cur ^= 1
        else:
            total += a
        latest = (x, r+s)
        queues[cur].append(idx)
        dist = {z: w for z, w in following.items() if w}
        assert sum(dist.values()) == 1
    assert total <= 12 * randomized
    return total, randomized, queues


def route(calls, order, pos, initial=0, advance=False):
    cost, virtual, free, state = 0, 0, initial, (pos, 0)
    for idx in order:
        r, x, s = calls[idx]
        travel = abs(pos-x)
        begin = max(free+travel, r) if advance else max(free, r)+travel
        cost += begin-r
        virtual += charge(state, calls[idx])
        pos, free, state = x, begin+s, (x, r+s)
    return cost, virtual


def dispatch_checks():
    rng = Random(0x19C)
    starts = (-2, 2)
    count = 0
    for _ in range(100):
        n = rng.randrange(2, 6)
        calls = sorted((rng.randrange(9), rng.randrange(-3, 4), rng.randrange(1, 6))
                       for _ in range(n))
        times = [job[2] for job in calls]
        K = Q(max(times), min(times))
        total, randomized, queues = simulate(calls, starts)
        actual = sum(route(calls, order, pos)[0] for order, pos in zip(queues, starts))
        assert actual <= n*total
        best = best_v = 100_000_000
        for perm in permutations(range(n)):
            for cut in range(n+1):
                orders = (perm[:cut], perm[cut:])
                cost = sum(route(calls, order, pos)[0] for order, pos in zip(orders, starts))
                vc = sum(route(calls, sorted(order), pos)[1] for order, pos in zip(orders, starts))
                assert vc <= (6+K)*cost
                best, best_v = min(best, cost), min(best_v, vc)
                count += 1
        assert randomized <= 16*best_v
        assert actual <= 192*n*(6+K)*best
    return count


def lower_checks():
    # Units may move in advance. Given their positions at t=1, give them the
    # whole remaining sequence and minimize over every service order and split.
    pairs = 0
    for m in (1, 2):
        pts = range(-6, 7)  # locations and times in thirds
        n = 2+2*m
        full = (1 << n)-1
        table = {}
        for end in (-3, 3):
            calls = [(0, 0, 12), (3, end, 12)]
            for j in range(1, m+1):
                calls.extend([(12*j+3, 0, 12), (12*j+3+(3 if j > 1 else 0), 0, 12)])
            for pos in pts:
                sums = [1_000_000_000]*(full+1)
                for size in range(n+1):
                    for order in permutations(range(n), size):
                        mask = sum(1 << i for i in order)
                        c = route(calls, order, pos, initial=3, advance=True)[0]
                        sums[mask] = min(sums[mask], c)
                table[end, pos] = sums
        for left, right in product(range(-6, 1), range(7)):
            outcomes = []
            for end in (-3, 3):
                best = min(table[end, left][mask]+table[end, right][mask ^ full]
                           for mask in range(full+1))
                outcomes.append(best)
            assert max(outcomes) >= 3+m
            pairs += 1
    return pairs


class Graph:
    """Finite directed graph with arc identities and a list of commodities."""

    def __init__(self):
        self.out = defaultdict(list)
        self.e = []
        self.jobs = []

    def edge(self, a, b, length=1, cap=1):
        assert length > 0
        self.out[a].append(len(self.e))
        self.e.append((b, length, cap))

    def job(self, name, stock, duration):
        s, t = (name, "s"), (name, "t")
        self.jobs.append((name, s, t, stock, duration))
        return s, t

    def paths(self, s, t):
        def visit(node, time, route, seen):
            assert node not in seen, "expected DAG"
            if node == t:
                yield time, route
                return
            for e in self.out[node]:
                dest, dt, _ = self.e[e]
                yield from visit(dest, time+dt, route+((e, time),), seen | {node})
        return list(visit(s, 0, (), set()))


def compile_streams(H, names, templates):
    # Literal = (stream name, offset, positive sign).
    graph = Graph()
    occ = defaultdict(list)
    for c, (h, literals) in enumerate(templates):
        assert len(set(a for a, _, _ in literals)) == len(literals)
        for j, (a, d, sign) in enumerate(literals):
            assert 0 <= d <= H-h
            occ[a, int(not sign)].append((c, j, d))
    reserved = {}
    D = 2*H+2
    for edges in occ.values():
        for z, (c, j, d) in enumerate(edges):
            b = 2*z+2
            D = max(D, b+d+2)
            reserved[c, j] = (("a", c, j), ("b", c, j), b, d)
    for name in names:
        s, t = graph.job(("X", name), H, D)
        fork = ("fork", name)
        graph.edge(s, fork)
        for truth in range(2):
            node, tm = fork, 1
            for c, j, _ in occ[name, truth]:
                tail, head, b, _ = reserved[c, j]
                graph.edge(node, tail, b-tm)
                graph.edge(tail, head)
                node, tm = head, b+1
            graph.edge(node, t, D-tm)
    for c, (h, literals) in enumerate(templates):
        s, t = graph.job(("C", c), h, D)
        gs, gt = graph.job(("G", c), h, 3)
        fork, head = ("cf", c), ("fb", c)
        graph.edge(s, fork)
        graph.edge(gs, fork)
        graph.edge(fork, head)
        graph.edge(head, t, D-2)
        graph.edge(head, gt)
        for j in range(len(literals)):
            a, b, off, d = reserved[c, j]
            graph.edge(fork, a, off+d-1)
            graph.edge(b, t, D-off-d-1)
    return graph, D


def occupancy(path, start):
    return frozenset((e, off+start) for e, off in path)


def fit_routes(options, scale):
    # Exact enumeration in units of 1/scale, at forced earliest departures.
    loads = Counter()
    groups = sorted(options, key=len)

    def assign(idx, remaining, first):
        if idx == len(groups):
            return True
        if remaining == 0:
            return assign(idx+1, scale, 0)
        for j in range(first, len(groups[idx])):
            use = groups[idx][j]
            if all(loads[r] < scale for r in use):
                loads.update(use)
                if assign(idx, remaining-1, j):
                    return True
                loads.subtract(use)
        return False
    return assign(0, scale, 0)


def stream_case(H, names, templates, integral, half):
    g, D = compile_streams(H, names, templates)
    paths = {name: g.paths(s, t) for name, s, t, _, _ in g.jobs}
    options = []
    for name, _, _, stock, duration in g.jobs:
        kind, num = name
        expected = 2 if kind == "X" else 1 if kind == "G" else 1+len(templates[num][1])
        assert len(paths[name]) == expected
        assert all(dt == duration for dt, _ in paths[name])
        for start in range(stock):
            options.append([occupancy(route, start) for _, route in paths[name]])
    for t in range(D+H):
        slots, actual, upper = set(), 0, 0
        for name, _, _, stock, duration in g.jobs:
            upper += min(stock, max(0, t-duration+1))
            if t < D and name[0] != "G":
                continue
            # The fallback comes first in the adjacency list.
            dt, path = paths[name][0]
            delay = stock if t >= D and name[0] == "G" else 0
            for r in range(delay, delay+stock):
                used = occupancy(path, r)
                assert slots.isdisjoint(used)
                slots.update(used)
                actual += int(r+dt <= t)
        assert actual == upper
    assert fit_routes(options, 1) == integral
    assert fit_routes(options, 2) == half
    return len(options)


def compiler_checks():
    count = 0
    # All nonempty subsets of four two-literal clauses. The full set needs
    # half units. Every stream track has at most two occurrences on its sign.
    for mask in range(1, 16):
        templates = [(1, [("x", 0, j & 1), ("y", 0, j & 2)])
                     for j in range(4) if mask & (1 << j)]
        count += stream_case(1, "xy", templates, mask != 15, True)
    # A shifted bit recurrence x[i+1] = not x[i], via copy y[i] = x[i].
    for H in (2, 3, 4):
        for target in (0, 1):
            templates = [(1, [("x", 0, True)]),
                         (H-1, [("x", 0, False), ("y", 0, True)]),
                         (H-1, [("x", 0, True), ("y", 0, False)]),
                         (H-1, [("x", 1, True), ("y", 0, True)]),
                         (H-1, [("x", 1, False), ("y", 0, False)]),
                         (1, [("x", H-1, target)])]
            ok = (H % 2 == target)
            count += stream_case(H, "xy", templates, ok, ok)
    for x, y, z in product(range(2), repeat=3):
        templates = [(1, [("x", 0, x)]), (1, [("y", 0, y)]), (1, [("z", 0, z)]),
                     (1, [("x", 0, 0), ("y", 0, 0), ("z", 0, 1)]),
                     (1, [("x", 0, 1), ("z", 0, 0)]),
                     (1, [("y", 0, 1), ("z", 0, 0)])]
        ok = z == x*y
        count += stream_case(1, "xyz", templates, ok, ok)
    return count


def lp(rows, rhs, obj):
    """Max obj*x with rows*x <= rhs, x >= 0, origin feasible.
    Bland pivots, then certify with exact primal and dual vectors."""
    assert min(rhs) >= 0
    m, n = len(rows), len(obj)
    basis = [n+i for i in range(m)]
    tab = [{j: Q(a) for j, a in enumerate(row) if a} for row in rows]
    bound = list(map(Q, rhs))
    profit = {j: Q(a) for j, a in enumerate(obj) if a}
    val = Q(0)

    def add(row, multiple, vec):
        for k, w in vec.items():
            result = row.get(k, 0)+multiple*w
            if result:
                row[k] = result
            else:
                row.pop(k, None)

    while True:
        j = min((k for k, v in profit.items() if v > 0), default=None)
        if j is None:
            break
        _, _, i = min((bound[i]/tab[i][j], basis[i], i)
                      for i in range(m) if tab[i].get(j, 0) > 0)
        pivot = tab[i].pop(j)
        tab[i][basis[i]] = Q(1)
        basis[i] = j
        tab[i] = {k: w/pivot for k, w in tab[i].items()}
        bound[i] /= pivot
        for t in range(m):
            if i != t and j in tab[t]:
                mul = -tab[t].pop(j)
                add(tab[t], mul, tab[i])
                bound[t] += mul*bound[i]
        gain = profit.pop(j)
        val += gain*bound[i]
        add(profit, -gain, tab[i])
    x = [Q(0)]*n
    for j, b in zip(basis, bound):
        if j < n:
            x[j] = b
    dual = [-profit.get(n+i, 0) for i in range(m)]
    assert min(x) >= 0 and min(dual) >= 0
    assert all(sum(x[j]*a for j, a in enumerate(row) if a) <= b for row, b in zip(rows, rhs))
    assert all(sum(dual[i]*row[j] for i, row in enumerate(rows) if row[j]) >= c
               for j, c in enumerate(obj))
    assert val == sum(y*b for y, b in zip(dual, rhs)) == sum(a*b for a, b in zip(x, obj))
    return val


def timed_paths(g, T):
    """Enumerate all paths and nondecreasing cumulative waits on a DAG."""
    caps, paths = {}, []
    for name, s, t, stock, _ in g.jobs:
        supply = (-1, name)
        caps[supply] = stock
        for dt, path in g.paths(s, t):
            for waits in combinations_with_replacement(range(T-dt+1), len(path)):
                required = [supply]
                for (e, off), w in zip(path, waits):
                    resource = (e, off+w)
                    caps[resource] = g.e[e][2]
                    required.append(resource)
                paths.append((dt+waits[-1], tuple(required)))
    return caps, sorted(paths, key=lambda p: p[0])


def deadline_lp(caps, paths, deadlines):
    """Separate prefix optima and best common fraction, with primal-dual checks."""
    rows = [[int(r in p) for _, p in paths] for r in caps]
    rhs = list(caps.values())
    by = [[int(dt <= t) for dt, _ in paths] for t in deadlines]
    opt = [lp(rows, rhs, c) for c in by]
    if not any(opt):
        return opt, Q(1)
    augmented = [row+[0] for row in rows]+[[-a for a in c]+[f] for c, f in zip(by, opt)]
    rho = lp(augmented, rhs+[0]*len(by), [0]*len(paths)+[1])
    return opt, rho


def unrestricted_checks():
    """Solve small stream instances without imposing the departure lemma.

    The path columns cover every physical route and every legal waiting
    pattern through the horizon. Fractional quantities have no grid bound.
    """
    square = [(1, [("x", 0, a), ("y", 0, b)])
              for a, b in product((False, True), repeat=2)]
    cases = [
        (1, "x", [(1, [])], False),
        (1, "x", [(1, [("x", 0, True)])], True),
        (1, "x", [(1, [("x", 0, a)]) for a in (True, False)], False),
        (1, "xy", square, True),
    ]
    # With x[0] fixed to one, x[1] must be zero. Both target bits are tested.
    for target in (False, True):
        clauses = [(1, [("x", 0, True)]),
                   (1, [("x", 0, False), ("y", 0, True)]),
                   (1, [("x", 0, True), ("y", 0, False)]),
                   (1, [("x", 1, True), ("y", 0, True)]),
                   (1, [("x", 1, False), ("y", 0, False)]),
                   (1, [("x", 1, target)])]
        cases.append((2, "xy", clauses, not target))
    columns = 0
    for H, names, templates, feasible in cases:
        g, D = compile_streams(H, names, templates)
        caps, paths = timed_paths(g, D+H-1)
        columns += len(paths)
        times = range(D+H)
        opt, rho = deadline_lp(caps, paths, times)
        assert opt == [sum(min(b, max(0, t-d+1)) for _, _, _, b, d in g.jobs)
                       for t in times]
        assert 0 < rho <= 1 and (rho == 1) == feasible
    return len(cases), columns


def pack(caps, paths, rank, rounded):
    h = (2*rank+1).bit_length()
    step = 1 + Q(1, h)
    grid = [Q(0)]
    while grid[-1] < 1:
        grid.append(step*grid[-1]+Q(1, rank*h*h))
    J = len(grid)-1
    C = Q(J, h)*(1+Q(1, h))
    load = {r: Q(0) for r in caps}
    result = defaultdict(Q)
    prices = {r: Q(0) for r in caps}
    prev = 0
    for _ in range(J*len(caps)+1):
        eligible = False
        for length, path in paths:
            assert len(path) <= rank and len(path) == len(set(path))
            if rounded:
                price = sum(-(-prices[r]*(h*rank) // 1) for r in path)
                eligible = price < h*rank
            else:
                eligible = sum(prices[r] for r in path) < 1
            if eligible:
                break
        if not eligible:
            break
        assert length >= prev
        prev = length
        gap = min(caps[r]*Q((load[r]*J//caps[r])+1, J)-load[r] for r in path)
        assert gap > 0
        result[length, path] += gap
        for r in path:
            load[r] += gap
            assert load[r] <= caps[r]
            v = load[r]*J/caps[r]
            i = min(J-1, v//1)
            prices[r] = grid[i]+(v-i)*(grid[i+1]-grid[i])
        assert sum(caps[r]*prices[r] for r in caps) <= C*sum(result.values())
    else:
        raise AssertionError("no progress")
    return result, C/(1-Q(1, h) if rounded else 1)


def chain(m, counts):
    g = Graph()
    D = 2*m+1
    for a in range(m):
        g.edge(2*a, 2*a+1)
        if a+1 < m:
            g.edge(2*a+1, 2*a+2)
    for i, n in enumerate(counts):
        s, t = g.job(i, n, D+i)
        for j in range(n):
            a, end = j*m//n, (j+1)*m//n
            g.edge(s, 2*a, 2*a+1)
            g.edge(2*end-1, t, D+i-2*end)
    return g, D


def chain_checks():
    answer = []
    for m, counts in [(2, [1, 2]), (3, [1, 3]), (4, [1, 4]), (4, [1, 2, 4]),
                      (5, [1, 2, 5])]:
        graph, D = chain(m, counts)
        k = len(counts)
        T = D+k-1
        caps, paths = timed_paths(graph, T)
        # Check the first-block and shift claims on every path, including
        # internal waits and paths continuing past their first possible exit.
        for arrival, resources in paths:
            i = resources[0][1]
            used = [(e//2, t) for e, t in resources[1:] if e < 2*m-1 and e % 2 == 0]
            assert len(used) >= m//counts[i]
            assert all(0 <= t-2*a-1 <= arrival-D-i for a, t in used)
        deadlines = range(D, T+1)
        opt, rho = deadline_lp(caps, paths, deadlines)
        assert opt == [sum(counts[:j+1]) for j in range(k)]
        if k == 2:
            assert rho == Q(m+1, 2*m+1)
        if counts == [1, 2, 4]:
            assert rho <= Q(m, 1)/sum(Q(f, 1 << j) for j, f in enumerate(opt))
        assert Q(1, k) <= rho < 1
        answer.append((counts, str(rho), len(paths)))
    assert [entry[1:] for entry in answer] == [
        ("3/5", 9), ("4/7", 14), ("5/9", 20), ("21/41", 87), ("1/2", 119)]
    return answer


def algorithm_checks():
    rng = Random(0x3A3)
    tests = 0
    for trial in range(12):
        g = Graph()
        s, t = g.job(0, 100, 0)
        vertices = [s, "a", "b", t]
        for i in range(3):
            for j in range(i+1, 4):
                g.edge(vertices[i], vertices[j], rng.choice([1, 2, 3]),
                       Q(rng.randint(1, 6), rng.choice([1, 2])))
        T = 5
        caps, paths = timed_paths(g, T)
        deadlines = range(1, T+1)
        opt, rho = deadline_lp(caps, paths, deadlines)
        assert rho == 1
        expanded, c1 = pack(caps, paths, 4, False)
        data = sorted((dt, tuple(e for e, _ in path)) for dt, path in g.paths(s, t) if dt <= T)
        simple, c2 = pack({e: cap for e, (_, _, cap) in enumerate(g.e)}, data, 4, True)
        for deadline, f in zip(deadlines, opt):
            val = sum(x for (d, _), x in expanded.items() if d <= deadline)
            repeated = sum(x*max(0, deadline+1-d) for (d, _), x in simple.items())
            assert val <= f <= c1*val
            assert repeated <= f <= c2*repeated
            tests += 1
    return tests


def route_oracle_checks():
    # Four vertices, including the opposing pair 1->2 and 2->1.
    # Enumerate all integral static box vectors and potential vectors.
    rng = Random(0x2C94)
    edges = [(0, 1), (0, 2), (1, 2), (2, 1), (1, 3), (2, 3)]
    T, routes, crosses = 8, 0, 0
    for trial in range(35):
        caps = [rng.randint(1, 3) for _ in edges]
        lengths = [rng.randint(1, 3) for _ in edges]
        if trial == 0:
            # The short path uses both scarce arcs, then disappears.
            caps = [1]*6
            lengths = [1, 3, 1, 1, 3, 1]
        static = []
        for x in product(*(range(c+1) for c in caps)):
            if x[0]+x[3] == x[2]+x[4] and x[1]+x[2] == x[3]+x[5]:
                static.append((sum(x[:2]), sum(a*b for a, b in zip(x, lengths)), x))
        G, theta, flow = [], [], []
        for j in range(T+2):
            def penalty(z):
                return sum(c*max(0, z[w]-z[v]-l)
                           for (v, w), c, l in zip(edges, caps, lengths))
            opts = [(0, a, b, j) for a, b in product(range(j+1), repeat=2)]
            potential = min(opts, key=lambda z: (penalty(z), sum(z)))
            value = penalty(potential)
            assert max(j*r-c for r, c, _ in static) == value
            assert all(all(a <= b for a, b in zip(potential, z))
                       for z in opts if penalty(z) == value)
            if theta:
                assert all(a <= b for a, b in zip(theta[-1], potential))
            rate, cost, x = max(static, key=lambda z: (2*j+(j <= T))*z[0]-2*z[1])
            assert rate*j-cost == value
            G.append(value)
            theta.append(potential)
            flow.append(x)
        if trial == 0:
            assert any(x[2] for x in flow) and not flow[-1][2]
        loads = Counter()
        mass = Counter()
        stack = [(3, t, Q(G[t+1]-G[t]), (), t) for t in range(T+1) if G[t+1] > G[t]]

        def index(v, a):
            return max(j for j, z in enumerate(theta) if z[v] <= a)

        while stack:
            w, a, value, suffix, arrival = stack.pop()
            assert a >= 0 and w not in suffix
            q = index(w, a)
            if w == 0:
                routes += 1
                mass[arrival] += value
                continue
            incoming = [(i, v) for i, (v, dest) in enumerate(edges) if dest == w and flow[q][i]]
            total = sum(flow[q][i] for i, _ in incoming)
            assert total > 0
            for i, v in incoming:
                r = a-lengths[i]
                p = index(v, r)
                assert p >= q and flow[p][i] >= flow[q][i]
                if p > q:
                    crosses += 1
                    assert flow[p][i] == caps[i]
                portion = value*flow[q][i]/total
                loads[i, r] += portion
                assert loads[i, r] <= caps[i]
                stack.append((v, r, portion, suffix+(w,), arrival))
        assert all(sum(mass[a] for a in range(t+1)) == G[t+1] for t in range(T+1))
    assert crosses > 0
    return routes, crosses


def tableau_checks():
    # Flatten three rows with two isolated marks. A bit survives if it is
    # set and neither neighbor is set. Blank outer columns absorb wraparound.
    shape = None
    checks = 0
    for W, distance in [(10, 2), (11, 4), (15, 7)]:
        H = 3*W
        names = ("x", "l", "c", "r", "nl", "nr", "iso")
        values = {a: [0]*H for a in names}
        x = values["x"]
        left, right = 2, 2+distance
        x[left] = x[right] = 1
        templates = []
        for a, b, bit in [(0, left, 0), (left, left+1, 1),
                          (left+1, right, 0), (right, right+1, 1), (right+1, W, 0),
                          (W, W+1, 0)]:
            templates.append((b-a, [("x", a, bit)]))
        first = W+1

        def clause(*lits):
            templates.append((H-first, list(lits)))

        def copy(src, shift, dst, neg=False):
            clause((src, first+shift, neg), (dst, first, 1))
            clause((src, first+shift, not neg), (dst, first, 0))

        def both(a, b, dst):
            clause((a, first, 0), (b, first, 0), (dst, first, 1))
            clause((a, first, 1), (dst, first, 0))
            clause((b, first, 1), (dst, first, 0))

        for offset, name in enumerate(("l", "c", "r"), -1):
            copy("x", -W+offset, name)
        copy("l", 0, "nl", True)
        copy("r", 0, "nr", True)
        both("nl", "nr", "iso")
        both("iso", "c", "x")
        templates.append((1, [("x", 2*W+left, 1)]))
        for q in range(first, H):
            for offset, name in enumerate(("l", "c", "r"), -1):
                values[name][q] = x[q-W+offset]
            values["nl"][q] = 1-values["l"][q]
            values["nr"][q] = 1-values["r"][q]
            values["iso"][q] = values["nl"][q]*values["nr"][q]
            x[q] = values["iso"][q]*values["c"][q]
        assert x == x[:W]*3
        graph, D = compile_streams(H, names, templates)
        topology = (tuple((name, s, t) for name, s, t, _, _ in graph.jobs),
                    tuple((node, tuple(adj)) for node, adj in graph.out.items()),
                    tuple((dest, cap) for dest, _, cap in graph.e))
        if shape is None:
            shape = topology
        assert shape == topology
        occupied = set()
        for name, s, t, stock, dt in graph.jobs:
            routes = graph.paths(s, t)
            assert all(length == dt for length, _ in routes)
            kind, idx = name
            for i in range(stock):
                if kind == "X":
                    choice = values[idx][i]
                elif kind == "G":
                    choice = 0
                else:
                    valid = [j+1 for j, (a, d, sign) in enumerate(templates[idx][1])
                             if values[a][i+d] == sign]
                    assert valid
                    choice = valid[0]
                used = occupancy(routes[choice][1], i)
                assert occupied.isdisjoint(used) and i+dt < D+H
                occupied.update(used)
                checks += 1
    return checks


def main():
    print("Potential comparisons:", potential_checks())
    print("Offline order/split comparisons:", dispatch_checks())
    print("First-reveal position pairs:", lower_checks())
    print("Compiler departure groups:", compiler_checks())
    print("Unrestricted LPs (instances, timed paths):", unrestricted_checks())
    print("Fixed-topology tableau deliveries:", tableau_checks())
    print("Chain (level sizes, optimal fraction, timed paths):", chain_checks())
    print("Price algorithm deadline comparisons:", algorithm_checks())
    print("Oracle (routes, strictly increasing index steps):", route_oracle_checks())
    print("All finite checks passed. General results require the proofs.")


if __name__ == "__main__":
    main()

