"""Directed-cut optimizer. Only a from-scratch solve needs NumPy and HiGHS."""
from collections import deque
import numpy as np
import highspy as hs
from .certificate import Model, Q, require


def checked(status):
    require(status == hs.HighsStatus.kOk, "HiGHS call failed: " + str(status))


def violated_sets(model, values, integral):
    """Find subsets U without the root, with a terminal and inflow below one."""
    if integral:
        # The local constraints give each selected vertex at most one parent.
        # A disconnected terminal's parent chain ends in a directed cycle.
        parent = {v:u for (u,v,_), x in zip(model.arcs, values) if x > 0.5}
        for t in model.sites:
            path = set()
            u = t
            while u != model.root and u not in path:
                path.add(u)
                u = parent[u]
            if u != model.root:
                yield sum(1 << v for v in path)
                cycle = {u}
                v = parent[u]
                while v != u:
                    cycle.add(v)
                    v = parent[v]
                if cycle & model.terminals:
                    yield sum(1 << v for v in cycle)
        return
    # Search the residual network backwards from each terminal. Stop a
    # flow as soon as its value is one. Its reverse arc has index a xor 1.
    cap = [0. if v < 1e-8 else v for v in values]
    for t in model.sites:
        if t == model.root:
            continue
        rem, free = 1., cap.copy()
        while rem > 1e-7:
            pred = {t: -1}
            q = deque([t])
            while q and model.root not in pred:
                v = q.popleft()
                for a in model.inc[v]:
                    u = model.arcs[a][0]
                    if free[a] >= 1e-9 and u not in pred:
                        pred[u] = a
                        q.append(u)
            if model.root not in pred:
                yield sum(1 << v for v in pred)
                break
            delta = rem
            u = model.root
            while u != t:
                a = pred[u]
                delta = min(delta, free[a])
                u = model.arcs[a][1]
            u = model.root
            while u != t:
                a = pred[u]
                free[a] -= delta
                free[a ^ 1] += delta
                u = model.arcs[a][1]
            rem -= delta


def optimize(model, cut_pool, fixed, binary=False):
    h = hs.Highs()
    for key, value in (("output_flag", False), ("threads", 1),
                       ("mip_abs_gap", 0.), ("mip_rel_gap", 0.)):
        checked(h.setOptionValue(key, value))
    m = len(model.arcs)
    indices = np.arange(m, dtype=np.int32)
    lower, upper = np.zeros(m), np.ones(m)
    for a, v in fixed.items():
        lower[a] = upper[a] = v
    checked(h.addVars(m, lower, upper))
    checked(h.changeColsCost(m, indices, np.asarray([w for _, _, w in model.arcs], float)))
    if binary:
        checked(h.changeColsIntegrality(m, indices, np.ones(m, dtype=np.uint8)))
    tags = []
    todo = list(enumerate(model.rows)) + list(cut_pool.items())
    for _ in range(2000):
        lo, hi, cols, coeff, start = [], [], [], [], [0]
        for key, r in todo:
            tags.append(key)
            lo.append(r.lower)
            hi.append(hs.kHighsInf if r.upper is None else r.upper)
            cols.extend(r.plus)
            cols.extend(r.minus)
            coeff.extend([1.]*len(r.plus) + [-1.]*len(r.minus))
            start.append(len(cols))
        checked(h.addRows(len(lo), lo, hi, len(cols), start, cols, coeff))
        checked(h.run())
        require(h.getModelStatus() == hs.HighsModelStatus.kOptimal, "nonoptimal solver exit")
        solution = h.getSolution()
        x = solution.col_value
        integral = all(v < 1e-7 or v > 1-1e-7 for v in x)
        todo = []
        for mask in violated_sets(model, x, integral):
            tag = format(mask, 'x')
            if tag not in cut_pool:
                cut_pool[tag] = model.cut(mask)
                todo.append((tag, cut_pool[tag]))
        if todo:
            continue
        if binary:
            require(integral, "MIP solution is fractional")
            return x, None
        # Rounding cannot invalidate a certificate: the verifier uses the
        # ACTUAL rounded values to evaluate the residual with integer arithmetic.
        multipliers = [[tag, round(Q*y)] for tag, y in zip(tags, solution.row_dual)
                       if round(Q*y)]
        return x, multipliers
    raise RuntimeError("cut loop did not converge")


def solve(job):
    graph, k = job
    model = Model(graph, k)
    pool = {}
    root_x, dual = optimize(model, pool, {})
    x = root_x
    if any(1e-7 < v < 1-1e-7 for v in x):
        x, _ = optimize(model, pool, {}, binary=True)
    ids = sorted(i//2 for i, v in enumerate(x) if v > 0.5)
    cost = model.tree_cost(ids)

    def certify(values, rows, fixed):
        if model.bound(rows, fixed) > (cost-1)*Q:
            return {"rows":rows}
        # If rounding up the LP bound does not suffice, exhaust both values
        # of a fractional arc. Only one of the 2,000 stored cases needs this.
        choices = [a for a,v in enumerate(values) if a not in fixed and 1e-7<v<1-1e-7]
        require(choices, "unable to certify an integral subproblem")
        a = min(choices, key=lambda j: abs(values[j]-.5))
        node = {"split":a}
        for val in (0, 1):
            bounds = {**fixed, a: val}
            vx, dy = optimize(model, pool, bounds)
            node[str(val)] = certify(vx, dy, bounds)
        return node

    proof = certify(root_x, dual, {})
    record = dict(id=graph["id"], k=k, opt=cost, edges=ids, proof=proof)
    model.verify(record)
    return record
