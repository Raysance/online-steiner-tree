"""Cost model for a persistent KV block. No Mooncake code or hardware is used."""
from .steiner import greedy


def complete_racks(racks, width, local=1, remote=4):
    if not (racks >= 1 and width >= 1 and 0 < local <= remote):
        raise ValueError("invalid rack shape or weights")
    n = racks*width
    return [(u, v, local if u//width == v//width else remote)
            for u in range(n) for v in range(u+1, n)]


def rack_opt(order, width, local=1, remote=4):
    """Exact unperturbed optimum, including the original holder as site one."""
    k = len(set(order))
    if not k:
        return 0
    r = len({u//width for u in order})
    return (k-r)*local + (r-1)*remote


def compare(racks=8, width=8, local=1, remote=4):
    """Request all workers in round-robin rack order, starting with worker zero."""
    edges = complete_racks(racks, width, local, remote)
    order = [r*width+j for j in range(width) for r in range(racks)]
    alg = list(greedy(racks*width, edges, order))[-1]
    crossing = sum(edges[i][0]//width != edges[i][1]//width for i in alg.edges)
    source_cross = sum(u//width != order[0]//width for u in order[1:])
    return [
        {"policy": "original_holder", "workers": len(order), "cross_rack": source_cross,
         "cost": source_cross*remote + (len(order)-1-source_cross)*local},
        {"policy": "nearest_copy", "workers": len(order), "cross_rack": crossing,
         "cost": alg.cost},
        {"policy": "offline_optimum", "workers": len(order), "cross_rack": racks-1,
         "cost": rack_opt(order, width, local, remote)}
    ]
