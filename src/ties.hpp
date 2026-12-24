#pragma once
// A limited tie policy. Candidate 1 is exactly the ordinary Dijkstra path.
// All candidates have the minimum possible immediate cost. No order suffix
// or current/future terminal set enters the policy.
constexpr int TIE_CAP = 32;
using AdjList = std::array<std::vector<std::pair<int,int>>,N>;
struct TieTree {
    FlagV used{};
    std::array<int,N> dist;
    int cost=0, ties=0, changed=0, capped=0, n=0;
    TieTree() {dist.fill(1<<29);}

    void add(int s, const Cache& cache, const Instance& g, const AdjList& adj) {
        if (used[s]) return;
        if (!n) {
            ++n;
            used[s]=true;
            dist=cache.routes[s].dist;
            return;
        }
        const auto& r=cache.routes[s];
        const int charge=dist[s];
        int best=1<<29, seen=0, best_len=0, winner=0;
        std::array<int,N> path{}, best_path{}, next_dist{}, best_dist{};
        // Walk strictly decreasing distances. Positive weights imply that
        // internal vertices of a cheapest attachment path are all new.
        auto visit = [&](auto&& self, int u, int len)->void {
            if (seen>TIE_CAP) return;
            if (u==s) {
                if (++seen>TIE_CAP) return;
                next_dist=dist;
                for (int i=0;i<len;++i) {
                    const auto& via=cache.routes[path[i]].dist;
                    for (int x=0;x<N;++x)
                        next_dist[x]=std::min(next_dist[x],via[x]);
                }
                int score=std::accumulate(next_dist.begin(),next_dist.end(),0);
                if (score<best) {
                    winner=seen;
                    best=score;
                    best_len=len;
                    best_dist=next_dist;
                    std::copy_n(path.begin(), len, best_path.begin());
                }
                return;
            }
            const int v0=r.parent[u];
            path[len]=v0;
            self(self,v0,len+1);
            for (const auto& [v,j]:adj[u]) {
                if (v==v0 || r.dist[v]+g.edges[j].w!=r.dist[u]) continue;
                path[len]=v;
                self(self,v,len+1);
            }
        };
        for (int u:r.order) {
            if (r.dist[u]>charge || seen>TIE_CAP) break;
            if (used[u]) {
                assert(r.dist[u]==charge);
                visit(visit,u,0);
            }
        }
        assert(winner && best_len>=1 && best_path[best_len-1]==s);
        ties+=int(seen>1);
        changed+=int(winner>1);
        capped+=int(seen>TIE_CAP);
        dist=best_dist;
        cost+=charge;
        for (int i=0;i<best_len;++i) {
            assert(!used[best_path[i]]);
            used[best_path[i]]=true;
            ++n;
        }
    }
};

std::string simulate(const Instance& g, int runs) {
    const Cache cache(g);
    AdjList adj;
    for (int j=0;j<M;++j) {
        const auto [u,v,w]=g.edges[j];
        adj[u].emplace_back(v,j);
        adj[v].emplace_back(u,j);
    }
    std::ostringstream out;
    for (size_t h=0;h<K.size();++h) {
        const int k=K[h];
        auto order=g.sites;
        Permutations random((k==36?98200000u:58200000u)+N*10000+k*101+g.id);
        long long base=0, alt=0, ties=0, changed=0, capped=0;
        int wins=0, losses=0, base_within=0, alt_within=0;
        for (int j=0; j<runs; ++j) {
            random.shuffle(order.data(),k);
            Tree b;
            TieTree a;
            for (int i=0;i<k;++i) {
                const int s=order[i];
                b.add(s,cache.routes[s]);
                a.add(s,cache,g,adj);
            }
            assert(g.opt[h]<=a.cost && g.opt[h]<=b.cost);
            if (!a.changed) assert(a.cost==b.cost);
            base+=b.cost;
            alt+=a.cost;
            wins+=int(a.cost<b.cost);
            losses+=int(a.cost>b.cost);
            ties+=a.ties;
            changed+=a.changed;
            capped+=a.capped;
            base_within+=int(10*b.cost<=11*g.opt[h]);
            alt_within+=int(10*a.cost<=11*g.opt[h]);
        }
        out<<g.id<<','<<k<<','<<runs<<','<<g.opt[h]<<','<<base<<','<<alt<<','
           <<wins<<','<<losses<<','<<ties<<','<<changed<<','<<capped<<','
           <<base_within<<','<<alt_within<<'\n';
    }
    return out.str();
}
