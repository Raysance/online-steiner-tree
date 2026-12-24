#pragma once
// Compile replay.cpp with -DOST_PREFIX to enable this matched-trajectory audit.
// An old path never changes. One final tree is enough to timestamp its first
// strict cycle violation, and to compute the best one-edge swap for each prefix.
struct PrefixRow {
    long long alg=0, mst=0, gap=0, repair=0;
    int positive=0, sufficient=0;
    std::array<int,145> first{};
};

struct Paths {
    std::array<int,N> parent, weight, depth;

    Paths(const Tree& tree, const Instance& graph, int source) {
        std::array<int,N> head;
        std::array<int,2*N> next, to, cost;
        head.fill(-1);
        int m=0;
        auto link = [&](int a,int b,int w) {
            to[m]=b; cost[m]=w; next[m]=head[a]; head[a]=m++;
        };
        for (int i=0;i<M;++i) if (tree.bought[i]) {
            const auto [a,b,w]=graph.edges[i];
            link(a,b,w); link(b,a,w);
        }
        std::array<int,N> q;
        int size=0;
        q[size++]=source;
        depth[source]=weight[source]=0; parent[source]=-1;
        for (int j=0;j<size;++j) {
            int x=q[j];
            for (int i=head[x];i!=-1;i=next[i]) {
                int y=to[i];
                if (y==parent[x]) continue;
                parent[y]=x;
                depth[y]=depth[x]+1;
                weight[y]=cost[i];
                q[size++]=y;
            }
        }
        assert(size==tree.size);
    }
    int bottleneck(int a, int b) const {
        int heaviest=0;
        while (a!=b) {
            if (depth[a]<depth[b]) std::swap(a,b);
            heaviest=std::max(heaviest,weight[a]);
            a=parent[a];
        }
        return heaviest;
    }
};

std::string simulate(const Instance& g, int runs) {
    const Cache cache(g);
    auto order=g.sites;
    constexpr int MAX_K=K.back();
    Permutations random(58200000u+N*10000+MAX_K*101+g.id);
    std::array<PrefixRow,4> totals{};
    for (int run=0;run<runs;++run) {
        random.shuffle(order.data(),MAX_K);
        Tree t;
        std::array<int,N> entered{};
        std::array<int,4> gap{}, changes{}, gains{};
        int pos=0;
        for (size_t h=0;h<K.size();++h) {
            for (;pos<K[h];++pos)
                t.add(order[pos],cache.routes[order[pos]],&entered,pos+1);
            const Diagnostic d=inspect(g,cache,t);
            gap[h]=t.cost-d.mst;
            changes[h]=d.changes;
            totals[h].alg+=t.cost;
            totals[h].mst+=d.mst;
            if (h) assert(gap[h]>=gap[h-1]);
        }
        const Paths paths(t,g,order[0]);
        int first=MAX_K+1;
        for (int i=0;i<M;++i) {
            const auto [a,b,w]=g.edges[i];
            if (t.bought[i] || !entered[a] || !entered[b]) continue;
            const int gain=paths.bottleneck(a,b)-w;
            if (gain<=0) continue;
            const int when=std::max(entered[a],entered[b]);
            first=std::min(first,when);
            const auto idx=std::lower_bound(K.begin(),K.end(),when)-K.begin();
            gains[idx]=std::max(gains[idx],gain);
        }
        int best=0;
        for (size_t h=0;h<K.size();++h) {
            auto& row=totals[h];
            best=std::max(best,gains[h]);
            assert((first<=K[h]) == (gap[h]>0));
            assert(best<=gap[h] && (best==gap[h])==(changes[h]<=1));
            row.gap+=gap[h];
            row.repair+=best;
            row.positive+=int(gap[h]>0);
            row.sufficient+=int(gap[h]>0 && best==gap[h]);
            ++row.first[first<=K[h]?first:0];  // 0 means censored (no violation yet)
        }
    }
    std::ostringstream out;
    for (size_t h=0;h<K.size();++h) {
        const auto& r=totals[h];
        out << g.id << ',' << K[h] << ',' << runs << ',' << r.alg << ',' << r.mst
            << ',' << r.gap << ',' << r.repair << ',' << r.positive << ','
            << r.sufficient << ',';
        bool sep=false;
        for (int i=0;i<=K[h];++i) if (r.first[i]) {
            if (sep) out << ';';
            out<<i<<':'<<r.first[i]; sep=true;
        }
        out << '\n';
    }
    return out.str();
}
