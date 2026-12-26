// Both experiments on the same runs. No future terminal information or OPT
// is used while constructing the online tree. Data enter on standard input.
// Each graph is handled by one worker. Output is ordered by (graph ID, k).
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <queue>
#include <sstream>
#include <string>
#include <stdexcept>
#include <thread>
#include <utility>
#include <vector>
#include "permute.hpp"

#ifndef OST_N
#define OST_N 176
#define OST_M 256
#endif
constexpr int N = OST_N, M = OST_M;
constexpr std::array<int,4> K{18, 36, 72, 144};
struct Edge { int u, v, w; };
struct Instance {
    int id;
    std::array<Edge,M> edges;
    std::array<int,N> sites;
    std::array<int,4> opt;
};
struct Route {
    std::array<int,N> dist, parent, via, order;
};
using FlagV = std::array<bool,N>;
using FlagE = std::array<bool,M>;

// The known graph is fixed for 5,000 orders. A shortest-path search from s
// always visits vertices in the same order up to hitting the built tree.
struct Cache {
    std::vector<Route> routes;
    std::array<int,M> sorted;
    std::array<int,12> first;
    explicit Cache(const Instance& g) : routes(N) {
        using Pair = std::pair<int,int>;
        std::vector<Pair> adj[N];
        for (int i=0; i<M; ++i) {
            const auto [a,b,w] = g.edges[i];
            adj[a].emplace_back(b,i);
            adj[b].emplace_back(a,i);
        }
        for (int s=0; s<N; ++s) {
            Route& r = routes[s];
            r.dist.fill(1<<29);
            r.dist[s] = 0;
            int at=0;
            std::priority_queue<Pair,std::vector<Pair>,std::greater<Pair>> pq;
            pq.emplace(0,s);
            while (!pq.empty()) {
                const auto [d,u] = pq.top();
                pq.pop();
                if (r.dist[u]!=d) continue;
                r.order[at++]=u;
                for (const auto& [v,e] : adj[u]) {
                    const int next = d + g.edges[e].w;
                    if (next < r.dist[v]) {
                        r.dist[v] = next;
                        r.parent[v] = u;
                        r.via[v] = e;
                        pq.emplace(next,v);
                    }
                }
            }
            assert(at==N);
        }
        std::iota(sorted.begin(),sorted.end(),0);
        std::sort(sorted.begin(),sorted.end(),[&](int a,int b){
            return g.edges[a].w < g.edges[b].w;
        });
        int i = 0;
        for (int w=1; w<=11; ++w) {
            while (i<M && g.edges[sorted[i]].w<w) ++i;
            first[w] = i;
        }
        assert(first[1]==0 && first[11]==M);
    }
};

struct Tree {
    FlagV used{};
    FlagE bought{};
    int cost=0, size=0, free_requests=0;
    void add(int s, const Route& r, std::array<int,N>* first_seen=nullptr, int time=0) {
        if (!size) {
            used[s]=true; ++size;
            if (first_seen) (*first_seen)[s] = time;
            return;
        }
        if (used[s]) {++free_requests; return;}
        int i=0;
        while (i<N && !used[r.order[i]]) ++i;
        assert(i<N);
        int u=r.order[i];
        cost+=r.dist[u];
        while (u!=s) {
            assert(!bought[r.via[u]]);
            bought[r.via[u]]=true;
            u=r.parent[u];
            assert(!used[u]);
            used[u]=true;
            if (first_seen) (*first_seen)[u] = time;
            ++size;
        }
    }
};

struct UnionFind {
    std::array<int,N> parent;
    UnionFind() {parent.fill(-1);}
    int root(int a) {
        int i=a;
        while (parent[i]>=0) i=parent[i];
        while (i!=a) {int h=parent[a];parent[a]=i;a=h;}
        return i;
    }
    bool join(int u,int v) {
        int a=root(u), b=root(v);
        if (a==b) return false;
        if (parent[a]>parent[b]) std::swap(a,b);
        parent[a]+=parent[b];
        parent[b]=a;
        return true;
    }
};

struct Diagnostic {
    int mst=0, changes=0, surplus=0;
};
// Equal-weight ties favor the already purchased edges. Equivalently,
// Kruskal minimizes N*cost + number_of_new_edges on the induced graph.
Diagnostic inspect(const Instance& g, const Cache& cache, const Tree& t) {
    Diagnostic d;
    UnionFind components;
    int count=0;
    for (int w=1; w<=10; ++w) {
        for (int old=1; old>=0; --old) {
            for (int i=cache.first[w]; i<cache.first[w+1]; ++i) {
                int j=cache.sorted[i];
                if (int(t.bought[j])!=old) continue;
                const auto& e=g.edges[j];
                if (!t.used[e.u] || !t.used[e.v]) continue;
                if (!components.join(e.u,e.v)) { ++d.surplus; continue; }
                d.mst+=e.w;
                ++count;
                if (!old) ++d.changes;
            }
        }
    }
    assert(count==t.size-1);
    assert(d.mst<=t.cost && ((d.mst==t.cost)==(d.changes==0)));
    return d;
}

// The prefix diagnostic and the main batch share one implementation.
#ifdef OST_PREFIX
#include "prefix.hpp"
#elif defined(OST_TIES)
#include "ties.hpp"
#else
struct Totals {
    long long cost=0, mst=0, vertices=0, extra=0, swaps=0, free=0;
    int match=0, possible=0, exact=0, near=0;
    int first_mst_only=0, first_opt=0, cost_mst_only=0;
    std::map<int,int> hist;
    std::array<int,M> purchases{};
    void record(const Tree& t, const Diagnostic& d, int opt, int run) {
        assert(opt<=d.mst && d.mst<=t.cost);
        ++hist[t.cost];
        for (int e=0; e<M; ++e) purchases[e]+=int(t.bought[e]);
        cost+=t.cost;
        mst+=d.mst;
        vertices+=t.size;
        extra+=d.surplus;
        swaps+=d.changes;
        free+=t.free_requests;
        match+=int(t.cost==d.mst);
        possible+=int(d.mst==opt);
        exact+=int(t.cost==opt);
        near+=int(10*t.cost<=11*opt);
        if (t.cost==opt && !first_opt) first_opt=run;
        if (t.cost==d.mst && d.mst>opt && !first_mst_only) {
            first_mst_only=run;
            cost_mst_only=t.cost;
        }
    }
};

std::string simulate(const Instance& g, int runs, std::string& frequencies) {
    const Cache cache(g);
    std::ostringstream out, counts;
    for (size_t h=0; h<K.size(); ++h) {
        int k=K[h];
        Totals t;
        auto order=g.sites;
        // The original k=36 experiment had its own order stream.
        Permutations random((k==36?98200000u:58200000u)+N*10000+k*101+g.id);
        for (int j=1; j<=runs; ++j) {
            random.shuffle(order.data(),k);
            Tree online;
            for (int a=0; a<k; ++a) online.add(order[a],cache.routes[order[a]]);
            const auto d=inspect(g,cache,online);
            t.record(online,d,g.opt[h],j);
        }
        out << g.id << ',' << k << ',' << runs << ',' << g.opt[h] << ','
            << t.cost << ',' << t.mst << ',' << t.vertices << ',' << t.extra << ','
            << t.free << ',' << t.swaps << ',' << t.match << ',' << t.possible << ','
            << t.exact << ',' << t.near << ',' << t.first_mst_only << ','
            << t.cost_mst_only << ',' << t.first_opt << ',';
        bool sep=false;
        for (const auto& [x,f]:t.hist) {
            if (sep) out << ';';
            out << x << ':' << f;
            sep=true;
        }
        out << '\n';
        counts << g.id << ',' << k << ',' << runs << ',' << t.cost;
        for (int f:t.purchases) counts << ',' << f;
        counts << '\n';
    }
    frequencies=counts.str();
    return out.str();
}

#endif

int main(int argc, char** argv) {
    const int jobs = argc>1 ? std::stoi(argv[1]) : 2;
    int count=0, runs=0;
    if (!(std::cin>>count>>runs) || jobs<1 || jobs>32 ||
        count<1 || count>500 || runs<1 || runs>5000) return 2;
    std::vector<Instance> graphs(count);
    for (auto& g:graphs) {
        std::cin >> g.id;
        for (auto& e:g.edges) {
            std::cin >> e.u >> e.v >> e.w;
            if (!std::cin || e.u<0 || e.u>=N || e.v<0 || e.v>=N ||
                e.u==e.v || e.w<1 || e.w>10) return 3;
        }
        for (int& x:g.sites) { std::cin >> x; if (!std::cin || x<0 || x>=N) return 3; }
        for (int& x:g.opt) { std::cin >> x; if (!std::cin || x<=0) return 3; }
    }
    std::vector<std::string> lines(count);
#if !defined(OST_PREFIX) && !defined(OST_TIES)
    std::vector<std::string> frequencies(count);
#endif
    std::atomic<int> next(0), done(0);
    auto worker=[&](){
        for (;;) {
            int i=next++;
            if (i>=count) return;
#if defined(OST_PREFIX) || defined(OST_TIES)
            lines[i]=simulate(graphs[i],runs);
#else
            lines[i]=simulate(graphs[i],runs,frequencies[i]);
#endif
            int n=++done;
            if (n%100==0) std::cerr << n << " / " << count << " graphs replayed\n";
        }
    };
    std::vector<std::thread> workers;
    for (int t=0;t<jobs;++t) workers.emplace_back(worker);
    for (auto& w:workers) w.join();
#ifdef OST_PREFIX
    std::cout << "id,k,runs,sum_alg,sum_mst,sum_gaps,sum_best_swap,positive,"
                 "one_swap_suffices,first_failure_histogram\n";
#elif defined(OST_TIES)
    std::cout << "id,k,runs,opt,sum_base,sum_alt,wins,losses,tied_steps,changed_steps,"
                 "truncated_steps,base_within,alt_within\n";
#else
    // Keep the old histogram stream byte-identical. Record edge counts in
    // input order, one row per graph and k, from exactly the same decisions.
    if (argc>2) {
        std::ofstream counts(argv[2]);
        counts << "id,k,runs,sum_alg";
        for (int e=0; e<M; ++e) counts << ",e" << e;
        counts << '\n';
        for (const auto& row:frequencies) counts << row;
        counts.close();
        if (!counts) return 4;
    }
    std::cout << "id,k,runs,opt,sum_alg,sum_mst,sum_vertices,sum_surplus,sum_free,"
                 "sum_changes,alg_eq_mst,mst_eq_opt,alg_eq_opt,within_10,"
                 "first_mst_only,cost_mst_only,first_opt,cost_histogram\n";
#endif
    for (auto& line:lines) std::cout << line;
    return std::cout ? 0 : 1;
}
