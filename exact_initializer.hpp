#pragma once
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include "network_simplex/network_simplex_simple.h"

namespace exact_ot {
using I = long long;
struct Edge { int u, v; I flow; };
struct Result {
    std::vector<Edge> tree;
    std::vector<I> h;
    __int128 objective = 0;
    double solve_seconds = 0, recovery_seconds = 0;
};
struct DSU {
    std::vector<int> p;
    explicit DSU(int n) : p(n) { std::iota(p.begin(), p.end(), 0); }
    int find(int u) { while (p[u] != u) { p[u] = p[p[u]]; u = p[u]; } return u; }
    bool join(int u, int v) { u=find(u); v=find(v); if(u==v) return false; p[u]=v; return true; }
};
inline std::string decimal(__int128 x) {
    if (!x) return "0";
    bool neg=x<0; if(neg) x=-x;
    std::string s;
    while(x) { s.push_back('0'+x%10); x/=10; }
    if(neg) s.push_back('-'); std::reverse(s.begin(),s.end()); return s;
}

// Returns an exact primal/dual certificate and a real spanning basis.
// The caller retains C so construction never recomputes point distances.
inline Result solve(int na, int nb, const std::vector<I>& mass, const std::vector<I>& C) {
    const int N=na+nb;
    if(na<=0 || nb<=0 || mass.size()!=size_t(N) || C.size()!=size_t(na)*nb)
        throw std::invalid_argument("Invalid OT dimensions");
    __int128 sa=0,sb=0;
    std::vector<int> a,b;
    for(int u=0;u<N;++u) {
        if(mass[u]<0) throw std::invalid_argument("Negative mass");
        if(u<na) { sa+=mass[u]; if(mass[u]) a.push_back(u); }
        else { sb+=mass[u]; if(mass[u]) b.push_back(u); }
    }
    if(sa!=sb) throw std::invalid_argument("Supply and demand totals differ");
    if(sa>std::numeric_limits<I>::max()/16) throw std::overflow_error("Mass exceeds supported integer range");
    const I cost_limit=std::numeric_limits<I>::max()/(64*I(N+1));
    for(I c:C) if(c<0 || c>cost_limit) throw std::overflow_error("Cost exceeds supported nonnegative integer range");
    const bool empty=sa==0;
    // A one-edge auxiliary positive problem selects potentials for the zero-mass case.
    if(empty) { a.push_back(0); b.push_back(na); }
    Result out; out.h.resize(N);
    DSU components(N);
    std::vector<I> supply, demand;
    for(int u:a) supply.push_back(empty?1:mass[u]);
    for(int v:b) demand.push_back(empty?-1:-mass[v]);
    const auto start=std::chrono::steady_clock::now();
    {
        lemon::FullBipartiteDigraph graph(a.size(),b.size());
        using Solver=lemon::NetworkSimplexSimple<lemon::FullBipartiteDigraph,I,I,int64_t>;
        // No iteration cap: this library can otherwise report OPTIMAL after early exit.
        Solver net(graph,true,a.size()+b.size(),int64_t(a.size())*b.size(),0);
        net.loadBipartiteCosts([&](int i, int j) {
            return C[size_t(a[i])*nb + (b[j-a.size()]-na)];
        });
        net.supplyMap(supply.data(),supply.size(),demand.data(),demand.size());
        if(net.run()!=Solver::OPTIMAL) throw std::runtime_error("Network simplex did not return OPTIMAL");
        I origin=net.potential(0);
        for(size_t i=0;i<a.size();++i) out.h[a[i]]=origin-net.potential(i);
        for(size_t j=0;j<b.size();++j) out.h[b[j]]=origin-net.potential(a.size()+j);
        net.visitBasis([&](int i,int j,I f) {
            if(i<0 || i>=int(a.size()) || j<int(a.size()) || j>=int(a.size()+b.size()))
                throw std::runtime_error("Unexpected basis arc");
            int u=a[i],v=b[j-a.size()];
            if(!components.join(u,v)) throw std::runtime_error("Cyclic solver basis");
            out.tree.push_back({u,v,empty?0:f});
        });
    }
    const auto solved=std::chrono::steady_clock::now();
    out.solve_seconds=std::chrono::duration<double>(solved-start).count();

    // Real basis components are balanced and each contains both positive sides.
    // Dijkstra on component arcs r_uv >= 0 selects zero-flow bridges. Shifting
    // h by -distance makes those bridges tight and preserves every dual inequality.
    std::vector<int> label(N,-1), roots(N,-1);
    int count=0;
    for(int u:a) { int r=components.find(u); if(roots[r]<0) roots[r]=count++; label[u]=roots[r]; }
    for(int v:b) { int r=components.find(v); if(roots[r]<0) throw std::runtime_error("Unbalanced basis component"); label[v]=roots[r]; }
    const I INF=std::numeric_limits<I>::max()/4;
    std::vector<I> distance(count,INF);
    std::vector<bool> done(count,false);
    std::vector<Edge> parent(count,{-1,-1,0});
    std::vector<std::vector<int>> rows(count);
    for(int u:a) rows[label[u]].push_back(u);
    distance[0]=0;
    for(int step=0;step<count;++step) {
        int q=-1;
        for(int k=0;k<count;++k) if(!done[k] && (q<0 || distance[k]<distance[q])) q=k;
        if(q<0 || distance[q]==INF) throw std::runtime_error("Disconnected component graph");
        done[q]=true;
        for(int u:rows[q]) for(int v:b) {
            I r=C[size_t(u)*nb+v-na]-out.h[u]+out.h[v];
            if(r<0) throw std::runtime_error("Solver dual certificate is infeasible");
            int k=label[v];
            if(!done[k] && distance[k]>distance[q]+r) {
                distance[k]=distance[q]+r; parent[k]={u,v,0};
            }
        }
    }
    for(int u:a) out.h[u]-=distance[label[u]];
    for(int v:b) out.h[v]-=distance[label[v]];
    for(int k=1;k<count;++k) out.tree.push_back(parent[k]);

    // Zero-mass vertices attach as tight leaves without perturbing input mass.
    for(int u=0;u<na;++u) if(label[u]<0) {
        I best=INF; int target=-1;
        for(int v:b) { I h=C[size_t(u)*nb+v-na]+out.h[v]; if(h<best) { best=h; target=v; } }
        out.h[u]=best; out.tree.push_back({u,target,0});
    }
    for(int v=na;v<N;++v) if(label[v]<0) {
        I best=-INF; int source=-1;
        for(int u=0;u<na;++u) { I h=out.h[u]-C[size_t(u)*nb+v-na]; if(h>best) { best=h; source=u; } }
        out.h[v]=best; out.tree.push_back({source,v,0});
    }

    DSU tree(N); std::vector<__int128> balance(N,0);
    if(out.tree.size()!=size_t(N-1)) throw std::runtime_error("Incorrect basis size");
    for(auto e:out.tree) {
        if(e.u<0 || e.u>=na || e.v<na || e.v>=N || e.flow<0 || !tree.join(e.u,e.v))
            throw std::runtime_error("Invalid primal tree");
        I c=C[size_t(e.u)*nb+e.v-na];
        if(c-out.h[e.u]+out.h[e.v]!=0) throw std::runtime_error("Non-tight basis edge");
        balance[e.u]+=e.flow; balance[e.v]+=e.flow;
        out.objective+=__int128(c)*e.flow;
    }
    __int128 dual=0;
    for(int u=0;u<N;++u) {
        if(balance[u]!=mass[u]) throw std::runtime_error("Primal mass conservation failed");
        dual+=(u<na?1:-1)*__int128(mass[u])*out.h[u];
    }
    for(int u=0;u<na;++u) for(int j=0;j<nb;++j)
        if(C[size_t(u)*nb+j]-out.h[u]+out.h[na+j]<0)
            throw std::runtime_error("Global dual feasibility failed");
    if(dual!=out.objective) throw std::runtime_error("Nonzero primal-dual gap");
    out.recovery_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-solved).count();
    return out;
}
} // namespace exact_ot
