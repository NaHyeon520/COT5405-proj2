// transcript_flow.cpp
// Compile: g++ -std=c++17 -O2 transcript_flow.cpp -o transcript_flow
// Run: ./transcript_flow

#include <iostream>
#include <vector>
#include <queue>
#include <unordered_map>
#include <random>
#include <chrono>
#include <stack>
#include <climits>
#include <algorithm>
#include <iomanip>
#include <fstream>
#include <streambuf>

using namespace std;
using ll = long long;

/*
  TeeBuf: duplicates anything written to it to two underlying streambufs.
  We'll use this to make std::cout write both to console and to a log file.
*/
struct TeeBuf : public std::streambuf {
    std::streambuf *sb1;
    std::streambuf *sb2;
    TeeBuf(std::streambuf* a, std::streambuf* b) : sb1(a), sb2(b) {}
    virtual int overflow(int c) override {
        if (c == EOF) return !EOF;
        int r1 = sb1->sputc(c);
        int r2 = sb2->sputc(c);
        return (r1 == EOF || r2 == EOF) ? EOF : c;
    }
    virtual int sync() override {
        int r1 = sb1->pubsync();
        int r2 = sb2->pubsync();
        return (r1 == 0 && r2 == 0) ? 0 : -1;
    }
};

/*
  Edge structure used by max-flow implementation:
  - to: destination vertex
  - rev: index of the reverse edge in g[to]
  - cap: remaining capacity on this edge (residual capacity)
  - orig_cap: original capacity (kept for flow reading)
*/
struct Edge {
    int to;
    int rev;
    ll cap;
    ll orig_cap;
    Edge(int _to, int _rev, ll _cap) : to(_to), rev(_rev), cap(_cap), orig_cap(_cap) {}
};

/*
  Max-flow implementation:
  - uses level graph (BFS) + blocking flow (DFS)
  - methods: init(n), add_edge(u,v,c), maxflow(s,t)
*/
struct MaxFlowAlgorithm {
    int n;
    vector<vector<Edge>> g;
    vector<int> level, it;
    MaxFlowAlgorithm(int n=0) { init(n); }
    void init(int n_) { n = n_; g.assign(n, {}); level.assign(n, -1); it.assign(n,0); }
    void add_edge(int u, int v, ll c) {
        // forward edge: (u->v) with capacity c
        // backward edge: (v->u) with capacity 0
        Edge a(v, (int)g[v].size(), c);
        Edge b(u, (int)g[u].size(), 0);
        g[u].push_back(a);
        g[v].push_back(b);
    }
    bool bfs(int s, int t) {
        // build level graph
        fill(level.begin(), level.end(), -1);
        queue<int> q;
        level[s]=0; q.push(s);
        while(!q.empty()){
            int v=q.front(); q.pop();
            for(const Edge &e : g[v]){
                if(level[e.to] < 0 && e.cap > 0){
                    level[e.to] = level[v] + 1;
                    q.push(e.to);
                }
            }
        }
        return level[t] >= 0;
    }
    ll dfs(int v, int t, ll f) {
        // send flow on level graph
        if(v==t) return f;
        for(int &i = it[v]; i < (int)g[v].size(); ++i){
            Edge &e = g[v][i];
            if(e.cap>0 && level[e.to] == level[v]+1){
                ll got = dfs(e.to, t, min(f, e.cap));
                if(got>0){
                    e.cap -= got;
                    g[e.to][e.rev].cap += got;
                    return got;
                }
            }
        }
        return 0;
    }
    ll maxflow(int s, int t) {
        // main loop
        ll flow = 0;
        const ll INF = (ll)4e18;
        while(bfs(s,t)){
            fill(it.begin(), it.end(), 0);
            while(true){
                ll pushed = dfs(s,t,INF);
                if(pushed==0) break;
                flow += pushed;
            }
        }
        return flow;
    }
};

// Represent original DAG edges with indices (for mapping back to transcripts)
struct OrigEdge {
    int u, v;
    int id;
};

int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    // Open log file (append). All cout output will be duplicated to this file.
    ofstream logfile("results.txt", ios::app);
    if(!logfile.is_open()){
        cerr << "Failed to open results.txt for writing.\n";
        return 1;
    }
    // set up tee for cout
    std::streambuf* orig_buf = cout.rdbuf();
    TeeBuf tbuf(orig_buf, logfile.rdbuf());
    cout.rdbuf(&tbuf);

    // Experiment parameters: edit these to run different experiments
    vector<int> N_list = {10, 20, 30, 40, 50, 60, 70};                 // node counts to try
    vector<double> prob_list = {0.5, 0.7, 0.9};        // edge probabilities (controls expected |E|)
    int base_num_transcripts = 6;                       // base number of transcripts (will be scaled down if cannot generate)
    int base_num_reads = 200;                           // baseline reads (will be scaled with N)
    
    unsigned global_seed = (unsigned)chrono::high_resolution_clock::now().time_since_epoch().count();
    mt19937 global_rng(global_seed);

    cout << fixed << setprecision(6);

    // Outer loops: iterate through experiment configurations
    for(int N : N_list){
        for(double edge_prob : prob_list){
            // Start experiment timer
            auto exp_start = chrono::high_resolution_clock::now();

            // scale reads/transcripts modestly with N for more meaningful timings
            int num_transcripts = base_num_transcripts;
            int num_reads = max(base_num_reads, N * 10);

            // Use a per-experiment seed so experiments differ
            unsigned seed = global_rng();
            mt19937 rng(seed);

            // 1) Generate DAG
            // nodes: 0..N-1. Allow edges i->j for i<j with probability 'edge_prob'
            vector<OrigEdge> edges;
            vector<vector<int>> adj(N);
            int eid = 0;
            for(int i=0;i<N;i++){
                for(int j=i+1;j<N;j++){
                    if((double)uniform_real_distribution<>(0.0,1.0)(rng) < edge_prob){
                        edges.push_back({i,j,eid});
                        adj[i].push_back(j);
                        eid++;
                    }
                }
            }
            if(eid==0){
                cerr << "Generated no edges. Reduce randomness or increase edge_prob.\n";
                continue; // skip this experiment
            }

            cout << "=== Experiment: N="<<N<<", edge_prob="<<edge_prob<<" ===\n";
            cout << "Generated DAG with N="<<N<<", E="<<eid<<"\n";

            // Build mapping from (u,v) to edge id for quick lookup
            unordered_map<long long,int> uv2id;
            uv2id.reserve(edges.size()*2 + 10);
            for(auto &e: edges){
                long long key = ((long long)e.u<<32) | (unsigned)e.v;
                uv2id[key] = e.id;
            }

            // 2) Generate candidate transcripts as random s->t paths (s=0,t=N-1)
            int s = 0, t = N-1;
            vector<vector<int>> transcripts; // store as list of edge ids along path

            // make_random_path: do a greedy random walk from s to t (increasing node indices)
            auto make_random_path = [&](int max_attempts=1000)->vector<int>{
                vector<int> path_nodes;
                int cur = s;
                path_nodes.push_back(cur);
                int attempts = 0;
                while(cur != t && attempts < max_attempts){
                    vector<int> cand;
                    for(int v: adj[cur]) if(v>cur) cand.push_back(v);
                    if(cand.empty()) break;
                    int nxt = cand[rng() % cand.size()];
                    path_nodes.push_back(nxt);
                    cur = nxt;
                    attempts++;
                    if((int)path_nodes.size() > N) break;
                }
                if(path_nodes.back() != t) return {}; // fail
                vector<int> epath;
                for(size_t i=0;i+1<path_nodes.size();++i){
                    long long key = ((long long)path_nodes[i]<<32) | (unsigned)path_nodes[i+1];
                    if(uv2id.count(key)==0) { epath.clear(); break; }
                    epath.push_back(uv2id[key]);
                }
                return epath;
            };

            // Attempt to generate distinct transcripts (allow fewer if not possible)
            int attempts = 0;
            while((int)transcripts.size() < num_transcripts && attempts < num_transcripts*200){
                auto p = make_random_path();
                if(!p.empty()){
                    bool dup=false;
                    for(auto &q: transcripts) if(q==p) { dup=true; break; }
                    if(!dup) transcripts.push_back(p);
                }
                attempts++;
            }
            cout << "Generated "<<transcripts.size()<<" transcript(s)\n";
            if(transcripts.empty()){
                cerr << "No transcripts could be generated. Try increasing edge density.\n";
                continue;
            }

            // 3) Generate random reads (observations)
            // Each read is produced by:
            //  - choose a transcript uniformly at random
            //  - choose a contiguous segment of its edges of random length >=1
            vector<vector<int>> reads; reads.reserve(num_reads);
            uniform_int_distribution<int> tidist(0, (int)transcripts.size()-1);
            for(int i=0;i<num_reads;i++){
                int tid = tidist(rng);
                auto &p = transcripts[tid];
                if(p.empty()) continue;
                int L = (int)p.size();
                int a = uniform_int_distribution<int>(0, L-1)(rng);
                int b = uniform_int_distribution<int>(a, L-1)(rng);
                vector<int> Ew;
                for(int k=a;k<=b;k++) Ew.push_back(p[k]);
                reads.push_back(Ew);
            }
            cout << "Generated "<<reads.size()<<" reads (observations)\n";

            // 4) Compute capacities c(e) by counting supports
            vector<ll> cap(eid, 0);
            for(auto &w: reads){
                for(int e: w) cap[e] += 1;
            }

            cout << "Edge capacities (id: u->v : cap):\n";
            for(auto &e: edges){
                if (cap[e.id] <= 0) continue; // skip zero-capacity edges
                cout << "  " << e.id << ": " << e.u << "->" << e.v << " : " << cap[e.id] << "\n";
            }

            // 5) Build MaxFlowAlgorithm network with capacities c(e) (skip zero-capacity edges)
            MaxFlowAlgorithm din; din.init(N);
            // We'll need to remember which MaxFlowAlgorithm-edge corresponds to original edge for flow reading.
            // We'll store indices: for each original edge id, store pair (u, index in g[u])
            vector<pair<int,int>> edge_loc(eid, {-1,-1});
            for(auto &e: edges){
                if(cap[e.id] > 0){
                    int u = e.u, v = e.v;
                    int idx_in_u = (int)din.g[u].size();
                    din.add_edge(u, v, cap[e.id]);
                    edge_loc[e.id] = {u, idx_in_u};
                } else {
                    edge_loc[e.id] = {-1,-1}; // not added
                }
            }

            // 6) Compute max-flow (measure time)
            cout << "Computing max-flow from " << s << " to " << t << " ...\n";
            auto tstart = chrono::high_resolution_clock::now();
            ll maxflow = din.maxflow(s, t);
            auto tend = chrono::high_resolution_clock::now();
            double mf_seconds = chrono::duration_cast<chrono::duration<double>>(tend - tstart).count();
            cout << "Max-flow = " << maxflow << " (computed in " << mf_seconds << "s)\n";

            // 7) For each forward original edge, compute flow_on_edge = original_capacity - residual_cap
            vector<ll> flow_on_edge(eid, 0);
            for(auto &e: edges){
                int id = e.id;
                auto loc = edge_loc[id];
                if(loc.first == -1) { flow_on_edge[id] = 0; continue; }
                int u = loc.first;
                int idx = loc.second;
                if(idx >= (int)din.g[u].size()){
                    // shouldn't happen, but handle safely
                    flow_on_edge[id] = 0;
                    continue;
                }
                Edge &edge_in_dinic = din.g[u][idx];
                ll orig = edge_in_dinic.orig_cap;
                ll resid = edge_in_dinic.cap; // remaining capacity
                ll used = orig - resid;
                flow_on_edge[id] = used;
            }

            cout << "Edge flows after max-flow (edge_id : flow):\n";
            for(auto &e: edges){
                if (flow_on_edge[e.id] <= 0) continue; // skip zero-flow edges
                cout << "  " << e.id << " : " << flow_on_edge[e.id] << "\n";
            }

            // 8) Flow decomposition: repeatedly find s->t path using edges with flow_on_edge > 0
            vector<vector<int>> flow_adj(N);
            for(auto &e: edges){
                if(flow_on_edge[e.id] > 0){
                    flow_adj[e.u].push_back(e.id);
                }
            }

            vector<pair<vector<int>, ll>> decomposition; // list of (list of edge ids, amount)
            while(true){
                // find s->t path using DFS on edges with positive flow_on_edge
                vector<int> parent_edge(N, -1);
                vector<char> vis(N, 0);
                stack<int> st;
                st.push(s); vis[s]=1;
                bool found = false;
                while(!st.empty() && !found){
                    int u = st.top(); st.pop();
                    for(int eid_local: flow_adj[u]){
                        int v = edges[eid_local].v;
                        if(flow_on_edge[eid_local] <= 0) continue;
                        if(!vis[v]){
                            parent_edge[v] = eid_local;
                            vis[v] = 1;
                            if(v == t){ found = true; break; }
                            st.push(v);
                        }
                    }
                }
                if(!found) break;
                // reconstruct path from parent_edge
                vector<int> path_edges;
                int cur = t;
                while(cur != s){
                    int e_id = parent_edge[cur];
                    if(e_id < 0){ break; } // safety
                    path_edges.push_back(e_id);
                    cur = edges[e_id].u;
                }
                reverse(path_edges.begin(), path_edges.end());
                // compute bottleneck (minimum residual flow_on_edge on path)
                ll bottleneck = LLONG_MAX;
                for(int pe : path_edges) bottleneck = min(bottleneck, flow_on_edge[pe]);
                if(bottleneck <= 0) break;
                // subtract bottleneck from each edge on path
                for(int pe : path_edges){
                    flow_on_edge[pe] -= bottleneck;
                    // lazy removal: we keep flow_adj but ignore edges with flow_on_edge <= 0
                }
                decomposition.push_back({path_edges, bottleneck});
            }

            cout << "Decomposed into " << decomposition.size() << " path-flow(s):\n";
            for(size_t i=0;i<decomposition.size();++i){
                auto &pr = decomposition[i];
                auto &pedges = pr.first;
                ll amt = pr.second;
                cout << " Path " << i << " amount=" << amt << " edges:";
                for(int idd : pedges) cout << " " << idd;
                cout << "\n";
            }

            // 9) Map decomposed paths to candidate transcripts
            vector<ll> x_p(transcripts.size(), 0);
            int unmatched = 0;
            for(auto &pr: decomposition){
                auto &pedges = pr.first;
                ll amt = pr.second;
                bool matched = false;
                for(size_t idx=0; idx<transcripts.size(); ++idx){
                    if(transcripts[idx] == pedges){
                        x_p[idx] += amt;
                        matched = true;
                        break;
                    }
                }
                if(!matched) unmatched++;
            }

            cout << "Transcript assignments (x_p):\n";
            for(size_t i=0;i<transcripts.size();++i){
                cout << "  transcript " << i << " (edges:";
                for(int e: transcripts[i]) cout << " " << e;
                cout << ") : x_p=" << x_p[i] << "\n";
            }
            if(unmatched>0) cout << "Note: " << unmatched << " decomposed path(s) did not match any candidate transcript exactly.\n";

            // final consistency check
            ll sum_xp = 0;
            for(auto v: x_p) sum_xp += v;
            cout << "Sum assigned to known transcripts = " << sum_xp << "\n";
            cout << "Total max-flow = " << maxflow << "\n";
            if(sum_xp <= maxflow) cout << "Consistency: assigned <= maxflow OK\n";
            else cout << "Warning: assigned > maxflow (unexpected)\n";

            // Experiment total time
            auto exp_end = chrono::high_resolution_clock::now();
            double exp_seconds = chrono::duration_cast<chrono::duration<double>>(exp_end - exp_start).count();
            cout << "Experiment total time: " << exp_seconds << "s\n\n";
        }
    }

    // restore cout buffer and close log
    cout.rdbuf(orig_buf);
    logfile.close();

    return 0;
}
