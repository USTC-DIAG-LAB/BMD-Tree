#include <initializer_list>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <unordered_set>
#include <ctime>
#include <vector>
#include <deque>
#include <queue>
#include <cassert>
#include <cstdint>
#include <random>
#include <cstring>
#include <limits>
#include <unordered_map>
#include <cstdlib>
#include <algorithm>
#include <bit>
#include <list>
#include <iostream>
#include <concepts>
#include <cstdio>
#include <numeric>
#include <cmath>
#include <tuple>
#include "block_pool.hpp"
#include "lct.hpp"
#include "exact_initializer.hpp"
#include <charconv>
#define int long long

using namespace std;

const int inf = std::numeric_limits<long long>::max()/4;
const double eqs = 1e-3;
const int maxn = 40005;

// Static storage is zero-initialized. Do not eagerly touch ~938 MiB
// of unused coordinates before the input dimensions are even known.
struct point {
    int x[32*32*3];
    int d;
} pot[maxn];

// Keep the wide path for arbitrary signed input. For bounded coordinates,
// signed differences and their sum are provably safe in 64 bits.
int dist(const point& a, const point& b){
    __int128 ans = 0;
    for(int i = 0; i < a.d; i++){
        __int128 delta = (__int128)a.x[i] - b.x[i];
        ans += delta >= 0 ? delta : -delta;
    }
    if(ans >= inf) throw std::overflow_error("Distance exceeds integer range");
    return (int)ans;
}

// Pack active coordinates once so adjacent points share cache lines.
// When all coordinates fit in signed 32 bits, the largest possible L1
// distance is 3072 * (2^32 - 1), which fits comfortably in int64_t.
static void build_costs(int n, int m, int d, vector<long long>& costs) {
    vector<int32_t> coords(size_t(n+m)*d);
    for (int u=0;u<n+m;++u) {
        for (int j=0;j<d;++j) {
            const auto x=pot[u].x[j];
            if (x<INT32_MIN || x>INT32_MAX) {
                for (int i=0;i<n;++i) for (int k=0;k<m;++k)
                    costs[size_t(i)*m+k]=dist(pot[i],pot[n+k]);
                return;
            }
            coords[size_t(u)*d+j]=static_cast<int32_t>(x);
        }
    }
    for (int u=0;u<n;++u) {
        const auto* x=coords.data()+size_t(u)*d;
        for (int v=0;v<m;++v) {
            const auto* y=coords.data()+size_t(n+v)*d;
            int64_t sum=0;
            for (int j=0;j<d;++j)
                sum+=std::abs(int64_t(x[j])-int64_t(y[j]));
            costs[size_t(u)*m+v]=sum;
        }
    }
}

bool ttt = 0, tttt = 0;
bool fffff = 0;

vector<int> st_sz;//每层块的大小

vector<int> st_ettu, st_ettv;//每层块的初始信息

vector<int> h;

int val_h[maxn];

vector<bool> is;

int num1 = 0, num2 = 0;

struct ett{
    int u,v;
    ett *nxt, *pre;

    void print(){
        cout << "ett: ";
        for(ett *p = this; 1; p = p -> nxt){
            cout << "(" << p -> u << "," << p -> v << ") ";
            if (p -> pre -> nxt != p) cout << 11111111 << endl;
            if(p -> nxt == this) break;
        }
        cout << endl;
    }

    void add(int k){
        for(ett *p = this; 1; p = p -> nxt){
            if(p -> u == p -> v) h[p -> u] += k;
            if(p -> nxt == this) break;
        }
    }

    void add(int u, int v, int k){
        int flag = 0;
        for(ett *p = this; 1; p = p -> nxt){
            if((p -> u == u && p -> v == v) || (p -> u == v && p -> v == u)){
                if(flag != 0) return;
                else if(p -> u == u) flag = 1;
                else flag = -1;
            }
            if(p -> u == p -> v && flag != 0){
                h[p -> u] += k * flag;
            }
        }
    }
}*h1, *h2;

bool is_inter(int a, int b, int c, int d){
    if(b < c || a > d) return 0;
    return 1; 
}

struct blk{//第一个块的起点永远是ett的头节点
#ifndef BMD_SYSTEM_ALLOCATOR
    static void* operator new(size_t);
    static void operator delete(void*) noexcept;
#endif
    blk *fa;//父节点
    blk *nxtr,*nxtc;//行列指针
    blk *prer,*prec;//行列向前指针
    blk *ch;//子节点的起点
    bool ty;//块的类型：大块，中块
    uint8_t fl;//块的层数
    uint16_t sz_r, sz_c;// Both sizes are strictly below maxn.
    long long minv, tagv;//块的维护信息
    int32_t u,v;// Original point indices, including the -1 sentinel.
    blk():fa(nullptr), nxtr(nullptr), nxtc(nullptr), prer(nullptr), prec(nullptr), ch(nullptr),
        ty(0), fl(0), sz_r(0), sz_c(0), minv(inf), tagv(0), u(-1), v(-1) {}
    void copy(blk *nb){
        if(this -> sz_r == 0 || this -> sz_c == 0){
            nb -> sz_r = 0; nb -> sz_c = 0;
            nb -> nxtr = nb -> nxtc = nb -> prer = nb -> prec = nb;
            return;
        }
        nb -> nxtr = nb -> nxtc = nb -> prer = nb -> prec = nb;
        nb -> ch = this -> ch;
        nb -> fa = this -> fa;
        nb -> ty = this -> ty;
        nb -> fl = this -> fl;
        nb -> sz_r = this -> sz_r;
        nb -> sz_c = this -> sz_c;
        nb -> minv = this -> minv;
        nb -> tagv = this -> tagv;
        nb -> u = this -> u;
        nb -> v = this -> v;
        nb -> pushup();
    }
    void pushdown(){
        if(this -> fl == st_sz.size() - 1) return;
        if(this -> tagv){
            this -> minv += this -> tagv;
            for(blk *r = this -> ch; 1; r = r->nxtr){
                for(blk *c = r; 1; c = c->nxtc){
                    c->tagv += this -> tagv;
                    if(c -> nxtc == r){
                        break;
                    }
                }
                if(r -> nxtr == this -> ch){
                    break;
                }
            }
            this -> tagv = 0;
        }
    }
    void pushup(){
        if(this -> fl == st_sz.size() - 1) return;
        this -> minv = inf;
        this -> sz_r = 0;
        int cnt1 = 0;
        for(blk *pr = this -> ch; 1; pr = pr -> nxtr){
            this -> sz_c = 0;
            cnt1 ++;
            //if(tttt) cout << cnt1 << endl;
            for(blk *pc = pr; 1; pc = pc -> nxtc){
                //if(tttt)cout << "pushup " << pc -> sz_r << " " << pc -> sz_c << " " << pc -> minv << " " << pc -> tagv << " " << pc -> u << " " << pc -> v << endl;
                //if(tttt)pc -> print();
                this -> minv = min(this -> minv, pc->minv + pc->tagv);
                if(this -> minv == pc -> minv + pc -> tagv){
                    this -> u = pc -> u;
                    this -> v = pc -> v;
                }
                pc -> fa = this;
                this -> sz_c += pc -> sz_c;
                if(pc -> nxtc == pr) break;
            }
            this -> sz_r += pr -> sz_r;
            if(pr -> nxtr == this -> ch) break;
        }
    }

    void print(){
        int a[100][100][2];
        int b[100][100];
        queue<pair<blk*,pair<int,int>>> q;
        q.push({this, {0, 0}});
        int t1 = st_sz.size() - 1;
        cout << "sz_r" << this -> sz_r << " sz_c " << this -> sz_c << " fl " << this -> fl << " minv " << this -> minv << " tagv " << this -> tagv << " u " << this -> u << " v " << this -> v << endl;
        if(sz_r == 0 || sz_c == 0) return;
        while(!q.empty()){
            blk *o = q.front().first;
            int st_r = q.front().second.first;
            int st_c = q.front().second.second;
            q.pop();
            //cout << o -> sz_r << " " << o -> sz_c << " " << o -> fl << " " << o -> minv << " " << o -> tagv << " " << o -> u << " " << o -> v << endl;
            if(o -> fl == t1){
                a[st_r][st_c][0] = o -> u;
                a[st_r][st_c][1] = o -> v;
                b[st_r][st_c] = o -> minv + o -> tagv;
                if(b[st_r][st_c] > 2000000000) b[st_r][st_c] = -1;
            }
            else {
                int cur_r = st_r;
                for(blk *r = o -> ch; 1; r = r -> nxtr){
                    int cur_c = st_c;
                    for(blk *c = r; 1; c = c -> nxtc){
                        q.push({c, {cur_r, cur_c}});
                        if(c -> nxtc == r){
                            break;
                        }
                        cur_c += c -> sz_c;
                    }
                    if(r -> nxtr == o -> ch){
                        break;
                    }
                    cur_r += r -> sz_r;
                }
                o -> pushdown();
            }
        }
        for(int i = 0; i < this -> sz_r; i ++){
            for(int j = 0; j < this -> sz_c; j ++){
                cout << "(" << a[i][j][0] << "," << a[i][j][1] << ") :" << b[i][j] << " ";
            }
            cout << endl;
        }
        puts("\n\n");
    }
    int query(){
        int res = this -> minv + this -> tagv;
        blk *p = this;
        while(p -> fl > 0){
            p = p -> fa;
            res += p -> tagv;
            //cout << p -> fl << " " << p -> tagv << endl;
        }
        return res;
    }
    blk* query_f(){
        blk *p = this;
        while(p -> fl > 0){
            p = p -> fa;
        }
        return p;
    }
    void add(int st_r, int st_c, int ed_r, int ed_c, int h){
        // ty = 0 加四角
        // ty = 1 加中间
        // 增加区间包含 st 和 ed 的值
        //cout << st_r << " " << st_c << " " << ed_r << " " << ed_c << " " << h << " " << this -> sz_r << " " << this -> sz_c <<endl;
        if(st_r == 1 && st_c == 1 && ed_r == this -> sz_r && ed_c == this -> sz_c){
            //cout << this -> sz_r << " " << this -> sz_c << " " << h <<endl;
            this -> tagv += h;
            return;
        }
        //cout << 3333333 << endl;
        this -> pushdown();
        int cur_r = 0;
        //cout << 1111111 << endl;
        for(blk *pr = this -> ch; cur_r < this -> sz_r; cur_r += pr -> sz_r, pr = pr -> nxtr){
            //cout << 2222222 << endl;
            int cur_c = 0;
            for(blk *pc = pr; cur_c < this -> sz_c; cur_c += pc -> sz_c, pc = pc -> nxtc){
                //cout << cur_r << " " << cur_c << " " << pc -> sz_r << " " << pc -> sz_c << " " << is_inter(cur_r + 1, cur_r + pc -> sz_r, st_r, ed_r) << " " << is_inter(cur_c + 1, cur_c + pc -> sz_c, st_c, ed_c) << endl;
                if(is_inter(cur_r + 1, cur_r + pc -> sz_r, st_r, ed_r) && is_inter(cur_c + 1, cur_c + pc -> sz_c, st_c, ed_c)){
                    pc -> add(max(1LL, st_r - cur_r), max(1LL, st_c - cur_c), min<int>(pc -> sz_r, ed_r - cur_r), min<int>(pc -> sz_c, ed_c - cur_c), h);
                }
            }
        }
        this -> pushup();
    }

    void add(int u, int v, int h){
        ett *tmp = h1;
        int cnt11 = 0, cnt12 = 0, cnt21 = 0, cnt22 = 0;bool f = 0, ty;
        for(;1 ;tmp = tmp -> nxt){
            if(tmp -> u == tmp -> v){
                if(!is[tmp -> u])cnt12 ++;
                else cnt22++;
            }
            if((tmp -> u == u && tmp -> v == v) || (tmp -> u == v && tmp -> v == u)){
                if(!f){
                    cnt11 = cnt12;
                    cnt21 = cnt22;
                    if(tmp -> u == u) ty = 1;
                    else ty = 0;
                    f = 1;
                }
                else{
                    break;
                }
            }
        }
        if(is[u] ^ ty) h *= -1;
        //cout << "add " << u << " " << v << " " << cnt1 + 1 << " " << cnt2 << " " << h << endl;
        //cout << 11111 << " " << cnt1 <<" " << cnt2 << endl;
        if(cnt11) this -> add(1, cnt21 + 1, cnt11, cnt22, h);
        //cout << 2 << endl;
        if(cnt12 != this -> sz_r) this -> add(cnt12 + 1, cnt21 + 1, this -> sz_r, cnt22, h);
        //cout << 3 << endl;
        if(cnt21) this -> add(cnt11 + 1, 1, cnt12, cnt21, -h);
        //cout << 4 << endl;
        if(cnt22 != this -> sz_c) this -> add(cnt11 + 1, cnt22 + 1, cnt12, this-> sz_c, -h);
        //cout << 5 << endl;
    }

    int query_min(){
        return this -> minv + this -> tagv;
    }
    void merge_r(){
        //if(this -> sz_r == 1) return;
        this -> pushdown();
        this -> nxtr -> pushdown();
        blk *p1 = this -> ch -> prer, *p2 = this -> nxtr -> ch;
        blk *p3 = p1, *p4 = p2;//p1是第一块的末尾，p2是第二块的开头
        for(; 1; p3 = p3 -> nxtc, p4 = p4 -> nxtc){
            p3 -> nxtr -> prer = p4 -> prer;
            p4 -> prer -> nxtr = p3 -> nxtr;
            p3 -> nxtr = p4;
            p4 -> prer = p3;
            if(p3 -> nxtc == p1){
                break;
            }
        }
        this -> pushup();
        //this -> print();
        //puts("");
        //cout << p1 -> sz_r << " " << p2 -> sz_r << " " << st_sz[this -> fl] << endl;
        if(p1 -> sz_r + p2 -> sz_r <= st_sz[p1 -> fl]){
            p3 = p1;
            for(; 1; p3 = p3 -> nxtc){
                p4 = p3 -> nxtr;
                p3 -> merge_r();
                p3 -> nxtr -> nxtr -> prer = p3;
                p3 -> nxtr = p3 -> nxtr -> nxtr;
                delete p4;
                if(p3 -> nxtc== p1){
                    break;
                }
            }
        }
        this -> pushup();
    }
    void merge_c(){
        this -> pushdown();
        this -> nxtc -> pushdown();
        //if(ttt)this -> print();
        //if(ttt)puts("");
        //if(ttt)this -> nxtc -> print();
        //if(ttt)puts("");
        blk *p1 = this -> ch -> prec, *p2 = this -> nxtc -> ch;
        blk *p3 = p1, *p4 = p2;//p1是第一块的末尾，p2是第二块的开头
        for(; 1; p3 = p3 -> nxtr, p4 = p4 -> nxtr){
            p3 -> nxtc -> prec = p4 -> prec;
            p4 -> prec -> nxtc = p3 -> nxtc;
            p3 -> nxtc = p4;
            p4 -> prec = p3;
            if(p3 -> nxtr == p1){
                break;
            }
        }
        //if(ttt)cout<< "  merge_c "<< " " << this -> sz_c << " " << this -> sz_r << " " << this -> tagv << " " << this -> minv <<endl;
        this -> pushup();
        //if(ttt)this -> print();
        //puts("");
        //cout << p1 -> sz_r << " " << p2 -> sz_r << " " << st_sz[this -> fl] << endl;
        if(p1 -> sz_c + p2 -> sz_c <= st_sz[p1 -> fl]){
            p3 = p1;
            for(; 1; p3 = p3 -> nxtr){
                p3 -> merge_c();
                p4 = p3 -> nxtc;
                p3 -> nxtc -> nxtc -> prec = p3;
                p3 -> nxtc = p3 -> nxtc -> nxtc;
                delete p4;
                if(p3 -> nxtr== p1){
                    break;
                }
            }
        }
        this -> pushup();
        //if(ttt)cout<< "  merge_c "<< " " << this -> sz_c << endl;
        //if(ttt)this -> print();

    }
    blk* split_r(int pos){//将当前块从pos位置后面拆分成两个块
        if(this -> sz_r == 0){
            blk *nb = new blk();
            nb -> sz_r = nb -> sz_c = 0;
            return nb;
        }
        if(pos == this -> sz_r){
            blk *nb = new blk();
            nb -> sz_r = nb -> sz_c = 0;
            return nb;
        }
        if(pos == 0){
            blk *nb = new blk();
            this -> copy(nb);
            nb -> nxtc = nb -> nxtr = nb -> prer = nb -> prec = nb;
            this -> sz_r = this -> sz_c = 0;
            return nb;
        }
        //if(ttt)cout << "split_r " << pos << " " << this -> sz_r << endl;
        //if(ttt)this -> print();
        if(this -> sz_r == 1) return this;
        blk *p1 = this -> ch;
        int i = 0;
        for(; i + p1 -> sz_r <= pos; i += p1 -> sz_r, p1 = p1 -> nxtr);
        //cout << i << endl;
        this -> pushdown();
        blk *newb = new blk();
        if(i != pos){
            blk *p2 = p1 , *p3 = this -> ch, *lstnp, *p4;
            bool f1 = 0, f2 = 0;
            for(;1 ; p2 = p2 -> nxtc, p3 = p3 -> nxtc){
                p4 = p2 -> split_r(pos - i);
                if(p2 == p1){
                    newb -> ch = p4;
                    p4 -> nxtc = p4 -> prec = p4;
                }
                else {
                    lstnp -> nxtc = p4;
                    p4 -> prec = lstnp;
                }
                //if(f1 && p2 -> sz_r + p2 -> prer -> sz_r <= st_sz[p1 -> fl]){
                //    p2 -> prer -> merge_r();
                //}
                //if(f2 && p4 -> sz_r + p4 -> nxtr -> sz_r <= st_sz[p4 -> fl]){
                //    p4 -> merge_r();
                //}
                lstnp = p4;
                if(p2 -> nxtc == p1) break;
            }
            lstnp -> nxtc = newb -> ch;
            newb -> ch -> prec = lstnp;
            p4 = p1 -> nxtr;
            if(p1 != this -> ch && p1 -> sz_r + p1 -> prer -> sz_r <= st_sz[p1 -> fl]){
                f1 = 1;
                p1 = p1 -> prer;
            }
            if(p4 -> nxtr != this -> ch && p4 -> sz_r + p4 -> nxtr -> sz_r <= st_sz[p4 -> fl]){
                f2 = 1;
            }
            p2 = p1;
            p3 = p4;
            blk *lstp2, *lstp3;
            for(; 1; p2 = p2 -> nxtc, p3 = p3 -> nxtc){
                if(f1){
                    blk *tmp = p2 -> nxtr;
                    p2 -> merge_r();
                    if(p2 != p1){
                        p2 -> prec = lstp2;
                        lstp2 -> nxtc = p2;
                    }
                    p2 -> nxtr -> nxtr -> prer = p2;
                    p2 -> nxtr = p2 -> nxtr -> nxtr;
                    lstp2 = p2;
                    delete tmp;
                }
                if(f2){
                    //p3 -> print();
                    //p3 -> nxtr -> print();
                    blk *tmp = p3 -> nxtr;
                    p3 -> merge_r();
                    //p3 -> print();
                    if(p3 != p4){
                        p3 -> prec = lstp3;
                        lstp3 -> nxtc = p3;
                    }
                    p3 -> nxtr -> nxtr -> prer = p3;
                    p3 -> nxtr = p3 -> nxtr -> nxtr;
                    lstp3 = p3;
                    delete tmp;
                }
                if(p2 -> nxtc == p1) break;
            }
            if(f1){
                p1 -> prec = lstp2;
                lstp2 -> nxtc = p1;
            }
            if(f2){
                p4 -> prec = lstp3;
                lstp3 -> nxtc = p4;
            }
        }
        else{
            p1 = p1 -> prer;
            newb -> ch = p1 -> nxtr;
            //cout << p1 -> u << " " << p1 -> v << " " << newb -> ch -> u << " " << newb -> ch -> v << endl;
        }
        blk *p2 = newb -> ch, *pch = this -> ch, *plst = this -> ch -> prer;
        //this -> print();
        //puts("");
        //p1 -> print();
        //puts("");
        //this -> ch -> nxtr -> print();
        //puts("");
        for(;1; p1 = p1 -> nxtc, p2 = p2 -> nxtc, pch = pch -> nxtc, plst = plst -> nxtc){
            //cout << 111111 <<endl;
            p1 -> nxtr = pch;
            pch -> prer = p1;
            p2 -> prer = plst;
            plst -> nxtr = p2;
            if(p2 -> nxtc == newb -> ch) break;
        }
        //cout << 111111 <<endl;
        newb -> fa = this -> fa;
        newb -> ty = this -> ty;
        newb -> nxtr = this -> nxtr;
        newb -> prer = this;
        this -> nxtr -> prer = newb;
        this -> nxtr = newb;
        newb -> fl = this -> fl;
        //cout << 222222 <<endl;
        //if(ttt)cout << pos << " " << this -> sz_r << " " <<this -> ch -> u << " " << this -> ch -> v << " " << newb -> ch -> u << " " << newb -> ch -> v << endl;
        //if(ttt && this -> ch -> u == 7 && this -> ch -> v == 11){
        //    tttt = 1;
        //}
        this -> pushup();
        //if(ttt)cout << 111 << endl;
        //if(ttt)this -> print();
        //puts("");
        //cout << 333333 <<endl;
        newb -> pushup();
        //if(ttt)newb -> print();
        //puts("");
        //cout << 444444 <<endl;
        return newb;
    }
    blk* split_c(int pos){//将当前块从pos位置后面拆分成两个块
        if(this -> sz_c == 0){
            blk *nb = new blk();
            nb -> sz_c = nb -> sz_r = 0;
            return nb;
        }
        if(pos == this -> sz_c){
            blk *nb = new blk();
            nb -> sz_c = nb -> sz_r = 0;
            return nb;
        }
        if(pos == 0){
            blk *nb = new blk();
            this -> copy(nb);
            nb -> nxtc = nb -> nxtr = nb -> prer = nb -> prec = nb;
            this -> sz_c = this -> sz_r = 0;
            return nb;
        }
        //if(ttt)cout << "split_c " << pos << " " << this -> sz_c << endl;
        //if(ttt)this -> print();
        //if(ttt)puts("");
        if(this -> sz_c == 1) return this;
        blk *p1 = this -> ch;
        int i = 0;
        for(; i + p1 -> sz_c <= pos; i += p1 -> sz_c, p1 = p1 -> nxtc);
        //cout << i << endl;
        this -> pushdown();
        blk *newb = new blk();
        if(i != pos){
            blk *p2 = p1 , *p3 = this -> ch, *lstnp, *p4;
            bool f1 = 0, f2 = 0;
            for(;1 ; p2 = p2 -> nxtr, p3 = p3 -> nxtr){
                p4 = p2 -> split_c(pos - i);
                if(p2 == p1){
                    newb -> ch = p4;
                    p4 -> nxtr = p4 -> prer = p4;
                }
                else {
                    lstnp -> nxtr = p4;
                    p4 -> prer = lstnp;
                }
                //if(f1 && p2 -> sz_r + p2 -> prer -> sz_r <= st_sz[p1 -> fl]){
                //    p2 -> prer -> merge_r();
                //}
                //if(f2 && p4 -> sz_r + p4 -> nxtr -> sz_r <= st_sz[p4 -> fl]){
                //    p4 -> merge_r();
                //}
                lstnp = p4;
                if(p2 -> nxtr == p1) break;
            }
            lstnp -> nxtr = newb -> ch;
            newb -> ch -> prer = lstnp;
            p4 = p1 -> nxtc;
            if(p1 != this -> ch && p1 -> sz_c + p1 -> prer -> sz_c <= st_sz[p1 -> fl]){
                f1 = 1;
                p1 = p1 -> prec;
            }
            if(p4 -> nxtc != this -> ch && p4 -> sz_c + p4 -> nxtc -> sz_c <= st_sz[p4 -> fl]){
                f2 = 1;
            }
            p2 = p1;
            p3 = p4;
            blk *lstp2, *lstp3;
            //cout << "split_c " << pos << " " << this -> sz_c << endl;
            //if(f1) puts("1");
            //if(f2) puts("2");
            for(; 1; p2 = p2 -> nxtr, p3 = p3 -> nxtr){
                //cout << 11 <<endl;
                if(f1){
                    blk *tmp = p2 -> nxtc;
                    p2 -> merge_c();
                    if(p2 != p1){
                        p2 -> prer = lstp2;
                        lstp2 -> nxtr = p2;
                    }
                    p2 -> nxtc -> nxtc -> prec = p2;
                    p2 -> nxtc = p2 -> nxtc -> nxtc;
                    lstp2 = p2;
                    delete tmp;
                }
                if(f2){
                    blk *tmp = p3 -> nxtc;
                    p3 -> merge_c();
                    if(p3 != p4){
                        p3 -> prer = lstp3;
                        lstp3 -> nxtr = p3;
                    }
                    p3 -> nxtc -> nxtc -> prec = p3;
                    p3 -> nxtc = p3 -> nxtc -> nxtc;
                    lstp3 = p3;
                    delete tmp;
                }
                if(p2 -> nxtr == p1) break;
            }
            if(f1){
                p1 -> prer = lstp2;
                lstp2 -> nxtr = p1;
            }
            if(f2){
                p4 -> prer = lstp3;
                lstp3 -> nxtr = p4;
            }
        }
        else{
            p1 = p1 -> prec;
            newb -> ch = p1 -> nxtc;
        }
        //if(ttt)cout << "split_c " << pos << " " << this -> sz_c << endl;
        blk *p2 = newb -> ch, *pch = this -> ch, *plst = this -> ch -> prec;
        //this -> print();
        //puts("");
        //p1 -> print();
        //puts("");
        //this -> ch -> nxtr -> print();
        //puts("");
        for(;1; p1 = p1 -> nxtr, p2 = p2 -> nxtr, pch = pch -> nxtr, plst = plst -> nxtr){
            //cout << 111111 <<endl;
            p1 -> nxtc = pch;
            pch -> prec = p1;
            p2 -> prec = plst;
            plst -> nxtc = p2;
            if(p2 -> nxtr == newb -> ch) break;
        }
        //cout << "split_c " << pos << " " << this -> sz_c << endl;
        //cout << 111111 <<endl;
        newb -> fa = this -> fa;
        //cout << 1 <<endl;
        newb -> ty = this -> ty;
        //cout << 2 <<endl;
        newb -> nxtc = this -> nxtc;
        //cout << 3 <<endl;
        newb -> prec = this;
        //cout << 4 <<endl;
        //if(this -> nxtc) cout << "not null" << endl;
        this -> nxtc -> prec = newb;
        //cout << 5 <<endl;
        this -> nxtc = newb;
        //cout << 6 <<endl;
        newb -> fl = this -> fl;
        //cout << "split_c " << pos << " " << this -> sz_c << endl;
        //cout << 222222 <<endl;
        this -> pushup();
        //if(ttt)this -> print();
        //puts("");
        //cout << 333333 <<endl;
        newb -> pushup();
        //if(ttt)newb -> print();
        //puts("");
        //cout << 444444 <<endl;
        return newb;
    }
    void update(int val){//将当前块的所有值加上val
        this -> tagv += val;
    }
    void modify_r(int pos, int nu, const point& npos){//将当前块的pos位置的值修改为val
        //cout << "modify_r " << pos << " " << nu << " " << npos.x[0] << " " << npos.x[1] << " " << this->sz_r << " " << this->sz_c << endl;
        if(this -> sz_r == 1 && this -> sz_c == 1){
            //if(ttt)cout << "modify_r " << pos << " " << nu << " " << this -> u << " " << this -> v << " " << npos.x[0] << " " << npos.x[1] << " " << this->sz_r << " " << this->sz_c << " " << this -> fl <<endl;
            if(this -> u == nu){
                if(this -> u == this -> v) return;
                this -> tagv -= dist(pot[this -> u],pot[this -> v]);
                this -> tagv += dist(npos, pot[this -> v]);
                //cout << dist(pot[this -> u],pot[this -> v]) << " " << dist(npos, pot[this -> v]) << endl;
            }
            else{
                this -> tagv -= dist(pot[this -> v],pot[this -> u]);
                this -> tagv += dist(npos, pot[this -> u]);
                //cout << dist(pot[this -> v],pot[this -> u]) << " " << dist(npos, pot[this -> u]) << endl;
            }
            return;
        }
        this -> pushdown();
        blk *p = this -> ch;
        int i = 0;
        for(; i + p -> sz_r < pos; i += p -> sz_r, p = p -> nxtr);
        for(blk *p1 = p-> nxtc; 1; p1 = p1 -> nxtc){
            p1 -> modify_r(pos - i, nu, npos);
            if(p1 == p){
                break;
            }
        }
        this -> pushup();
    }
    void modify_c(int pos, int nu, const point& npos){
        //cout << "modify_c " << pos << " " << nu << " " << npos.x[0] << " " << npos.x[1] << " " << this->sz_r << " " << this->sz_c << endl;
        if(this -> sz_r == 1 && this -> sz_c == 1){
            if(this -> u == nu){
                if(this -> u == this -> v) return;
                this -> tagv -= dist(pot[this -> u],pot[this -> v]);
                this -> tagv += dist(npos, pot[this -> v]);
                //cout << dist(pot[this -> u],pot[this -> v]) << " " << dist(npos, pot[this -> v]) << endl;
            }
            else{
                this -> tagv -= dist(pot[this -> v],pot[this -> u]);
                this -> tagv += dist(npos, pot[this -> u]);
                //cout << dist(pot[this -> v],pot[this -> u]) << " " << dist(npos, pot[this -> u]) << endl;
            }
            return;
        }
        this -> pushdown();
        blk *p = this -> ch;
        int i = 0;
        for(; i + p -> sz_c < pos; i += p -> sz_c, p = p -> nxtc);
        for(blk *p1 = p-> nxtr; 1; p1 = p1 -> nxtr){
            p1 -> modify_c(pos - i, nu, npos);
            if(p1 == p){
                break;
            }
        }
        this -> pushup();
    }
}*blk1, *blk2, *blk3, *blk4, *nul;

static_assert(maxn <= UINT16_MAX);
#ifndef BMD_SYSTEM_ALLOCATOR
static BlockPool<blk> blocks;
void* blk::operator new(size_t bytes) {
    if (bytes != sizeof(blk)) throw bad_alloc();
    return blocks.acquire();
}
void blk::operator delete(void* p) noexcept { blocks.release(p); }
#endif

vector<blk*> nd[maxn];
vector<long long> initial_cost;
int initial_columns = 0, initial_rows = 0;

void build(blk *o,int st_r, int st_c){
    //构建块
    //cout << o -> sz_r << " " << o -> sz_c << " " << o -> minv << " " << o -> fl << endl;
    if(o -> fl == st_sz.size() - 1){
        o -> u = st_ettu[st_r];
        o -> v = st_ettv[st_c];
        nd[o -> u][o -> v] = o;
        o -> minv = initial_cost[size_t(o->u)*initial_columns + o->v-initial_rows] - h[o->u] + h[o->v];
        o -> tagv = 0;
        return;
    }
    int cur_r = st_r, cur_c = st_c;
    const int tr = o -> sz_r / st_sz[o -> fl + 1] + (o -> sz_r % st_sz[o -> fl + 1] != 0 ? 1 : 0);
    const int tc = o -> sz_c / st_sz[o -> fl + 1] + (o -> sz_c % st_sz[o -> fl + 1] != 0 ? 1 : 0);
    blk *ch[tr][tc];
    //cout << o -> sz_r << " " << o -> sz_c << " " << o -> minv << " " << o -> fl << " " << tr << " " << tc << " " << st_sz[o -> fl + 1] <<endl;
    for(int i = 0; i < tr; i ++){
        for(int j = 0; j < tc; j ++){
            ch[i][j] = new blk();
            ch[i][j] -> fa = o;
            ch[i][j] -> ty = o -> ty ^ 1;
            ch[i][j] -> fl = o -> fl + 1;
            ch[i][j] -> sz_r = min(st_sz[o -> fl + 1], o -> sz_r - i * st_sz[o -> fl + 1]);
            ch[i][j] -> sz_c = min(st_sz[o -> fl + 1], o -> sz_c - j * st_sz[o -> fl + 1]);
            build(ch[i][j], st_r + i * st_sz[o -> fl + 1], st_c + j * st_sz[o -> fl + 1]);
        }
    }
    for(int i = 0; i < tr; i ++){
        for(int j = 0; j < tc; j ++){
            ch[i][j] -> nxtc = ch[i][(j + 1) == tc ? 0 : (j + 1)];
            ch[i][(j + 1) == tc ? 0 : (j + 1)] -> prec = ch[i][j];
            ch[i][j] -> nxtr = ch[(i + 1) == tr ? 0 : (i + 1)][j];
            ch[(i + 1) == tr ? 0 : (i + 1)][j] -> prer = ch[i][j];
        }
    }
    o -> ch = ch[0][0];
    //cout << o -> sz_r << " " << o -> sz_c << " " << o -> fl << endl;
    o -> pushup();
}

void merge_r(blk *a, blk *b){//将块a和块b合并
    //cout << "merge_r " << a -> sz_r << " " << a -> sz_c << " " << b -> sz_r << " " << b -> sz_c << endl;
    if(!b -> sz_r){
        a -> nxtr = a -> prer = a;
        a -> nxtc = a -> prec = a;
        delete b;
        return;
    }
    if(!a -> sz_r){
        b -> copy(a);
        a -> nxtr = a -> prer = a;
        a -> nxtc = a -> prec = a;
        delete b;
        return;
    }
    a -> nxtr = b;
    b -> prer = a;
    a -> prer = b;
    b -> nxtr = a;
    a -> merge_r();
    a -> nxtr = a -> prer = a;
    a -> nxtc = a -> prec = a;
    delete b;
}

void merge_c(blk *a, blk *b){
    //cout << "merge_c " << a -> sz_r << " " << a -> sz_c << " " << b -> sz_r << " " << b -> sz_c << endl;
    if(!b -> sz_c){
        a -> nxtr = a -> prer = a;
        a -> nxtc = a -> prec = a;
        delete b;
        return;
    }
    if(!a -> sz_c){
        b -> copy(a);
        a -> nxtr = a -> prer = a;
        a -> nxtc = a -> prec = a;
        delete b;
        return;
    }
    a -> nxtc = b;
    b -> prec = a;
    a -> prec = b;
    b -> nxtc = a;
    a -> merge_c();
    a -> nxtr = a -> prer = a;
    a -> nxtc = a -> prec = a;
    delete b;
}

bool cut(int u, int v){//将树上 u, v 节点切割
    //初始情况下，h1 为 blk 头节点
    ett *p = h1, *p1, *p2;
    int cnt11 = 0, cnt12 = 0, cnt21 = 0, cnt22 = 0;
    bool f = 0, tr = 0;
    for(; p; p = p -> nxt){
        if(p -> u == u && p -> v == v or p -> u == v && p -> v == u){
            if(!f){
                if(p -> u == u) tr = 0;
                else tr = 1;
                f = 1;
                p1 = p;
                cnt11 = cnt12;
                cnt21 = cnt22;
            }
            else {
                p2 = p;
                break;
            }
        }
        if(p -> u == p -> v){
            if(!is[p -> u])cnt12 ++;
            else cnt22 ++;
        }
    }
    //if(ttt) printf("%d %d %d %d\n", cnt11, cnt12, cnt21, cnt22);
    p1 -> pre -> nxt = p2 -> nxt;
    p2 -> nxt -> pre = p1 -> pre;
    p2 -> pre -> nxt = p1 -> nxt;
    p1 -> nxt -> pre = p2 -> pre;
    h2 = p1 -> nxt;//h2 为第二棵树的 ett 头节点
    blk *tmp;
    tmp = blk1 -> split_r(cnt12);
    blk2 = blk1 -> split_r(cnt11);
    blk2 -> nxtr = blk2 -> prer = blk2;
    blk2 -> nxtc = blk2 -> prec = blk2;
    merge_r(blk1, tmp);
    if(fffff) cout << "cut r " << blk1 -> sz_r << " " << blk1 -> sz_c << " " << blk2 -> sz_r << " " << blk2 -> sz_c << endl;
    if(fffff) cout << blk1 -> minv << " " << blk1 -> tagv << " " << blk2 -> minv << " " << blk2 -> tagv << endl;
    if(fffff) cout << blk1 -> u << " " << blk1 -> v << " " << blk2 -> u << " " << blk2 -> v << endl;
    if(blk1 -> sz_r){
        tmp = blk1 -> split_c(cnt22);
        blk3 = blk1 -> split_c(cnt21);
        blk3 -> nxtr = blk3 -> prer = blk3;
        blk3 -> nxtc = blk3 -> prec = blk3;
        merge_c(blk1, tmp);
    }
    else{
        blk3 = new blk();
        blk3 -> sz_r = blk3 -> sz_c = 0;
        blk3 -> nxtr = blk3 -> prer = blk3;
        blk3 -> nxtc = blk3 -> prec = blk3;
    }
    if(blk2 -> sz_r){
        tmp = blk2 -> split_c(cnt22);
        blk4 = blk2 -> split_c(cnt21);
        blk4 -> nxtr = blk4 -> prer = blk4;
        blk4 -> nxtc = blk4 -> prec = blk4;
        merge_c(blk2, tmp);
    }
    else{
        blk4 = new blk();
        blk4 -> sz_r = blk4 -> sz_c = 0;
        blk4 -> nxtr = blk4 -> prer = blk4;
        blk4 -> nxtc = blk4 -> prec = blk4;
    }
    if(fffff) cout << "cut c " << blk1 -> sz_r << " " << blk1 -> sz_c << " " << blk2 -> sz_r << " " << blk2 -> sz_c << endl;
    if(fffff) cout << blk1 -> minv << " " << blk1 -> tagv << " " << blk2 -> minv << " " << blk2 -> tagv << endl;
    if(fffff) cout << blk1 -> u << " " << blk1 -> v << " " << blk2 -> u << " " << blk2 -> v << endl;
    if(fffff) cout << "cut c " << blk3 -> sz_r << " " << blk3 -> sz_c << " " << blk4 -> sz_r << " " << blk4 -> sz_c << endl;
    if(fffff) cout << blk3 -> minv << " " << blk3 -> tagv << " " << blk4 -> minv << " " << blk4 -> tagv << endl;
    if(fffff) cout << blk3 -> u << " " << blk3 -> v << " " << blk4 -> u << " " << blk4 -> v << endl;
    return tr;
}

void link(int u, int v){//将树上 u, v 节点连接
    ett *p1 = h1, *p2 = h2;
    int cnt11 = 0, cnt12 = 0, cnt21 = 0, cnt22 = 0;
    for(; p1 -> nxt; p1 = p1 -> nxt){
        if(p1 -> u == p1 -> v){
            if(!is[p1 -> u]) cnt11 ++;
            else cnt21 ++;
            if(p1 -> u == u){
                break;
            }
            if(p1 -> u == v){
                u ^= v ^= u ^= v;
                break;
            }
        }
    }
    for(; p2 -> nxt; p2 = p2 -> nxt){
        if(p2 -> u == p2 -> v){
            if(!is[p2 -> u]) cnt12 ++;
            else cnt22 ++;
            if(p2 -> u == v){
                break;
            }
        }
    }
    //if(ttt) printf("%d %d %d %d\n", cnt11, cnt12, cnt21, cnt22);
    ett *newe1 = new ett(), *newe2 = new ett();
    newe1 -> u = u, newe1 -> v = v;
    newe2 -> u = v, newe2 -> v = u;
    p1 -> nxt -> pre = newe2;
    newe2 -> nxt = p1 -> nxt;
    p1 -> nxt = newe1;
    newe1 -> pre = p1;
    p2 -> nxt -> pre = newe1;
    newe1 -> nxt = p2 -> nxt;
    p2 -> nxt = newe2;
    newe2 -> pre = p2;
    blk *blk11, *blk21, *blk31, *blk41;
    blk11 = blk1 -> split_r(cnt11);
    blk21 = blk2 -> split_r(cnt12);
    merge_r(blk2, blk11);
    merge_r(blk21, blk2);
    merge_r(blk1, blk21);
    blk31 = blk3 -> split_r(cnt11);
    blk41 = blk4 -> split_r(cnt12);
    merge_r(blk4, blk31);
    merge_r(blk41, blk4);
    merge_r(blk3, blk41);
    blk2 = blk1 -> split_c(cnt21);
    blk4 = blk3 -> split_c(cnt22);
    merge_c(blk3, blk2);
    merge_c(blk4, blk3);
    merge_c(blk1, blk4);
}

double tot_cost;
int fl[maxn];
int n, m, d;

void check(){
    for(int i = 0; i < n; i ++){
        for(int j = n; j < 2 * n; j ++){
            cout <<h[i] << " " << h[j] << " "  << h[i] -  h[j] << " " << dist(pot[i], pot[j]) << endl;
        }
    }
    puts("\n\n\n");
}

struct t{
    std::vector <std::unique_ptr <lct::node<int> > > lctvertex;
    std::unordered_map <lct::node<int>*, pair <int, int> > edges;
    void get_ans(){
        __int128 ans = 0;
        for (auto [le, d] : edges) {
		    auto [u, v] = d;
            int f = lct::get_flow(lctvertex[u].get(), lctvertex[v].get());
            int dis = dist(pot[u], pot[v]);
            if(f != 0) ans += (__int128)dis * f;
            //cout << u << " " << v << " " << f << " " << dis << endl;
        }
        cout << exact_ot::decimal(ans) << endl;
    }
    void send_flow(int u, int v, int k){
        //cout << "send_flow" << u << " " << v << " " << k << endl;
        if (k < 0){
            k = -k;
            u ^= v ^= u ^= v;
        }
        else if (k == 0){
            return;
        }
        while (1){
            auto [e, f] = lct::sendflow(this -> lctvertex[u].get(), this -> lctvertex[v].get(), k);
            //tot_cost += dist * f;
            k -= f;
            if(k == 0){
                return;
            }
            auto it = edges.find(e);
            pair<int, int> tmp = it -> second;
            int u1 = tmp.first, v1 = tmp.second;
            lct::cut(lctvertex[u1].get(),lctvertex[v1].get());
            num1 ++ ;
            if(fffff) cout << u << " " << v << " " << u1 << " " << v1 << " " << k << endl; 
            int minv;int u2, v2;
            bool flag = cut(u1, v1);
            if(fffff) cout << "cut" << " " << u1 << " " << v1 << " " << f << endl;
            blk *blk_my = nd[u1][v1] -> query_f();
            //blk2 -> print();
            //blk3 -> print();
            if(blk_my == blk2){
                minv = blk3 -> minv + blk3 -> tagv;
                //cout << blk3 -> minv << endl;
                u2 = blk3 -> u, v2 = blk3 -> v;
                h1 -> add(minv);
                blk3 -> tagv -= minv;
                blk2 -> tagv += minv;
            }
            else{
                minv = blk2 -> minv + blk2 -> tagv;
                //cout << blk2 -> minv << endl;
                h2 -> add(minv);
                u2 = blk2 -> u, v2 = blk2 -> v;
                blk2 -> tagv -= minv;
                blk3 -> tagv += minv;
            }
            if(fffff) cout << "minv " << minv << " " << blk2 -> minv << " " << blk2 -> tagv << " " << u2 << " " << v2 << endl;
            link(u2, v2);
            //blk1 -> print();
            edges.erase(it);
            edges.insert(make_pair(lct::link(lctvertex[u2].get(), lctvertex[v2].get(), 0LL),make_pair(u2, v2)));
            if(fffff) cout << "link" << " " << u2 << " " << v2 << " " << minv << endl;
            //this -> get_ans();
        }
    }
    void modify_point(int id, const point& newp){
        //cout << "modify_point " << id << endl;
        int cnt1 = 0, cnt2 = 0;
        ett *p = h1;
        for(; p; p = p -> nxt){
            if(p -> u == p -> v){
                if(!is[p -> u])cnt1 ++;
                else cnt2 ++;
            }
            if(p -> u == id && p -> v == id){
                break;
            }
        }
        if(!is[id]) blk1 -> modify_r(cnt1, id, newp);
        else blk1 -> modify_c(cnt2, id, newp);
        //blk1 -> print();
        for (auto [le, d] : edges) {
		    auto [u, v] = d;
            int old_val = nd[u][v] -> query();
		    if (old_val) {
                num1 ++;
                if(id == v) swap(u, v);
                blk1 -> add(u, v, old_val);
                // Apply the same cut offset to the explicit dual potentials.
                // The Euler-tour direction selects the side of the cut.
                h1->add(u, v, is[u] ? old_val : -old_val);
            }
        }

        //blk1 -> print();

        if (fffff) return;
        //cout << "Rebalance start" << endl;
        //cout << blk1 -> minv + blk1 -> tagv << endl;
        for(int mv = blk1 -> minv + blk1 -> tagv;mv < - eqs; mv = blk1 -> minv + blk1 -> tagv){
            num2 ++;
            if(ttt){
                if(num2 % 100 == 0) cout << mv << endl;
            }
            int u = blk1 -> u, v = blk1 -> v;
            auto [e, f] = lct::sendflow(lctvertex[blk1 -> v].get(), lctvertex[blk1 -> u].get(), inf);
            auto it = edges.find(e);
            auto [u1, v1] = it -> second;
            lct::cut(lctvertex[u1].get(),lctvertex[v1].get());
            bool flag = cut(u1, v1);
            blk *mv_blk = nd[u1][v1] -> query_f();
            if(mv_blk == blk2){
                h2 -> add(mv);
                blk2 -> tagv -= mv;
                blk3 -> tagv += mv;
            }
            else{
                h1 -> add(mv);
                blk3 -> tagv -= mv;
                blk2 -> tagv += mv;
            }
            link(u, v);
            edges.erase(it);
            edges.insert(make_pair(lct::link(lctvertex[u].get(), lctvertex[v].get(), f),make_pair(u, v)));
        }
    }
}t1;
// Input masses are preserved; no perturbation or repeated position updates.
void initialize_exact() {
    if(n<=0 || m<=0 || n>=maxn || m>=maxn || n+m>=maxn || d<=0 || d>32*32*3)
        throw invalid_argument("Invalid point counts or dimension");
    if(blk1) throw logic_error("Initialize only once per process");
    const auto begin = chrono::steady_clock::now();
    vector<long long> mass(n+m);
    __int128 supply=0,demand=0;
    for(int u=0;u<n+m;++u) {
        if(fl[u]<0) throw invalid_argument("Negative input mass");
        mass[u]=fl[u];
        if(u<n) supply+=fl[u]; else demand+=fl[u];
    }
    if(supply!=demand) throw invalid_argument("Supply and demand totals differ");
    initial_rows=n; initial_columns=m;
    initial_cost.resize(size_t(n)*m);
    build_costs(n,m,d,initial_cost);
    const auto costs_done=chrono::steady_clock::now();
    auto result=exact_ot::solve(n,m,mass,initial_cost);
    h=result.h;
    is.resize(n+m);
    t1.lctvertex.resize(n+m);
    for(int u=0;u<n+m;++u) {
        is[u]=u>=n;
        t1.lctvertex[u].reset(lct::add_node<int>());
        if(u<n) nd[u].resize(n+m);
    }
    vector<vector<int>> adjacency(n+m);
    for(auto e:result.tree) {
        adjacency[e.u].push_back(e.v);
        adjacency[e.v].push_back(e.u);
        t1.edges.emplace(lct::link(t1.lctvertex[e.u].get(),t1.lctvertex[e.v].get(),e.flow),
                         make_pair(e.u,e.v));
    }
    // Iterative DFS: one self-loop per vertex, two directed arcs per tree edge.
    ett* tail=nullptr;
    auto emit=[&](int u,int v) {
        auto p=new ett(); p->u=u; p->v=v; p->nxt=nullptr; p->pre=tail;
        if(tail) tail->nxt=p; else h1=p;
        tail=p;
        if(u==v) {
            if(u<n) st_ettu.push_back(u); else st_ettv.push_back(u);
        }
    };
    struct Frame { int u,parent; size_t next; };
    vector<Frame> stack{{0,-1,0}};
    emit(0,0);
    while(!stack.empty()) {
        auto &f=stack.back();
        if(f.next==adjacency[f.u].size()) {
            int u=f.u,parent=f.parent; stack.pop_back();
            if(parent>=0) emit(u,parent);
        } else {
            int u=f.u,v=adjacency[u][f.next++];
            if(v==f.parent) continue;
            emit(u,v); emit(v,v); stack.push_back({v,u,0});
        }
    }
    tail->nxt=h1; h1->pre=tail;
    st_sz.clear(); st_sz.push_back(max(n,m));
    bool flag=false;
    while(st_sz.back()>1) {
        int previous=st_sz.back();
        int size=flag ? (int)sqrt(previous) : (int)pow(previous,2.0/3.0);
        st_sz.push_back(max(1LL,min(previous-1,size)));
        flag=!flag;
    }
    blk1=new blk();
    blk1->sz_r=n; blk1->sz_c=m;
    blk1->nxtr=blk1->nxtc=blk1->prer=blk1->prec=blk1;
    build(blk1,0,0);
    if(blk1->query_min()<0) throw runtime_error("Imported BMD certificate failed");
    vector<long long>().swap(initial_cost);
    const auto finished=chrono::steady_clock::now();
    cerr << "init cost=" << chrono::duration<double>(costs_done-begin).count()
         << " simplex=" << result.solve_seconds
         << " basis_certificate=" << result.recovery_seconds
         << " import=" << chrono::duration<double>(finished-costs_done).count()
                              -result.solve_seconds-result.recovery_seconds
         << " total=" << chrono::duration<double>(finished-begin).count()
         << " objective=" << exact_ot::decimal(result.objective) << "\n";
}
void emd() {
    auto read_integer=[]() -> long long {
        string token;
        if(!(cin>>token)) throw invalid_argument("Missing integer input");
        long long value;
        auto parsed=from_chars(token.data(),token.data()+token.size(),value);
        if(parsed.ec!=errc() || parsed.ptr!=token.data()+token.size())
            throw invalid_argument("Expected an in-range integer token");
        return value;
    };
    n=read_integer(); m=read_integer(); d=read_integer();
    if(n<=0 || m<=0 || n>=maxn || m>=maxn || n+m>=maxn || d<=0 || d>32*32*3)
        throw invalid_argument("Invalid input dimensions");
    for(int u=0;u<n+m;++u) {
        pot[u].d=d;
        for(int j=0;j<d;++j)
            pot[u].x[j]=read_integer();
        fl[u]=read_integer();
    }
    initialize_exact();
}

double tm1[150005], tm2[150005], tm3[150005], tm4[150005];

int num_1[5][150005],num_2[3][150005];

signed main(signed argc, char** argv){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
    emd();
    if(argc>1 && string(argv[1])=="--init-only") return 0;
    cout << 1 << endl;
    for(int i = 1; i <= 100; i ++){
        int tp = 0;int pos;
        if(!(cin >> tp >> pos)) break;
        point p{};
        p.d = d;
        int tmp;
        for(int j = 0; j < d; j++){
            if(!(cin >> tmp)) throw invalid_argument("Missing update coordinate");
            p.x[j] =tmp;
        }
        if(tp == 0) pos += n;
        num1 = num2 = 0;
        clock_t end_time, start_time = clock();
        t1.modify_point(pos, p);
        end_time = clock();
        tm1[ i ] = (double)(end_time - start_time) / CLOCKS_PER_SEC;
        num_1[1][i] = num1;num_2[1][i] = num2;
        pot[pos] = p;
        cout << "modify_point" << i << "with time" <<  tm1[i] << " " << num1 << " " << num2 << endl;
    }
    
    for(int i = 1; i <= 300; i ++){
        int tp, u, v, k;
        num1 = 0;
        if(!(cin >> tp >> u >> v >> k)) break;
        clock_t end_time, start_time = clock();
        if(tp == 0) t1.send_flow(v, u, k);
        else t1.send_flow(u, v, k);
        end_time = clock();
        fl[u] -= k;
        fl[v] += k;
        tm2[ i ] = (double)(end_time - start_time) / CLOCKS_PER_SEC;
        num_1[2][i] = num1;
        cout << "send_flow" << i << "with time" <<  tm2[i] << " " << num1 << endl;
        t1.get_ans();
    }
    double sum1 = 0, sum2 = 0, sum3 = 0, sum4 = 0;
    double num11 = 0, num12 = 0, num13 = 0, num14 =0, num21 = 0, num22 = 0;
    for(int i = 1; i <= 100; i ++) sum1 += tm1[i], num11 += num_1[1][i], num21 += num_2[1][i];
    for(int i = 1; i <= 300; i ++) sum2 += tm2[i], num12 += num_1[2][i];
    cout << "Average time for modify_point: " << sum1 / 100 << " " << num11 / 100.0 << " " <<num21 / 100.0 <<endl;
    cout << "Average time for send_flow: " << sum2 / 300 << " " << num12*1.0 / 300.0 << endl;
    return 0;
    } catch(const exception& error) { cerr << "error: " << error.what() << "\n"; return 1; }
}
