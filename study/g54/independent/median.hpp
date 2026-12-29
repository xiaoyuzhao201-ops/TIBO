#pragma once
// Shared tree parser and three-colour identity from study/g40/independent/ledger.cpp.
// Count all requested e at once.  Each cut carries only the three leaf counts.
// Contributions at triplet medians are scattered to intervals of the leaf order.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using Int = int64_t;
using Colors = array<Int,3>;
using Votes = array<Int,4>;
constexpr int MAXTIP = 30000;

void need(bool ok) {
    if (!ok) throw runtime_error("invalid tree, disjointness, or quartet totals");
}

struct Node {
    int parent, first, next, start, stop, tip;
};

struct Tree {
    vector<Node> nodes;
    vector<int> position;
    int tips = 0;

    explicit Tree(const string &text): position(MAXTIP,-1) {
        int top = -1;
        bool child = true;
        need(!text.empty() && text.back()==';');
        for (size_t i=0; i<text.size();) {
            char c = text[i++];
            if (c=='(' || (c>='0' && c<='9')) {
                need(child && (top>=0 || nodes.empty()));
                int new_id = int(nodes.size());
                int prev = top<0 ? -1 : nodes[top].first;
                nodes.push_back({top,-1,prev,tips,-1,0});
                if (top>=0) nodes[top].first = new_id;
                if (c=='(') {
                    top = new_id;
                    continue;
                }
                int id = c-'0';
                while (i<text.size() && text[i]>='0' && text[i]<='9') {
                    need(id<MAXTIP);
                    id = 10*id + text[i++]-'0';
                }
                need(id>0 && id<MAXTIP && position[id]<0);
                nodes.back().tip = id;
                position[id] = tips++;
                nodes.back().stop = tips;
                child = false;
            } else if (c==',') {
                need(!child && top>=0);
                child = true;
            } else if (c==')') {
                need(!child && top>=0);
                nodes[top].stop = tips;
                top = nodes[top].parent;
            } else {
                need(c==';' && !child && top==-1 && i==text.size());
            }
        }
    }
};

// Products inside one incident component, summed over the local fan.
// Index i stores the product of the two colors other than i.
Votes products(const Colors &v) {
    return {v[1]*v[2],v[0]*v[2],v[0]*v[1],v[0]*v[1]*v[2]};
}

void add(Votes &a,const Votes &b) {
    for (int k=0; k<4; ++k) a[k] += b[k];
}

Votes median(const Colors &total, const Colors &port, const Votes &sum) {
    Votes w{}, same = products(port);
    Colors other;
    for (int i=0; i<3; ++i) other[i] = total[i] - port[i];
    Votes all = products(other);
    // Resolved case i. Color i is in the component toward e.
    // The two remaining leaves must enter two DIFFERENT other components.
    for (int i=0; i<3; ++i)
        w[i] = port[i] * (all[i] - (sum[i] - same[i]));
    // Unresolved. All three colors on distinct components away from e.
    // Subtract three equal-port events and correct the triple intersection.
    w[3] = all[3] + 2*(sum[3] - same[3]);
    for (int i=0; i<3; ++i) w[3] -= other[i]*(sum[i] - same[i]);
    need(*min_element(w.begin(), w.end())>=0);
    return w;
}
