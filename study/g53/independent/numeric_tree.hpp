#pragma once
#include <array>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

void insist(bool p) { if (!p) throw runtime_error("bad path census"); }

struct Tree {
    vector<vector<int>> links;
    vector<int> tip;
    vector<int> at;
    explicit Tree(int n, const string &raw) : at(n+1,-1) {
        vector<int> path;
        int roots=0;
        bool start=true;
        for (size_t j=0;j<raw.size();++j) {
            char c=raw[j];
            if (c=='(' || (c>='1' && c<='9')) {
                insist(start);
                int v=static_cast<int>(links.size());
                links.emplace_back();
                tip.push_back(0);
                if (path.empty()) { ++roots; insist(!v && c=='('); }
                else {
                    links[path.back()].push_back(v);
                    links[v].push_back(path.back());
                }
                if (c=='(') path.push_back(v);
                else {
                    int u=0;
                    do {
                        u=u*10+raw[j]-'0';
                        insist(u<=n);
                        ++j;
                    } while(j<raw.size() && raw[j]>='0' && raw[j]<='9');
                    insist(j<raw.size() && at[u]<0);
                    tip[v]=u; at[u]=v;
                    --j; start=false;
                }
            } else if (c==',') {
                insist(!path.empty() && !start);
                start=true;
            } else if (c==')') {
                insist(!path.empty() && !start);
                int v=path.back(); path.pop_back();
                insist(links[v].size()>=(v ? 3u : 2u));
            } else insist(c==';' && j+1==raw.size() && path.empty());
        }
        insist(!raw.empty() && raw.back()==';' && roots==1 && path.empty() && !start);
    }
};
