// G39. Send three-colour messages both ways on every edge, one question at a
// time. For each candidate tip e the answer is the message arriving at e.
// Keep simultaneous branches intact. Do not resolve a polytomy arbitrarily.
#include "tricolor.hpp"

using namespace tricolor;
using namespace std;

struct Query {
    bool inside;
    vector<int> colour;

    void read(int limit, const vector<int> &extra) {
        inside = number(0, 1);
        colour.assign(limit + 1, -1);
        for (int i = 0; i < 3; ++i) {
            int n = number(0, limit);
            for (int j = 0; j < n; ++j) {
                int tip = number(1, limit);
                check(colour[tip] == -1, "overlapping colour classes");
                colour[tip] = i;
            }
        }
        for (int tip : extra) check(colour[tip] == -1, "candidate used as anchor");
    }

    static void little(Int value, int width) {
        check(value >= 0, "negative cell");
        for (int i = 0; i < width; ++i, value >>= 8)
            cout.put(static_cast<char>(value & 255));
        check(value == 0, "cell overflow");
    }

    void apply(const RawTree &t, const vector<int> &extra, vector<Junction> &state) const {
        state.assign(t.parent.size(), Junction{});
        for (int k = int(t.parent.size()) - 1; k >= 0; --k) {
            int role = colour[t.tip[k]];
            if (role >= 0) ++state[k].n[role];
            if (k) state[t.parent[k]].include(state[k].close());
        }
        // Parent already contains all incident messages. Subtract just
        // this child's lower component to compute the reverse message.
        for (size_t k = 1; k < state.size(); ++k) {
            Junction rest = state[t.parent[k]];
            rest.include<-1>(state[k].close());
            state[k].include(rest.close());
        }
        I3 ref = state.empty() ? I3{} : state[0].n;
        for (int tip : extra) {
            int k = t.leaf[tip];
            Int seen = k >= 0;
            // O uses e,A,C,D. For I, C,L,R are the colours paired with e
            // to yield A,B,C respectively. Emit dimensions in L,R,e,C order.
            I4 dims = inside ? I4{ref[1],ref[2],seen,ref[0]}
                             : I4{seen,ref[0],ref[1],ref[2]};
            I4 votes{};
            if (seen) {
                Component arrival = state[k].close();
                check(arrival.n == ref, "bad reverse colour counts");
                votes = arrival.votes();
            }
            for (Int n : dims) little(n, 2);
            for (Int count : votes) little(count, 8);
        }
    }
};

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        int limit = number(1, 65535), n = number(1, limit), q = number(1, 64);
        int loci = number(1, 1000000);
        vector<int> extra(n), used(limit + 1);
        for (int &tip : extra) {
            tip = number(1, limit);
            check(!used[tip]++, "repeated candidate");
        }
        vector<Query> queries(q);
        for (auto &query : queries) query.read(limit, extra);
        RawTree tree;
        vector<Junction> state;
        for (int i = 0; i < loci; ++i) {
            string raw;
            check(bool(cin >> raw), "missing tree");
            tree.read(raw, limit);
            for (const auto &query : queries) query.apply(tree, extra, state);
            cout.flush();
            check(bool(cout), "output failed");
        }
        string tail;
        check(!(cin >> tail), "extra input");
    } catch (const exception &e) {
        cerr << e.what() << '\n';
        return 1;
    }
}
