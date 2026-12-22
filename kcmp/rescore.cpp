// Problem reader, rescoring of alignments, and a scalar reference DP.
#include "problem.h"

#include <algorithm>
#include <cstdlib>
#include <cstring>

namespace kcmp {

void Problem::finish() {
    base_begin.assign(nodes.size() + 1, 0);
    for (size_t i = 0; i < nodes.size(); i++) {
        base_begin[i + 1] = base_begin[i] + nodes[i].size();
    }
    sources.clear();
    if (!nodes.empty()) {
        if (!nodes[0].empty()) {
            sources.push_back(0);
        } else {
            sources = succs[0];
        }
    }
}

static bool read_line(FILE* in, std::string& line) {
    line.clear();
    int c;
    while ((c = fgetc(in)) != EOF && c != '\n') {
        line.push_back((char) c);
    }
    return c != EOF || !line.empty();
}

bool read_problem(FILE* in, Problem& problem) {
    std::string line;
    if (!read_line(in, line)) {
        return false;
    }
    char name[1024];
    size_t num_nodes, num_edges, query_length;
    if (sscanf(line.c_str(), "P\t%1023[^\t]\t%zu\t%zu\t%zu", name, &num_nodes, &num_edges, &query_length) != 4) {
        fprintf(stderr, "bad problem header: %s\n", line.c_str());
        exit(1);
    }
    problem.name = name;
    read_line(in, line);
    problem.query = line.size() >= 2 ? line.substr(2) : "";
    if (line.compare(0, 1, "Q") != 0 || problem.query.size() != query_length) {
        fprintf(stderr, "bad query line in %s\n", name);
        exit(1);
    }
    problem.nodes.assign(num_nodes, "");
    problem.preds.assign(num_nodes, {});
    problem.succs.assign(num_nodes, {});
    for (size_t i = 0; i < num_nodes; i++) {
        read_line(in, line);
        problem.nodes[i] = line.size() >= 2 ? line.substr(2) : "";
        if (i > 0 && problem.nodes[i].empty()) {
            fprintf(stderr, "empty node %zu in %s\n", i, name);
            exit(1);
        }
    }
    for (size_t i = 0; i < num_edges; i++) {
        read_line(in, line);
        unsigned from, to;
        if (sscanf(line.c_str(), "E\t%u\t%u", &from, &to) != 2 || from >= to || to >= num_nodes) {
            fprintf(stderr, "bad edge line in %s: %s\n", name, line.c_str());
            exit(1);
        }
        problem.preds[to].push_back(from);
        problem.succs[from].push_back(to);
    }
    problem.finish();
    return true;
}

// Node of a graph position.
static uint32_t node_of(const Problem& problem, uint32_t base) {
    return std::upper_bound(problem.base_begin.begin(), problem.base_begin.end(), base) - problem.base_begin.begin() - 1;
}

static bool adjacent(const Problem& problem, uint32_t from, uint32_t to) {
    uint32_t u = node_of(problem, from), v = node_of(problem, to);
    if (u == v) {
        return to == from + 1;
    }
    if (from + 1 != problem.base_begin[u + 1] || to != problem.base_begin[v]) {
        return false;
    }
    const auto& succs = problem.succs[u];
    return std::find(succs.begin(), succs.end(), v) != succs.end();
}

static bool is_start(const Problem& problem, uint32_t base) {
    for (uint32_t s : problem.sources) {
        if (problem.base_begin[s] == base) {
            return true;
        }
    }
    return false;
}

Rescored rescore(const Problem& problem, const Alignment& alignment) {
    Rescored r = { true, true, 0, 0, 0 };
    int32_t last_base = -1, last_query = -1;
    int gap = 0;    // 0: none, 1: last column was a gap in the query, 2: in the graph
    for (const auto& column : alignment.columns) {
        int32_t base = column.first, query = column.second;
        if (base < 0 && query < 0) {
            r.valid = false;
            continue;
        }
        if (base >= 0) {
            if (base >= (int32_t) problem.num_bases()) {
                r.valid = false;
                return r;
            }
            if (last_base < 0) {
                r.anchored = r.anchored && is_start(problem, base);
            } else if (!adjacent(problem, last_base, base)) {
                r.valid = false;
            }
            last_base = base;
        }
        if (query >= 0) {
            if (query >= (int32_t) problem.query.size()) {
                r.valid = false;
                return r;
            }
            if (last_query < 0) {
                r.query_begin = query;
                r.anchored = r.anchored && query == 0;
            } else if (query != last_query + 1) {
                r.valid = false;
            }
            last_query = query;
        }
        if (base >= 0 && query >= 0) {
            char b = problem.nodes[node_of(problem, base)][base - problem.base_begin[node_of(problem, base)]];
            r.score += b == problem.query[query] && b != 'N' ? MATCH : -MISMATCH;
            gap = 0;
        } else {
            int g = base >= 0 ? 1 : 2;
            r.score -= g == gap ? GAP_EXTEND : GAP_OPEN;
            gap = g;
        }
    }
    r.query_end = last_query + 1;
    if (alignment.columns.empty()) {
        r.query_begin = r.query_end = 0;
    }
    return r;
}

int64_t reference_extension(const Problem& problem, Alignment* alignment) {
    // H: best score ending at (base, query prefix length j); E: ending with a gap in the query
    // (graph base against nothing); F: ending with a gap in the graph. Row 0 of a column is the
    // query prefix of length 0. The root column is the state before any graph base.
    const int64_t NEG = INT64_MIN / 4;
    const size_t L = problem.query.size(), W = L + 1, B = problem.num_bases();
    std::vector<int64_t> H((B + 1) * W, NEG), E((B + 1) * W, NEG), F((B + 1) * W, NEG);
    // column index: 0 is the root, base b is column b + 1
    auto fill_f = [&](size_t col) {
        for (size_t j = 1; j <= L; j++) {
            F[col * W + j] = std::max(H[col * W + j - 1] - GAP_OPEN, F[col * W + j - 1] - GAP_EXTEND);
            H[col * W + j] = std::max(H[col * W + j], F[col * W + j]);
        }
    };
    H[0] = 0;
    fill_f(0);
    int64_t best = 0;
    size_t best_col = 0, best_j = 0;
    std::vector<std::vector<size_t>> pred_cols(B + 1);
    for (size_t i = 0; i < problem.nodes.size(); i++) {
        for (size_t k = 0; k < problem.nodes[i].size(); k++) {
            size_t col = problem.base_begin[i] + k + 1;
            if (k > 0) {
                pred_cols[col].push_back(col - 1);
            } else {
                for (uint32_t p : problem.preds[i]) {
                    if (!problem.nodes[p].empty()) {
                        pred_cols[col].push_back(problem.base_begin[p + 1]);
                    }
                }
                if (std::find(problem.sources.begin(), problem.sources.end(), i) != problem.sources.end()) {
                    pred_cols[col].push_back(0);
                }
            }
            char b = problem.nodes[i][k];
            for (size_t pc : pred_cols[col]) {
                for (size_t j = 0; j <= L; j++) {
                    int64_t e = std::max(H[pc * W + j] - GAP_OPEN, E[pc * W + j] - GAP_EXTEND);
                    E[col * W + j] = std::max(E[col * W + j], e);
                    int64_t h = e;
                    if (j > 0 && H[pc * W + j - 1] > NEG) {
                        h = std::max(h, H[pc * W + j - 1] + (b == problem.query[j - 1] && b != 'N' ? MATCH : -MISMATCH));
                    }
                    H[col * W + j] = std::max(H[col * W + j], h);
                }
            }
            fill_f(col);
            for (size_t j = 0; j <= L; j++) {
                if (H[col * W + j] > best) {
                    best = H[col * W + j];
                    best_col = col;
                    best_j = j;
                }
            }
        }
    }
    if (alignment != nullptr) {
        alignment->found = best > 0;
        alignment->native_score = best;
        alignment->columns.clear();
        size_t col = best_col, j = best_j;
        int state = 0;  // 0: H, 1: E, 2: F
        while (col != 0 || j != 0) {
            if (state == 0) {
                if (H[col * W + j] == F[col * W + j] && j > 0) {
                    state = 2;
                    continue;
                }
                bool moved = false;
                for (size_t pc : pred_cols[col]) {
                    char b = 0;
                    if (j > 0 && H[pc * W + j - 1] > NEG) {
                        uint32_t base = col - 1;
                        b = problem.nodes[node_of(problem, base)][base - problem.base_begin[node_of(problem, base)]];
                        if (H[col * W + j] == H[pc * W + j - 1] + (b == problem.query[j - 1] && b != 'N' ? MATCH : -MISMATCH)) {
                            alignment->columns.emplace_back(col - 1, j - 1);
                            col = pc;
                            j--;
                            moved = true;
                            break;
                        }
                    }
                }
                if (!moved) {
                    state = 1;
                }
            } else if (state == 1) {
                bool moved = false;
                for (size_t pc : pred_cols[col]) {
                    if (E[col * W + j] == H[pc * W + j] - GAP_OPEN) {
                        alignment->columns.emplace_back(col - 1, -1);
                        col = pc;
                        state = 0;
                        moved = true;
                        break;
                    }
                    if (E[col * W + j] == E[pc * W + j] - GAP_EXTEND) {
                        alignment->columns.emplace_back(col - 1, -1);
                        col = pc;
                        moved = true;
                        break;
                    }
                }
                if (!moved) {
                    fprintf(stderr, "reference traceback failed in %s\n", problem.name.c_str());
                    exit(1);
                }
            } else {
                alignment->columns.emplace_back(-1, j - 1);
                if (F[col * W + j] == H[col * W + j - 1] - GAP_OPEN) {
                    state = 0;
                }
                j--;
            }
        }
        std::reverse(alignment->columns.begin(), alignment->columns.end());
    }
    return best;
}

}
