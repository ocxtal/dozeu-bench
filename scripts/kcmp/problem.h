// Alignment problems of the kernel comparison, and the alignments the kernels return.
//
// A problem is a query and a DAG of nodes in topological order. The alignment starts at offset 0 of
// node 0 with the first base of the query and may end anywhere (an extension). Problems are
// recorded by the probe build of vg (DozeuInterface::record_problem):
//   P <name> <#nodes> <#edges> <query length>
//   Q <query>
//   N <sequence>        one per node; the index is the line order
//   E <from> <to>       indexes of nodes
// Node 0 can be empty when the extension starts at the end of a node.
#ifndef KCMP_PROBLEM_H_INCLUDED
#define KCMP_PROBLEM_H_INCLUDED

#include <cstdint>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

namespace kcmp {

// Scores of the comparison: a gap of length n costs GAP_OPEN + (n - 1) * GAP_EXTEND.
enum { MATCH = 1, MISMATCH = 4, GAP_OPEN = 6, GAP_EXTEND = 1 };

struct Problem {
    std::string name;
    std::string query;
    std::vector<std::string> nodes;
    std::vector<std::vector<uint32_t>> preds, succs;
    // Graph positions (bases) are numbered through the nodes: base(i, k) = base_begin[i] + k.
    std::vector<uint32_t> base_begin;   // nodes.size() + 1 entries
    // Nodes where an alignment can start: node 0, or its successors when node 0 is empty.
    std::vector<uint32_t> sources;

    uint32_t num_bases() const { return base_begin.back(); }
    void finish();
};

// Reads the next problem; false at the end of the file.
bool read_problem(FILE* in, Problem& problem);

// An alignment as columns (graph position or -1, query position or -1), from the start of the
// alignment. Query bases before the first and after the last column are not aligned.
struct Alignment {
    bool found = false;
    int64_t native_score = 0;   // score reported by the kernel
    std::vector<std::pair<int32_t, int32_t>> columns;
};

struct Rescored {
    bool valid;         // consecutive graph positions are adjacent in the graph and query positions increase by one
    bool anchored;      // starts at the first base of a source with the first base of the query
    int64_t score;
    uint32_t query_begin, query_end;
};

// Score of the alignment under the scores of the comparison.
Rescored rescore(const Problem& problem, const Alignment& alignment);

// Best score of an extension from the start, by a full scalar DP. With columns, also the alignment.
int64_t reference_extension(const Problem& problem, Alignment* alignment = nullptr);

}

#endif
