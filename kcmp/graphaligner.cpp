// GraphAligner for the kernel comparison harness. GraphAligner is a command without a library
// interface; this file calls the functions its command calls for one read (AlignmentGraph::AddNode,
// AddEdgeNodeId, Finalize as DirectedGraph::BuildFromGFA does; AlignOneWay with a seed) and reads
// the trace it returns. The files, the threads and the output of the command are not used.
// The DP fill and the traceback are marked inside GraphAlignerBitvectorBanded.h (kcmp branch).
#include <algorithm>
#include <limits>
#include <string>
#include <vector>

#include "problem.h"
#include "kcmp_probe.h"

#include "AlignmentGraph.h"
#include "CommonUtils.h"
#include "GraphAlignerCommon.h"
#include "GraphAlignerWrapper.h"

namespace kcmp {

// The start position is given as a seed: the first base of the query on the first base of a
// source. The extension parameters are the defaults of the command.
void graphaligner_align(const Problem& p, Alignment& a) {
    if (p.num_bases() == 0 || p.query.empty()) {
        return;
    }
    typedef GraphAlignerCommon<size_t, int32_t, uint64_t> Common;
    const size_t initial_bandwidth = 5, ramp_bandwidth = 10, max_cells_per_slice = 10000;

    // Node i of the problem is node i + 1 of GraphAligner: 2 (i + 1) forward, 2 (i + 1) + 1 reverse.
    AlignmentGraph graph;
    for (size_t i = 0; i < p.nodes.size(); i++) {
        if (p.nodes[i].empty()) {
            continue;
        }
        const int id = i + 1;
        const std::vector<size_t> breakpoints = { 0, p.nodes[i].size() };
        graph.AddNode(id * 2, p.nodes[i], std::to_string(id), false, breakpoints);
        graph.AddNode(id * 2 + 1, CommonUtils::ReverseComplement(p.nodes[i]), std::to_string(id), true, breakpoints);
    }
    for (size_t i = 0; i < p.nodes.size(); i++) {
        for (uint32_t j : p.preds[i]) {
            if (!p.nodes[j].empty()) {
                graph.AddEdgeNodeId((j + 1) * 2, (i + 1) * 2, 0);
                graph.AddEdgeNodeId((i + 1) * 2 + 1, (j + 1) * 2 + 1, 0);
            }
        }
    }
    graph.Finalize(64, false);

    std::vector<SeedHit> seeds;
    for (uint32_t s : p.sources) {
        seeds.emplace_back(s + 1, 0, 0, 1, false);
    }
    Common::AlignerGraphsizedState state { graph, std::max(initial_bandwidth, ramp_bandwidth), true };
    AlignmentResult result = AlignOneWay(graph, p.name, p.query, initial_bandwidth, ramp_bandwidth, max_cells_per_slice,
                                         true, false, seeds, state, true, false, false);

    // The alignment of the seed with the lowest edit distance.
    const AlignmentResult::AlignmentItem* best = nullptr;
    for (const auto& item : result.alignments) {
        if (best == nullptr || item.trace->score < best->trace->score) {
            best = &item;
        }
    }
    if (best == nullptr || best->trace->trace.empty()) {
        return;
    }
    a.found = true;
    a.native_score = best->trace->score;
    // The trace is a list of DP cells (node, offset in the node, query position). A step that keeps
    // the query position is a deletion, one that keeps the graph position an insertion.
    // In a run of deletions the trace can leave out cells (seen in about 1 of 10,000 problems):
    // the graph positions between two consecutive cells that the walk has to pass are deletions.
    int32_t last_base = -1, last_node_end = 0;
    size_t last_query = 0;
    for (const auto& item : best->trace->trace) {
        const size_t node = item.DPposition.node / 2 - 1;
        const int32_t base = p.base_begin[node] + item.DPposition.nodeOffset;
        const size_t query = item.DPposition.seqPos;
        if (last_base >= 0 && base != last_base && base != last_base + 1) {
            if (base >= last_node_end) {    // to another node: the rest of the last one, the start of this one
                for (int32_t b = last_base + 1; b < last_node_end; b++) {
                    a.columns.emplace_back(b, -1);
                }
                for (int32_t b = p.base_begin[node]; b < base; b++) {
                    a.columns.emplace_back(b, -1);
                }
            } else {
                for (int32_t b = last_base + 1; b < base; b++) {
                    a.columns.emplace_back(b, -1);
                }
            }
        }
        last_node_end = p.base_begin[node + 1];
        if (last_base >= 0 && query == last_query) {
            a.columns.emplace_back(base, -1);
        } else if (base == last_base) {
            a.columns.emplace_back(-1, (int32_t) query);
        } else {
            a.columns.emplace_back(base, (int32_t) query);
        }
        last_base = base;
        last_query = query;
    }
}

}
