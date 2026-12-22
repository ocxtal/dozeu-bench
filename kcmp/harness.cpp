// Kernel comparison harness: runs one alignment kernel on recorded problems (problem.h) and
// reports, for each problem, the times inside the DP fill and the traceback of the kernel, the
// time of the whole call, and the alignment rescored under the scores of the comparison.
//
//   kcmp-harness KERNEL PROBLEMS [--reps N] [--limit N] [--columns]
//       KERNEL: dozeu, gssw, spoa, abpoa, graphaligner, poasta, ref (scalar full DP)
//
// Every kernel is one function with the same arguments: it takes the problem in the common
// representation (Problem) and returns the alignment in the common form (Alignment). Building the
// kernel's own graph, the fill, the traceback, writing the result back and releasing everything
// happen inside the function. The time of the function is the call; the DP fill and the traceback
// are marked by the probes of kcmp_probe.h, for dozeu and GSSW at the calls the probes of the vg
// benchmark build mark, for the other kernels inside their sources (kcmp branches). The rest of the
// call is the glue code of this harness, not a property of the kernel.
//
// The kernels solve an extension from offset 0 of node 0 with the first base of the query, ending
// anywhere. SPOA has no such mode and is run as a local alignment.
// Output, one line per problem:
//   index name kernel nodes bases query_length call_ns fill_ns trace_ns columns found native_score
//   score valid anchored query_begin query_end [alignment]
// columns is the number of graph positions at which the kernel filled a DP column. Times are the
// minimum over the repetitions, each quantity on its own.

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

#include "problem.h"
#include "kcmp_probe.h"

extern "C" { uint64_t kcmp_fill_ticks = 0, kcmp_trace_ticks = 0, kcmp_columns = 0, kcmp_probe_t0 = 0; }

// dozeu, configured as in vg (src/xdrop_aligner.cpp) except for the CIGAR characters.
#define DZ_FULL_LENGTH_BONUS
#define DZ_CIGAR_OP 0x44493d58  // 'D', 'I', '=', 'X'
#include "dozeu.h"

#include "gssw.h"

extern "C" {
#include "abpoa.h"
}

// SPOA builds its graph only by adding aligned sequences (Graph::AddAlignment), which sorts the
// graph after every sequence. To give it an existing DAG at the cost of one pass, the harness
// calls the private AddNode, AddEdge and TopologicalSort of the same class.
#define private public
#include "spoa/spoa.hpp"
#undef private

extern "C" long kcmp_poasta_align(const uint8_t* const* node_seqs, const size_t* node_lens, size_t n_nodes,
                                  const uint32_t* edges, size_t n_edges, const uint8_t* query, size_t query_len,
                                  uint8_t mismatch, uint8_t gap_open, uint8_t gap_extend, int32_t* out,
                                  size_t out_cap, uint32_t* cost);

using namespace kcmp;

namespace kcmp {
void graphaligner_align(const Problem& p, Alignment& a);    // graphaligner.cpp
}

namespace {

const int MAX_GAP_LENGTH = 40;  // vg map --max-gap-length default; X-drop threshold 45
const int ABPOA_ZDROP = 45;

struct Kernel {
    virtual ~Kernel() {}
    virtual void align(const Problem& p, Alignment& a) = 0;
};

struct Dozeu : Kernel {
    dz_s* dz;
    std::vector<const dz_forefront_s*> forefronts;
    std::vector<const dz_forefront_s*> incoming;

    Dozeu() {
        int8_t matrix[16];
        for (int i = 0; i < 16; i++) {
            matrix[i] = i / 4 == i % 4 ? MATCH : -MISMATCH;
        }
        // dozeu takes the gap open penalty without the first extension, as vg passes it
        dz = dz_init(matrix, GAP_OPEN - GAP_EXTEND, GAP_EXTEND);
    }
    ~Dozeu() { dz_destroy(dz); }

    // Columns filled by a dz_extend call, as probe::add_fill_columns of vg counts them.
    static void add_columns(const dz_forefront_s* out, const dz_forefront_s* const* in, size_t n) {
        if (out == nullptr) {
            return;
        }
        uint32_t base = 0;
        for (size_t i = 0; i < n; i++) {
            base = in[i]->rsum > base ? in[i]->rsum : base;
        }
        kcmp_columns += out->rsum - base;
    }

    // The loop of DozeuInterface::align_downward of vg.
    void align(const Problem& p, Alignment& a) {
        const dz_alignment_s* result = nullptr;
        dz_alignment_init_s init = dz_align_init(dz, MAX_GAP_LENGTH);
        const dz_query_s* query = dz_pack_query_forward(dz, p.query.c_str(), 0, p.query.size());
        const size_t n = p.nodes.size();
        forefronts.assign(n, nullptr);
        KCMP_FILL_BEGIN();
        forefronts[0] = dz_extend(dz, query, &init.root, 1, p.nodes[0].c_str(), p.nodes[0].size(), 0, init.xt);
        KCMP_FILL_END();
        add_columns(forefronts[0], &init.root, 1);
        size_t max_index = 0;
        for (size_t i = 1; i < n; i++) {
            incoming.clear();
            for (uint32_t j : p.preds[i]) {
                const dz_forefront_s* f = forefronts[j];
                if (f != nullptr && f->fr.epos > f->fr.spos) {
                    incoming.push_back(f);
                }
            }
            if (incoming.empty()) {
                continue;
            }
            KCMP_FILL_BEGIN();
            forefronts[i] = dz_extend(dz, query, incoming.data(), incoming.size(), p.nodes[i].c_str(),
                                      p.nodes[i].size(), i, init.xt);
            KCMP_FILL_END();
            add_columns(forefronts[i], incoming.data(), incoming.size());
            if (forefronts[i] != nullptr && forefronts[i]->max > forefronts[max_index]->max) {
                max_index = i;
            }
        }
        if (forefronts[max_index]->max > 0 && forefronts[max_index]->mcap != nullptr) {
            KCMP_TRACE_BEGIN();
            result = dz_trace(dz, forefronts[max_index]);
            KCMP_TRACE_END();
        }
        extract(p, result, a);
        dz_flush(dz);
    }

    static void extract(const Problem& p, const dz_alignment_s* result, Alignment& a) {
        if (result == nullptr || result->path_length == 0) {
            return;
        }
        a.found = true;
        a.native_score = result->score;
        // dozeu leaves an insertion at the start of the query out of the path (vg restores it in
        // DozeuInterface::calculate_and_save_alignment)
        int32_t q = 0;
        const int32_t leading = result->query_length - result->match_count - result->mismatch_count - result->ins_count;
        while (q < leading) {
            a.columns.emplace_back(-1, q++);
        }
        for (uint32_t s = 0; s < result->span_length; s++) {
            uint32_t node = result->span[s].id, offset = 0;
            for (uint32_t k = result->span[s].offset; k < result->span[s + 1].offset; k++) {
                char op = result->path[k];
                if (op == 'I') {
                    a.columns.emplace_back(-1, q++);
                } else if (op == 'D') {
                    a.columns.emplace_back(p.base_begin[node] + offset++, -1);
                } else {
                    a.columns.emplace_back(p.base_begin[node] + offset++, q++);
                }
            }
        }
    }
};

// GSSW pins the end of an alignment, so the problem is reversed, as vg does for a left pin
// (Aligner::align_internal): the alignment then ends at the last base of a source with the last
// base of the query.
struct Gssw : Kernel {
    int8_t* nt_table;
    int8_t* matrix;
    std::vector<gssw_node*> nodes, pins;
    std::string query, sequence;

    Gssw() {
        nt_table = gssw_create_nt_table();
        matrix = gssw_create_score_matrix(MATCH, MISMATCH);
    }
    ~Gssw() {
        free(nt_table);
        free(matrix);
    }

    void align(const Problem& p, Alignment& a) {
        gssw_graph* graph;
        gssw_graph_mapping* mapping = nullptr;
        const size_t n = p.nodes.size();
        nodes.assign(n, nullptr);
        graph = gssw_graph_create(n);
        for (size_t i = n; i-- > 0;) {
            if (p.nodes[i].empty()) {
                continue;
            }
            sequence.assign(p.nodes[i].rbegin(), p.nodes[i].rend());
            nodes[i] = gssw_node_create(nullptr, i, sequence.c_str(), nt_table, matrix);
            gssw_graph_add_node(graph, nodes[i]);
        }
        for (size_t i = 0; i < n; i++) {
            for (uint32_t j : p.preds[i]) {
                if (nodes[i] != nullptr && nodes[j] != nullptr) {
                    gssw_nodes_add_edge(nodes[i], nodes[j]);
                }
            }
        }
        pins.clear();
        for (uint32_t s : p.sources) {
            pins.push_back(nodes[s]);
        }
        query.assign(p.query.rbegin(), p.query.rend());
        if (graph->size > 0 && !query.empty()) {
            kcmp_columns += p.num_bases();
            KCMP_FILL_BEGIN();
            gssw_graph_fill_pinned(graph, query.c_str(), nt_table, matrix, GAP_OPEN, GAP_EXTEND, 0, 0, 15, 2, true);
            KCMP_FILL_END();
            KCMP_TRACE_BEGIN();
            mapping = gssw_graph_trace_back_pinned(graph, query.c_str(), query.size(), pins.data(), pins.size(),
                                                   nt_table, matrix, GAP_OPEN, GAP_EXTEND, 0, 0);
            KCMP_TRACE_END();
        }
        extract(p, mapping, a);
        if (mapping != nullptr) {
            gssw_graph_mapping_destroy(mapping);
        }
        gssw_graph_destroy(graph);
    }

    static void extract(const Problem& p, const gssw_graph_mapping* mapping, Alignment& a) {
        if (mapping == nullptr || mapping->score <= 0) {
            return;
        }
        a.found = true;
        a.native_score = mapping->score;
        const int32_t L = p.query.size();
        int32_t q = 0;
        for (uint32_t e = 0; e < mapping->cigar.length; e++) {
            const gssw_node_cigar& nc = mapping->cigar.elements[e];
            const uint32_t node = nc.node->id, len = p.nodes[node].size();
            uint32_t offset = e == 0 ? mapping->position : 0;
            for (int32_t c = 0; c < nc.cigar->length; c++) {
                const char type = nc.cigar->elements[c].type;
                for (uint32_t k = 0; k < nc.cigar->elements[c].length; k++) {
                    if (type == 'S') {
                        q++;
                    } else if (type == 'I') {
                        a.columns.emplace_back(-1, L - 1 - q++);
                    } else if (type == 'D') {
                        a.columns.emplace_back(p.base_begin[node] + len - 1 - offset++, -1);
                    } else {
                        a.columns.emplace_back(p.base_begin[node] + len - 1 - offset++, L - 1 - q++);
                    }
                }
            }
        }
        std::reverse(a.columns.begin(), a.columns.end());
    }
};

struct Spoa : Kernel {
    std::unique_ptr<spoa::AlignmentEngine> engine;

    Spoa() {
        engine = spoa::AlignmentEngine::Create(spoa::AlignmentType::kSW, MATCH, -MISMATCH, -GAP_OPEN, -GAP_EXTEND);
        engine->Prealloc(1024, 5);
    }

    void align(const Problem& p, Alignment& a) {
        std::unique_ptr<spoa::Graph> graph;
        graph.reset(new spoa::Graph());
        for (char c : std::string("ACGTN")) {
            graph->coder_[c] = graph->num_codes_;
            graph->decoder_[graph->num_codes_++] = c;
        }
        // SPOA nodes are bases; they are added in the order of the graph positions of the problem,
        // so the id of a SPOA node is the graph position.
        for (size_t i = 0; i < p.nodes.size(); i++) {
            for (char c : p.nodes[i]) {
                int32_t code = graph->coder_[c];
                graph->AddNode(code < 0 ? graph->coder_['N'] : code);
            }
        }
        auto& nodes = graph->nodes_;
        for (size_t i = 0; i < p.nodes.size(); i++) {
            if (p.nodes[i].empty()) {
                continue;
            }
            for (uint32_t b = p.base_begin[i]; b + 1 < p.base_begin[i + 1]; b++) {
                graph->AddEdge(nodes[b].get(), nodes[b + 1].get(), 1);
            }
            for (uint32_t j : p.preds[i]) {
                if (!p.nodes[j].empty()) {
                    graph->AddEdge(nodes[p.base_begin[j + 1] - 1].get(), nodes[p.base_begin[i]].get(), 1);
                }
            }
        }
        graph->TopologicalSort();
        if (graph->nodes_.empty() || p.query.empty()) {
            return;
        }
        kcmp_columns += p.num_bases();
        int32_t score = 0;
        spoa::Alignment result = engine->Align(p.query.c_str(), p.query.size(), *graph, &score);
        if (result.empty()) {
            return;
        }
        a.found = true;
        a.native_score = score;
        for (const auto& pair : result) {
            a.columns.emplace_back(pair.first, pair.second);
        }
    }
};

struct Abpoa : Kernel {
    abpoa_t* ab;
    abpoa_para_t* abpt;
    std::vector<int> node_of_base;      // abPOA node id of a graph position
    std::vector<int32_t> base_of_node;  // graph position of an abPOA node id
    std::vector<uint8_t> query;

    Abpoa() {
        ab = abpoa_init();
        abpt = abpoa_init_para();
        abpt->align_mode = ABPOA_EXTEND_MODE;
        // abPOA charges gap_open1 + n * gap_ext1 for a gap of length n
        abpt->match = MATCH;
        abpt->mismatch = MISMATCH;
        abpt->gap_open1 = GAP_OPEN - GAP_EXTEND;
        abpt->gap_ext1 = GAP_EXTEND;
        abpt->gap_open2 = 0;
        abpt->gap_ext2 = 0;
        abpt->zdrop = ABPOA_ZDROP;
        abpt->out_cons = 0;
        abpt->out_msa = 0;
        abpt->disable_seeding = 1;
        abpt->progressive_poa = 0;
        abpoa_post_set_para(abpt);
    }
    ~Abpoa() {
        abpoa_free(ab);
        abpoa_free_para(abpt);
    }

    static uint8_t code(char c) {
        switch (c) {
            case 'A': case 'a': return 0;
            case 'C': case 'c': return 1;
            case 'G': case 'g': return 2;
            case 'T': case 't': return 3;
            default: return 4;
        }
    }

    void align(const Problem& p, Alignment& a) {
        abpoa_res_t result;
        memset(&result, 0, sizeof(result));
        abpoa_reset(ab, abpt, p.query.size());
        abpoa_graph_t* abg = ab->abg;
        node_of_base.resize(p.num_bases());
        base_of_node.assign(p.num_bases() + 2, -1);
        for (size_t i = 0; i < p.nodes.size(); i++) {
            for (size_t k = 0; k < p.nodes[i].size(); k++) {
                int id = abpoa_add_graph_node(abg, code(p.nodes[i][k]));
                node_of_base[p.base_begin[i] + k] = id;
                base_of_node[id] = p.base_begin[i] + k;
            }
        }
        auto add_edge = [&](int from, int to) {
            abpoa_add_graph_edge(abg, from, to, 0, 1, 0, 0, 0, 0, 1);
        };
        for (size_t i = 0; i < p.nodes.size(); i++) {
            if (p.nodes[i].empty()) {
                continue;
            }
            for (uint32_t b = p.base_begin[i]; b + 1 < p.base_begin[i + 1]; b++) {
                add_edge(node_of_base[b], node_of_base[b + 1]);
            }
            for (uint32_t j : p.preds[i]) {
                if (!p.nodes[j].empty()) {
                    add_edge(node_of_base[p.base_begin[j + 1] - 1], node_of_base[p.base_begin[i]]);
                }
            }
            if (p.succs[i].empty()) {
                add_edge(node_of_base[p.base_begin[i + 1] - 1], ABPOA_SINK_NODE_ID);
            }
        }
        for (uint32_t s : p.sources) {
            add_edge(ABPOA_SRC_NODE_ID, node_of_base[p.base_begin[s]]);
        }
        abg->is_topological_sorted = 0;
        if (p.num_bases() > 0) {
            abpoa_topological_sort(abg, abpt);
        }
        query.resize(p.query.size());
        for (size_t i = 0; i < p.query.size(); i++) {
            query[i] = code(p.query[i]);
        }
        if (p.num_bases() == 0 || p.query.empty()) {
            return;
        }
        abpoa_align_sequence_to_graph(ab, abpt, query.data(), query.size(), &result);
        extract(p, result, a);
        if (result.n_cigar > 0) {
            free(result.graph_cigar);
        }
    }

    void extract(const Problem& p, const abpoa_res_t& result, Alignment& a) {
        if (result.n_cigar == 0) {
            return;
        }
        a.found = true;
        a.native_score = result.best_score;
        // The CIGAR covers the whole query; the extension ends at query_e (the last aligned query
        // position) and the rest is not part of the alignment.
        int32_t q = 0;
        for (int i = 0; i < result.n_cigar && q <= result.query_e; i++) {
            const uint64_t c = result.graph_cigar[i];
            const int op = c & 0xf;
            const uint64_t high = c >> 34, low = (c >> 4) & 0x3fffffff;
            if (op == ABPOA_CMATCH || op == ABPOA_CDIFF) {
                a.columns.emplace_back(base_of_node[high], q++);
            } else if (op == ABPOA_CDEL) {
                // one node per element
                a.columns.emplace_back(base_of_node[high], -1);
            } else if (op == ABPOA_CINS) {
                for (uint64_t k = 0; k < low && q <= result.query_e; k++) {
                    a.columns.emplace_back(-1, q++);
                }
            } else {
                q += low;
            }
        }
        // A deletion at the start of the graph is charged in the score but left out of the CIGAR.
        // Restore it as the shortest run of graph positions from a start to the first one used.
        size_t first = 0;
        while (first < a.columns.size() && a.columns[first].first < 0) {
            first++;
        }
        if (first < a.columns.size()) {
            std::vector<std::pair<int32_t, int32_t>> lead;
            leading_bases(p, a.columns[first].first, lead);
            a.columns.insert(a.columns.begin(), lead.begin(), lead.end());
        }
    }

    // Graph positions on a shortest path from a start position to base (exclusive), as deletions.
    static void leading_bases(const Problem& p, int32_t base, std::vector<std::pair<int32_t, int32_t>>& lead) {
        std::vector<int32_t> next(p.num_bases(), -2);   // next position toward base; -2: not visited
        std::vector<int32_t> queue = { base };
        next[base] = -1;
        std::vector<uint32_t> node_of(p.num_bases());
        for (size_t i = 0; i < p.nodes.size(); i++) {
            for (uint32_t b = p.base_begin[i]; b < p.base_begin[i + 1]; b++) {
                node_of[b] = i;
            }
        }
        for (size_t head = 0; head < queue.size(); head++) {
            const int32_t b = queue[head];
            const uint32_t node = node_of[b];
            if (b == (int32_t) p.base_begin[node] &&
                std::find(p.sources.begin(), p.sources.end(), node) != p.sources.end()) {
                for (int32_t x = b; x != base; x = next[x]) {
                    lead.emplace_back(x, -1);
                }
                return;
            }
            auto visit = [&](int32_t prev) {
                if (next[prev] == -2) {
                    next[prev] = b;
                    queue.push_back(prev);
                }
            };
            if (b > (int32_t) p.base_begin[node]) {
                visit(b - 1);
            } else {
                for (uint32_t j : p.preds[node]) {
                    if (!p.nodes[j].empty()) {
                        visit(p.base_begin[j + 1] - 1);
                    }
                }
            }
        }
    }
};

struct GraphAlignerKernel : Kernel {
    void align(const Problem& p, Alignment& a) { graphaligner_align(p, a); }
};

// POASTA through the C entry point added to its crate (src/kcmp.rs, kcmp branch). The start is fixed
// and the graph end is free, but the whole query is aligned: POASTA minimizes penalties and has no
// match score, so it cannot end an alignment inside the query.
struct Poasta : Kernel {
    std::vector<const uint8_t*> seqs;
    std::vector<size_t> lens;
    std::vector<uint32_t> edges;
    std::vector<int32_t> out;

    void align(const Problem& p, Alignment& a) {
        if (p.num_bases() == 0 || p.query.empty()) {
            return;
        }
        seqs.clear();
        lens.clear();
        edges.clear();
        for (size_t i = 0; i < p.nodes.size(); i++) {
            seqs.push_back((const uint8_t*) p.nodes[i].data());
            lens.push_back(p.nodes[i].size());
            for (uint32_t j : p.preds[i]) {
                edges.push_back(j);
                edges.push_back(i);
            }
        }
        const size_t cap = p.num_bases() + p.query.size();
        out.resize(2 * cap);
        uint32_t cost = 0;
        // POASTA charges gap_open + n * gap_extend for a gap of length n
        const long n = kcmp_poasta_align(seqs.data(), lens.data(), seqs.size(), edges.data(), edges.size() / 2,
                                         (const uint8_t*) p.query.data(), p.query.size(), MISMATCH,
                                         GAP_OPEN - GAP_EXTEND, GAP_EXTEND, out.data(), cap, &cost);
        if (n < 0) {
            return;
        }
        a.found = true;
        a.native_score = cost;
        for (long k = 0; k < n; k++) {
            a.columns.emplace_back(out[2 * k], out[2 * k + 1]);
        }
    }
};

struct Reference : Kernel {
    void align(const Problem& p, Alignment& a) { reference_extension(p, &a); }
};

std::vector<Problem> read_problems(const char* path, size_t limit) {
    FILE* in = fopen(path, "r");
    if (in == nullptr) {
        perror(path);
        exit(1);
    }
    std::vector<Problem> problems;
    Problem problem;
    while (problems.size() < limit && read_problem(in, problem)) {
        problems.push_back(problem);
    }
    fclose(in);
    return problems;
}

int run(int argc, char** argv) {
    if (argc < 3) {
        return 1;
    }
    const std::string name = argv[1];
    int reps = 3;
    size_t limit = SIZE_MAX;
    bool columns = false;
    for (int i = 3; i < argc; i++) {
        if (!strcmp(argv[i], "--reps") && i + 1 < argc) {
            reps = atoi(argv[++i]);
        } else if (!strcmp(argv[i], "--limit") && i + 1 < argc) {
            limit = strtoull(argv[++i], nullptr, 10);
        } else if (!strcmp(argv[i], "--columns")) {
            columns = true;
        } else {
            return 1;
        }
    }
    std::unique_ptr<Kernel> kernel;
    if (name == "dozeu") {
        kernel.reset(new Dozeu());
    } else if (name == "gssw") {
        kernel.reset(new Gssw());
    } else if (name == "spoa") {
        kernel.reset(new Spoa());
    } else if (name == "abpoa") {
        kernel.reset(new Abpoa());
    } else if (name == "graphaligner") {
        kernel.reset(new GraphAlignerKernel());
    } else if (name == "poasta") {
        kernel.reset(new Poasta());
    } else if (name == "ref") {
        kernel.reset(new Reference());
    } else {
        return 1;
    }

    const std::vector<Problem> problems = read_problems(argv[2], limit);
    const size_t n = problems.size();
    std::vector<uint64_t> call(n, UINT64_MAX), fill(n, UINT64_MAX), trace(n, UINT64_MAX), filled(n, 0);
    std::vector<Alignment> alignments(n);

    const uint64_t tsc0 = __rdtsc();
    const auto wall0 = std::chrono::steady_clock::now();
    Alignment a;
    for (int rep = 0; rep < reps; rep++) {
        for (size_t i = 0; i < n; i++) {
            a = Alignment();
            kcmp_fill_ticks = kcmp_trace_ticks = kcmp_columns = 0;
            const uint64_t t0 = __rdtsc();
            kernel->align(problems[i], a);
            const uint64_t t1 = __rdtsc();
            call[i] = std::min(call[i], t1 - t0);
            fill[i] = std::min(fill[i], kcmp_fill_ticks);
            trace[i] = std::min(trace[i], kcmp_trace_ticks);
            filled[i] = kcmp_columns;
            if (rep == 0) {
                alignments[i] = a;
            }
        }
    }
    const double wall_ns = std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - wall0).count();
    const double ns = wall_ns / (double) (__rdtsc() - tsc0);

    for (size_t i = 0; i < n; i++) {
        const Problem& p = problems[i];
        const Alignment& r = alignments[i];
        const Rescored s = rescore(p, r);
        printf("%zu\t%s\t%s\t%zu\t%u\t%zu\t%.0f\t%.0f\t%.0f\t%lu\t%d\t%ld\t%ld\t%d\t%d\t%u\t%u", i, p.name.c_str(),
               name.c_str(), p.nodes.size(), p.num_bases(), p.query.size(), call[i] * ns, fill[i] * ns, trace[i] * ns,
               (unsigned long) filled[i], (int) r.found, (long) r.native_score, (long) (r.found ? s.score : 0),
               (int) s.valid, (int) (r.found && s.anchored), s.query_begin, s.query_end);
        if (columns) {
            putchar('\t');
            for (const auto& c : r.columns) {
                printf("%d:%d,", c.first, c.second);
            }
        }
        putchar('\n');
    }
    return 0;
}

}

int main(int argc, char** argv) {
    const int status = run(argc, argv);
    if (status != 0) {
        fprintf(stderr, "usage: kcmp-harness KERNEL PROBLEMS [--reps N] [--limit N] [--columns]\n");
    }
    return status;
}
