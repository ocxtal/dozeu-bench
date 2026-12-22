// Verify the actual retained seed graph using upstream vg's path verifier.
// This checks every original GBWT walk, including both orientations, through
// the original-to-duplicate node mapping; it does not regenerate the graph.
#include "phase_unfolder.hpp"
#include "io/register_libvg_io.hpp"
#include <vg/io/vpkg.hpp>
#include <omp.h>
#include <iostream>

int main(int argc, char** argv) {
    if (argc != 5) {
        std::cerr << "Usage: verify-hprc2-haplotypes original_graph GBWT seed_graph node_mapping\n";
        return 2;
    }
    omp_set_num_threads(8);
    if (!vg::io::register_libvg_io()) return 3;
    auto original = vg::io::VPKG::load_one<handlegraph::PathHandleGraph>(argv[1]);
    auto haplotypes = vg::io::VPKG::load_one<gbwt::GBWT>(argv[2]);
    auto seed = vg::io::VPKG::load_one<handlegraph::MutableHandleGraph>(argv[3]);
    if (!original || !haplotypes || !seed) return 4;
    vg::PhaseUnfolder verifier(*original, *haplotypes, original->max_node_id() + 1);
    verifier.read_mapping(argv[4]);
    auto failures = verifier.verify_paths(*seed, true);
    std::cout << "{\"reference_paths\":" << original->get_path_count()
              << ",\"gbwt_walks\":" << haplotypes->sequences()
              << ",\"failed_paths\":" << failures << "}\n";
    return failures ? 1 : 0;
}
