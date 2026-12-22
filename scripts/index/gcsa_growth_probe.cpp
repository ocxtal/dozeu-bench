// Use upstream GCSA2 preprocessing and pruning, but count a doubling step
// before writing it. The predicted path/rank byte count is exact for extend().
#include <gcsa/path_graph.h>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <vector>
using namespace gcsa;
struct Forecast { size_type paths=0, ranks=0, max_file_bytes=0; };
struct FromGroup { node_type from; size_type count=0, ranks=0; };
struct GroupGetter { static size_type get(const FromGroup& group) { return group.from; } };
Forecast forecast(const PathGraph& graph) {
 Forecast result;
 for(size_type file=0;file<graph.files();file++) {
  std::vector<PathNode> paths(graph.path_counts[file]);
  std::ifstream input(graph.path_names[file], std::ios::binary);
  if(!DiskIO::read(input,paths.data(),paths.size()))throw std::runtime_error("Cannot read path file");
  parallelQuickSort(paths.begin(),paths.end(),PathFromComparator());
  // Index distinct endpoint groups. A multiset predecessor/successor query
  // may linearly scan duplicate entries in its Elias-Fano bucket; querying
  // only distinct positions removes that multiplicity from forecast time.
  size_type group_count=0;
  for(size_t i=0;i<paths.size();i++)if(i==0||paths[i].from!=paths[i-1].from)group_count++;
  std::vector<FromGroup> groups;groups.reserve(group_count);
  for(const auto& path:paths) {
   if(groups.empty()||groups.back().from!=path.from)groups.push_back(FromGroup{path.from});
   groups.back().count++;groups.back().ranks+=path.ranks();
  }
  ValueIndex<FromGroup,GroupGetter> index(groups);
  size_type count=0,ranks=0;
  #pragma omp parallel for reduction(+:count,ranks) schedule(static)
  for(size_t i=0;i<paths.size();i++) {
   const auto& path=paths[i];
   if(path.sorted()) { count++;ranks+=path.ranks(); }
   else {
    size_type next=index.find(path.to);
    if(next>=groups.size())continue;
    const auto& group=groups[next];
    count+=group.count;ranks+=group.count*path.order()+group.ranks;
   }
  }
  size_type bytes=count*sizeof(PathNode)+ranks*sizeof(PathNode::rank_type);
  result.paths+=count;result.ranks+=ranks;result.max_file_bytes=std::max(result.max_file_bytes,bytes);
 }
 return result;
}
int main(int argc,char**argv) {
 omp_set_num_threads(8);
 if(argc==5 && std::string(argv[1])=="--count-files") {
  PathGraph graph(argv[2],argv[3]);graph.order=std::stoull(argv[4]);
  auto predicted=forecast(graph);
  size_type bytes=predicted.paths*sizeof(PathNode)+predicted.ranks*sizeof(PathNode::rank_type);
  std::cout<<"{\"step\":4,\"from_length\":"<<graph.k()<<",\"to_length\":"<<2*graph.k()
           <<",\"input_paths_after_prune\":"<<graph.size()<<",\"input_bytes_after_prune\":"<<graph.bytes()
           <<",\"predicted_next_paths\":"<<predicted.paths<<",\"predicted_next_ranks\":"<<predicted.ranks
           <<",\"predicted_next_bytes\":"<<bytes<<",\"largest_next_file_bytes\":"<<predicted.max_file_bytes
           <<",\"predicted_old_and_new_disk_bytes\":"<<graph.bytes()+bytes<<",\"will_extend\":false}"<<std::endl;
  return 0;
 }
 if(argc!=6) { std::cerr<<"Usage: gcsa-growth-probe input_file temp_dir maximum_extensions max_file_GiB disk_GiB\n";return 2; }
 Verbosity::set(Verbosity::EXTENDED);
 TempFile::setDirectory(argv[2]);
 size_type extensions=std::stoull(argv[3]),limit=std::stoull(argv[4])*GIGABYTE;
 ConstructionParameters parameters;parameters.setLimit(std::stoull(argv[5]));
 std::vector<std::string> inputs{argv[1]};InputGraph input(inputs,true,parameters);
 std::vector<key_type> keys;input.readKeys(keys);LCP lcp(keys,input.k());
 sdsl::int_vector<0> labels(keys.size(),0,bit_length(Key::label(keys.back())));
 for(size_type i=0;i<keys.size();i++)labels[i]=Key::label(keys[i]);
 sdsl::util::clear(keys);
 PathGraph graph(input,labels);sdsl::util::clear(labels);
 for(size_type step=1;step<=extensions+1;step++) {
  graph.prune(lcp,parameters.getLimitBytes()-graph.bytes());
  auto predicted=forecast(graph);
  size_type next_bytes=predicted.paths*sizeof(PathNode)+predicted.ranks*sizeof(PathNode::rank_type);
  bool extend=step<=extensions && predicted.max_file_bytes<=limit && graph.bytes()+next_bytes<=parameters.getLimitBytes();
  std::cout<<"{\"step\":"<<step<<",\"from_length\":"<<graph.k()<<",\"to_length\":"<<2*graph.k()
           <<",\"input_paths_after_prune\":"<<graph.size()<<",\"input_bytes_after_prune\":"<<graph.bytes()
           <<",\"predicted_next_paths\":"<<predicted.paths<<",\"predicted_next_ranks\":"<<predicted.ranks
           <<",\"predicted_next_bytes\":"<<next_bytes<<",\"largest_next_file_bytes\":"<<predicted.max_file_bytes
           <<",\"predicted_old_and_new_disk_bytes\":"<<graph.bytes()+next_bytes
           <<",\"will_extend\":"<<(extend?"true":"false")<<"}"<<std::endl;
  if(!extend)break;
  graph.extend(parameters.getLimitBytes()-graph.bytes(),limit);
  // Compare the previous forecast against the upstream algorithm's actual result.
  if(graph.size()!=predicted.paths || graph.ranks()!=predicted.ranks)throw std::runtime_error("Forecast disagrees with upstream extend");
 }
 return 0;
}
