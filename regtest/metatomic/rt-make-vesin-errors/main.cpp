#include "plumed/metatomic/vesin.h"
#include <atomic>
#include <thread>
#include <vector>
#include <cstdio>
#include <fstream>
using namespace PLMD::metatomic::vesin;
int main() {
  std::atomic<int> errors{0};
  std::vector<std::thread> threads;
  for(int i=0; i<8; ++i) {
    threads.emplace_back([&] {
      double positions[2][3]={{0,0,0},{0.1,0,0}},box[3][3]={{1,0,0},{0,1,0},{0,0,1}};
      bool periodic[3]={};
      const double singular[3][3]={};
      const bool all_periodic[3]={true,true,true};
      VesinNeighborList list{};
      VesinOptions options{};
      options.cutoff=0.2;
      std::string first,second;
      for(int k=0; k<100; ++k) {
        if(plumed_vesin_neighbors(positions,2,box,periodic, {VesinCPU,0},options,&list,&first)!=0 || list.length!=1) {
          ++errors;
        }
        vesin_free(&list);
        if(plumed_vesin_neighbors(positions,2,singular,all_periodic, {VesinCPU,0},options,&list,&first)==0 || first.find("invertible")==std::string::npos) {
          ++errors;
        }
        if(plumed_vesin_neighbors(nullptr,2,box,periodic, {VesinCPU,0},options,&list,&second)==0 || second.find("points")==std::string::npos || first.find("invertible")==std::string::npos) {
          ++errors;
        }
        vesin_free(&list);
      }
    });
  }
  for(auto& thread:threads) {
    thread.join();
  }
  if(errors.load()) {
    return 1;
  }
  std::ofstream("output")<<"Caller-owned vesin error strings and concurrent neighbor lists passed\n";
}
