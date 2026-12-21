#include "plumed/tools/AtomNumber.h"
#include "plumed/tools/MergeVectorTools.h"
#include <algorithm>
#include <cstddef>
#include <fstream>
#include <random>
#include <stdexcept>
#include <vector>

using namespace PLMD;

// A container whose const iterator cannot be default constructed.
class Range {
  std::vector<int> data{1,1,3};
public:
  using value_type=int;
  class const_iterator {
    const int* ptr;
  public:
    explicit const_iterator(const int* p): ptr(p) {}
    const int& operator*() const {
      return *ptr;
    }
    void operator++() {
      ++ptr;
    }
    bool operator==(const_iterator other) const {
      return ptr==other.ptr;
    }
    bool operator!=(const_iterator other) const {
      return !(*this==other);
    }
  };
  const_iterator begin() const {
    return const_iterator(data.data());
  }
  const_iterator end() const {
    return const_iterator(data.data()+data.size());
  }
  bool empty() const {
    return data.empty();
  }
  std::size_t size() const {
    return data.size();
  }
};

template<class T, class ToAtom>
void checkCases(ToAtom atom) {
  std::mt19937 rng(2929);
  for(std::size_t count : {
        0,1,2,7,8,9,31,32,33,64,200
      }) {
    for(int pattern=0; pattern<7; ++pattern) {
      std::vector<std::vector<T>> lists(count);
      std::vector<const std::vector<T>*> inputs;
      for(std::size_t i=0; i<count; ++i) {
        auto& list=lists[i];
        std::size_t n=0;
        if(pattern==1) {
          n=5; // identical
        } else if(pattern==2) {
          n=i%23; // nested, including empty ranges
        } else if(pattern==3) {
          n=7; // disjoint interleaved ranges
        } else if(pattern==4) {
          n=i==count/2 ? 2000 : 1;
        } else if(pattern>=5) {
          n=rng()%25;
        }
        for(std::size_t j=0; j<n; ++j) {
          const unsigned value=pattern==3 ? j*count+i : j/2;
          list.push_back(atom(pattern>=5 ? rng()%31 : value));
        }
        std::sort(list.begin(),list.end());
        inputs.push_back(pattern==6 && i%3==1 ? &lists[0] : &list);
      }
      std::vector<T> expected;
      for(const auto* input : inputs) {
        expected.insert(expected.end(),input->begin(),input->end());
      }
      std::sort(expected.begin(),expected.end());
      expected.erase(std::unique(expected.begin(),expected.end()),expected.end());
      // Duplicates in the prefix and comparisons between prefix and suffix do not matter.
      const std::vector<T> prefix= {atom(9000),atom(0),atom(9000)};
      auto result=prefix;
      mergeVectorTools::mergeSortedVectors(inputs,result);
      expected.insert(expected.begin(),prefix.begin(),prefix.end());
      if(result!=expected) {
        throw std::runtime_error("merged suffix or existing prefix differs from the reference");
      }
    }
  }
}

int main() {
  checkCases<int>([](unsigned n) {
    return static_cast<int>(n);
  });
  checkCases<AtomNumber>([](unsigned n) {
    return AtomNumber::index(n);
  });
  const Range range;
  std::vector<const Range*> ranges(9,&range);
  std::vector<int> result;
  mergeVectorTools::mergeSortedVectors(ranges,result);
  if(result!=std::vector<int> {1,3}) {
    throw std::runtime_error("merge failed with a non-default-constructible iterator");
  }
  std::ofstream("output") << "all merged suffixes match\n";
}
