/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2011-2026 The plumed team
   (see the PEOPLE file at the root of the distribution for a list of names)

   See http://www.plumed.org for more information.

   This file is part of plumed, version 2.

   plumed is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   plumed is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#ifndef __PLUMED_tools_MergeVectorTools_h
#define __PLUMED_tools_MergeVectorTools_h

#include <algorithm>
#include <array>
#include <cstddef>
#include <type_traits>
#include <utility>
#include <vector>

namespace PLMD {

namespace mergeVectorTools {

namespace detail {

/// The unconsumed portion of one input range.
template<class C>
class HeapEntry {
  typename C::const_iterator fwdIt,endIt;

public:
  HeapEntry()=default;
  explicit HeapEntry(C const& v) : fwdIt(v.begin()), endIt(v.end()) {}
  /// check if this vector still contains something to be pushed
  bool empty() const {
    return fwdIt == endIt;
  }
  // TODO: revert "typename C::value_type" to "auto": nvc++ and icpc seems to do not deduce automatically the return type
  const typename C::value_type & top() const {
    return *fwdIt;
  }
  /// The heap selects the highest element.
  /// we here (counterintuitively) define < as >
  bool operator< (HeapEntry const& rhs) const {
    return top() > rhs.top();
  }
  void next() {
    ++fwdIt;
  }
};

template<class Entry, class AddEntries, class Merge>
static bool mergeOnStack(std::size_t size, AddEntries addEntries, Merge merge, std::true_type) {
  constexpr std::size_t capacity=32;
  if(size>capacity) {
    return false;
  }
  std::array<Entry,capacity> heap;
  std::size_t used=0;
  addEntries([&](Entry entry) {
    heap[used++]=std::move(entry);
  });
  merge(heap.data(),used);
  return true;
}

// The vector path also supports ranges whose iterators cannot be default constructed.
template<class Entry, class AddEntries, class Merge>
static bool mergeOnStack(std::size_t, AddEntries, Merge, std::false_type) {
  return false;
}

}

/// Merge sorted vectors.
/// Takes a vector of pointers to containers and merge them.
/// Containers should be already sorted.
/// The content is appended to the result vector.
/// Uses pairwise merging for a few inputs and a heap otherwise.
template<class C>
static void mergeSortedVectors(const C* const* vecs, std::size_t size, std::vector<typename C::value_type> & result) {

  using Entry=detail::HeapEntry<C>;

  // preprocessing
  {
    std::size_t maxsize=0;
    for(std::size_t i=0; i<size; i++) {
      // find the largest
      maxsize=std::max(maxsize,vecs[i]->size());
    }
    // this is just to decrease the number of reallocations on push_back
    result.reserve(maxsize);
    // if vectors are empty we are done
    if(maxsize==0) {
      return;
    }
  }

  // A few vectors (e.g. the same large group requested by a few actions) are merged two at a time,
  // which is much faster than the heap below. The cost grows with the number of vectors, so many
  // vectors (e.g. many actions with a few atoms each) use the heap.
  constexpr std::size_t maxPairwise=8;
  if(size<=maxPairwise) {
    using T=typename C::value_type;
    // acc holds the elements merged so far, sorted and without repetitions
    std::vector<T> acc,tmp;
    for(std::size_t i=0; i<size; i++) {
      tmp.clear();
      tmp.reserve(acc.size()+vecs[i]->size());
      auto a=acc.cbegin();
      const auto aend=acc.cend();
      auto b=vecs[i]->begin();
      const auto bend=vecs[i]->end();
      auto push=[&tmp](const T& val) {
        if(tmp.empty() || val > tmp.back()) {
          tmp.push_back(val);
        }
      };
      while(a!=aend && b!=bend) {
        if(*b < *a) {
          push(*b);
          ++b;
        } else {
          push(*a);
          ++a;
        }
      }
      for(; a!=aend; ++a) {
        push(*a);
      }
      for(; b!=bend; ++b) {
        push(*b);
      }
      acc.swap(tmp);
    }
    result.insert(result.end(),acc.begin(),acc.end());
    return;
  }

  const auto addEntries=[&](auto append) {
    for(std::size_t i=0; i<size; i++) {
      if(!vecs[i]->empty()) {
        append(Entry(*vecs[i]));
      }
    }
  };
  const auto mergeHeap=[&](Entry* begin, std::size_t used) {
    if(used==0) {
      return;
    }
    Entry* end=begin+used;
    std::make_heap(begin,end);

    // Append the first element unconditionally: the existing prefix is unrelated.
    std::pop_heap(begin,end);
    auto& first=end[-1];
    result.push_back(first.top());
    first.next();
    if(first.empty()) {
      --end;
    } else {
      std::push_heap(begin,end);
    }

    while(begin!=end) {
      std::pop_heap(begin,end);
      auto& entry=end[-1];
      const auto val=entry.top();
      if(val>result.back()) {
        result.push_back(val);
      }
      entry.next();
      if(entry.empty()) {
        --end;
      } else {
        std::push_heap(begin,end);
      }
    }
  };
  if(!detail::mergeOnStack<Entry>(size,addEntries,mergeHeap,std::is_default_constructible<Entry> {})) {
    std::vector<Entry> heap;
    heap.reserve(size);
    addEntries([&](Entry entry) {
      heap.push_back(std::move(entry));
    });
    mergeHeap(heap.data(),heap.size());
  }
}

template<typename T, typename = void>
struct has_size_and_data : std::false_type {};

template<typename T>
struct has_size_and_data<T, std::void_t<decltype(std::declval<T>().size()), decltype(std::declval<T>().data())>> : std::true_type {};

template<class C, class D>
auto mergeSortedVectors(C& vecs, std::vector<D> & result) -> typename std::enable_if<has_size_and_data<C>::value, void>::type {
  mergeSortedVectors(vecs.data(),vecs.size(),result);
}

}
}

#endif

