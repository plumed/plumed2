#include "plumed/tools/TypesafePtr.h"
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <utility>

static void require(bool condition) {
  if(!condition) {
    throw std::runtime_error("TypesafePtr safety regression");
  }
}

template<class T> static void scalar(T value) {
  PLMD::TypesafePtr p(value);
  require(p.get<T>()==value);
  PLMD::TypesafePtr moved(std::move(p));
  require(moved.get<T>()==value);
  p=std::move(moved);
  require(p.get<T>()==value);
  // Older wrappers and the C API can supply unaligned byte storage by value.
  char bytes[sizeof(T)+1];
  std::memcpy(bytes+1,&value,sizeof(T));
  PLMD::TypesafePtr legacy(bytes+1,1,nullptr,p.getFlags());
  require(legacy.get<T>()==value);
}

int main() {
  scalar<int>(17);
  scalar<double>(1.25);
  scalar<long double>(1.25L);
  std::ofstream("output") << "OK\n";
}
