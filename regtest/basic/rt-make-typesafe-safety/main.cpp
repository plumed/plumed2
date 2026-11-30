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

template<class Destination, class Source> static void conversion(Source source) {
  PLMD::TypesafePtr p(source);
  bool accepted=true;
  try {
    p.get<Destination>();
  } catch(const PLMD::ExceptionTypeError&) {
    accepted=false;
  }
  require(accepted==std::is_convertible<Source,Destination>::value);
}

template<class Source> static void pointerMatrix(Source source) {
  conversion<int*>(source);
  conversion<const int*>(source);
  conversion<int**>(source);
  conversion<int*const*>(source);
  conversion<const int**>(source);
  conversion<const int*const*>(source);
}

int main() {
  int value=17;
  int* pointer=&value;
  const int* constPointer=&value;
  int*const fixedPointer=&value;
  const int*const fixedConstPointer=&value;
  pointerMatrix(value);
  pointerMatrix(&value);
  pointerMatrix(static_cast<const int*>(&value));
  pointerMatrix(&pointer);
  pointerMatrix(&fixedPointer);
  pointerMatrix(&constPointer);
  pointerMatrix(&fixedConstPointer);
  scalar<int>(17);
  scalar<double>(1.25);
  scalar<long double>(1.25L);
  std::ofstream("output") << "OK\n";
}
