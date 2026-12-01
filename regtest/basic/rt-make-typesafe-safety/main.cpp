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
  // PlumedHandle can forward this raw address to a kernel with typed reads.
  require(*static_cast<const T*>(p.getRaw())==value);
  PLMD::TypesafePtr moved(std::move(p));
  require(moved.get<T>()==value);
  require(*static_cast<const T*>(moved.getRaw())==value);
  p=std::move(moved);
  require(p.get<T>()==value);
  require(*static_cast<const T*>(p.getRaw())==value);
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
  PLMD::TypesafePtr value(source);
  bool scalarAccepted=true;
  try {
    require(value.get<int>()==17);
  } catch(const PLMD::ExceptionTypeError&) {
    scalarAccepted=false;
  }
  require(scalarAccepted==(std::is_same<Source,int>::value ||
                           std::is_convertible<Source,const int*>::value));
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
  const auto limit=std::numeric_limits<std::size_t>::max();
  const std::size_t hugeShape[]= {limit/2+1,2,0};
  PLMD::TypesafePtr huge(&value,0,hugeShape);
  require(huge.getNelem()==limit);
  const std::size_t unknownRows[]= {limit,3,0};
  PLMD::TypesafePtr unknown(&value,0,unknownRows);
  require(unknown.getNelem()==limit);
  require(unknown.get<int*>({2,3})==&value);
  PLMD::TypesafePtr small(&value,1);
  bool overflowRejected=false;
  try {
    small.get<int*>({limit/2+1,2});
  } catch(const PLMD::ExceptionTypeError&) {
    overflowRejected=true;
  }
  require(overflowRejected);
  // Signed -1 still means unlimited, rather than an invalid dimension.
  require(unknown.get<int*>({-1,3})==&value);
  struct StoredObject {
    std::string value;
  } object {std::string(128,'x')};
  PLMD::TypesafePtr opaque(&object);
  const auto copied=opaque.get<StoredObject>();
  require(copied.value==object.value && copied.value.data()!=object.value.data());
  require(PLMD::TypesafePtr(17).get<const int>()==17);
  scalar<char>(static_cast<char>(17));
  scalar<signed char>(static_cast<signed char>(17));
  scalar<unsigned char>(static_cast<unsigned char>(17));
  scalar<short>(static_cast<short>(17));
  scalar<unsigned short>(static_cast<unsigned short>(17));
  scalar<unsigned int>(static_cast<unsigned int>(17));
  scalar<long>(static_cast<long>(17));
  scalar<unsigned long>(static_cast<unsigned long>(17));
  scalar<long long>(static_cast<long long>(17));
  scalar<unsigned long long>(static_cast<unsigned long long>(17));
  scalar<float>(static_cast<float>(17));
  scalar<int>(17);
  scalar<double>(1.25);
  scalar<long double>(1.25L);
  std::ofstream("output") << "OK\n";
}
