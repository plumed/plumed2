/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2026 The plumed team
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
#include "H5Table.h"
#include "DLLoader.h"
#include "Exception.h"
#include "FileTools.h"
#include "H5TableBackend.h"
#include "Tools.h"
#include "core/ModuleLoader.h"
#include "core/PlumedMain.h"
#include <cmath>
#include <cstdio>
#include <cstring>

namespace PLMD {
namespace h5table {

unsigned tarChecksum(const char* h) {
  unsigned sum=0;
  for(unsigned k=0; k<tarRecord; k++) {
    sum+= (k>=148 && k<156) ? static_cast<unsigned>(' ') : static_cast<unsigned char>(h[k]);
  }
  return sum;
}

static bool getOctal(const char* p,unsigned n,unsigned long long& v) {
  v=0;
  unsigned k=0;
  while(k<n && p[k]==' ') {
    k++;
  }
  const unsigned first=k;
  for(; k<n && p[k]>='0' && p[k]<='7'; k++) {
    v=v*8+(p[k]-'0');
  }
  if(k==first) {
    return false;
  }
  for(; k<n; k++) {
    if(p[k]!=' ' && p[k]!='\0') {
      return false;
    }
  }
  return true;
}

/// a valid ustar header, and the size of its entry
/// (POSIX ustar, pax and GNU formats; the size in octal, or in base 256 as GNU tar writes large sizes)
bool validTarHeader(const char* h,unsigned long long& size) {
  unsigned long long sum=0;
  if(std::memcmp(h+257,"ustar",5)!=0 || !getOctal(h+148,8,sum) || sum!=tarChecksum(h)) {
    return false;
  }
  if(static_cast<unsigned char>(h[124])&0x80) {
    size=0;
    for(unsigned k=125; k<136; k++) {
      if(size>>56) {
        return false;
      }
      size=(size<<8)|static_cast<unsigned char>(h[k]);
    }
    return (static_cast<unsigned char>(h[124])&0x7f)==0;
  }
  return getOctal(h+124,12,size);
}

namespace {

bool hasArchiveExtension(const std::string& path) {
  return Tools::extension(path)=="hpa" ||
         (path.size()>7 && path.compare(path.size()-7,7,".h5.tar")==0);
}

enum class Content {Unknown,HDF5,Archive};

/// what an existing file contains, from its first bytes
Content sniff(const std::string& path) {
  // (opened with fopenUTF8, as all the files that PLUMED opens)
  unique_FILE in(fopenUTF8(path,"rb"));
  if(!in) {
    return Content::Unknown;
  }
  char h[tarRecord]= {};
  const auto n=std::fread(h,1,tarRecord,in.get());
  static const char signature[8]= {'\x89','H','D','F','\r','\n','\x1a','\n'};
  if(n>=8 && std::memcmp(h,signature,8)==0) {
    return Content::HDF5;
  }
  unsigned long long size=0;
  if(n==tarRecord && validTarHeader(h,size)) {
    return Content::Archive;
  }
  return Content::Unknown;
}

}

bool isArchive(const std::string& path) {
  // by content: HDF5 would read an archive as its first member (it looks for its
  // signature also at byte 512), so an archive is recognized before an HDF5 file
  switch(sniff(path)) {
  case Content::Archive:
    return true;
  case Content::HDF5:
    return false;
  default:
    return hasArchiveExtension(path);
  }
}

bool isArchiveName(const std::string& path) {
  return hasArchiveExtension(path);
}

bool isH5(const std::string& path) {
  return Tools::extension(path)=="h5" || hasArchiveExtension(path);
}

bool isTable(const std::string& path) {
  return isH5(path) || sniff(path)!=Content::Unknown;
}

std::string Value::text() const {
  if(type==String) {
    return s;
  }
  if(type==Int) {
    return std::to_string(i);
  }
  if(std::isnan(d)) {
    return "nan";
  }
  if(std::isinf(d)) {
    return d>0 ? "inf" : "-inf";
  }
  char buf[64];
  std::snprintf(buf,sizeof(buf),"%.17g",d);
  return buf;
}

bool Value::operator==(const Value& v) const {
  if(type!=v.type) {
    return false;
  }
  if(type==String) {
    return s==v.s;
  }
  if(type==Int) {
    return i==v.i;
  }
  return d==v.d || (std::isnan(d) && std::isnan(v.d));
}

namespace {
constexpr const char* backendName="hdf5";
constexpr const char* installHint="Install plumed-ext-hdf5 or configure PLUMED with --enable-libhdf5. "
                                  "For static linking, configure with --with-module-placement=hdf5=kernel.";
RegisterBase<BackendOperations>& backendRegister() {
  static RegisterBase<BackendOperations> registry;
  return registry;
}

// Initialize before any thread can load a module with the registration lock held.
[[maybe_unused]] const auto& initializedBackendRegister=backendRegister();

// Destroy exceptions while the backend is still loaded. Even a type declared
// in the kernel can carry extension-owned code or a nested exception.
template<class Function>
decltype(auto) invokeBackend(Function&& function) {
  std::string message;
  try {
    return function();
  } catch(...) {
    message=Tools::concatenateExceptionMessages();
  }
  throw ExceptionError()<<(message.empty() ? "Unknown HDF5 backend error" : message);
}

const BackendOperations& resolveBackend(const std::string& path,DLLoader& loader,bool onDemand,
                                        DLLoader* standalone=nullptr) {
  const auto& registry=backendRegister();
  const auto& handles=loader.getHandles();
  if(!registry.check(handles,backendName) && onDemand) {
    try {
      ModuleLoader::load(backendName,loader);
    } catch(const std::exception& error) {
      std::string detail=error.what();
      if(!detail.empty() && detail.back()!='.') {
        detail+='.';
      }
      plumed_merror("file "+path+": cannot load the hdf5 module: "+detail+" "+installHint);
    }
    plumed_massert(registry.check(handles,backendName),
                   "file "+path+": module hdf5 did not register its table backend");
  }
  if(!registry.check(handles,backendName)) {
    plumed_merror("file "+path+": HDF5 table support requires the hdf5 module. "
                  +std::string(installHint)+" With PLUMED_AUTOLOAD=0, use LOAD MODULE=hdf5 or --load-module=hdf5.");
  }
  const auto& operations=registry.get(handles,backendName);
  auto& owner=standalone ? *standalone : loader;
  const auto* commandLoader=ModuleLoader::Context::loader();
  if(&owner!=&loader || (commandLoader!=&owner && ModuleLoader::Context::hasImages())) {
    bool retained;
    {
      // Temporarily hide the ambient command while checking what this owner
      // already retains. Built-ins and eager modules remain visible.
      const ModuleLoader::Context ownContext(owner);
      const auto& ownedHandles=owner.getHandles();
      retained=registry.check(ownedHandles,backendName) &&
               &registry.get(ownedHandles,backendName)==&operations;
    }
    if(!retained) {
      // Keep the selected image if the file or PlumedMain could outlive
      // the context that supplied it.
      owner.load(registry.getFullPath(handles,backendName));
    }
  }
  return operations;
}
}

BackendRegistration::BackendRegistration(const BackendOperations& operations):
  id(backendRegister().add(backendName,operations,this)) {}

BackendRegistration::~BackendRegistration() {
  backendRegister().remove(id);
}

class Backend {
  struct Standalone {
    ModuleLoader::Lifetime lifetime;
    DLLoader loader;
  };
  std::unique_ptr<Standalone> standalone;
public:
  const BackendOperations& operations;

  Backend(const std::string& path,PlumedMain* plumed,DLLoader* commandLoader=nullptr):
    standalone(!plumed && !commandLoader ? std::make_unique<Standalone>() : nullptr),
    operations(resolve(path,plumed,commandLoader)) {}
private:
  const BackendOperations& resolve(const std::string& path,PlumedMain* plumed,DLLoader* commandLoader) {
    if(plumed) {
      return resolveBackend(path,plumed->dlloader,plumed->autoloadModules);
    }
    if(commandLoader) {
      return resolveBackend(path,*commandLoader,ModuleLoader::onDemand());
    }
    auto& loader=standalone->loader;
    if(auto* client=PlumedMain::actionInputClient()) {
      return resolveBackend(path,client->dlloader,client->autoloadModules,&loader);
    }
    if(!backendRegister().check(loader.getHandles(),backendName)) {
      ModuleLoader::autoload(loader);
    }
    return resolveBackend(path,loader,ModuleLoader::onDemand());
  }
};

struct Writer::Impl {
  Backend backend;
  std::unique_ptr<WriterBackend> writer;

  Impl(const std::string& path,PlumedMain* plumed,DLLoader* commandLoader=nullptr):
    backend(path,plumed,commandLoader) {}
};

Writer::Writer(const std::string& path,bool append,std::size_t batch,DLLoader* commandLoader):
  impl(std::make_unique<Impl>(path,nullptr,commandLoader)) {
  open(path,append,batch);
}

Writer::Writer(const std::string& path,PlumedMain* plumed,DLLoader* commandLoader):
  impl(std::make_unique<Impl>(path,plumed,commandLoader)) {}

Writer::~Writer() = default;

void Writer::open(const std::string& path,bool append,std::size_t batch) {
  plumed_assert(!isOpen());
  impl->writer=invokeBackend([&] { return impl->backend.operations.writer(path,append,batch); });
}

bool Writer::isOpen() const {
  return bool(impl->writer);
}

void Writer::close() {
  impl->writer.reset();
}

void Writer::addRow(const std::vector<Field>& row,const std::vector<Field>& constants) {
  invokeBackend([&] { impl->writer->addRow(row,constants); });
}

void Writer::flush() {
  invokeBackend([&] { impl->writer->flush(); });
}

struct Reader::Impl {
  Backend backend;
  std::unique_ptr<ReaderBackend> reader;
  Impl(const std::string& path,PlumedMain* plumed,DLLoader* commandLoader=nullptr):
    backend(path,plumed,commandLoader), reader(invokeBackend([&] {
    return backend.operations.reader(path);
  })) {}
};

Reader::Reader(const std::string& path,PlumedMain* plumed,DLLoader* commandLoader):
  impl(std::make_unique<Impl>(path,plumed,commandLoader)) {}

Reader::~Reader() = default;

bool Reader::getline(std::string& line) {
  return invokeBackend([&] { return impl->reader->getline(line); });
}

void copy(const std::string& input,const std::string& output,std::size_t batch,DLLoader* commandLoader) {
  const Backend backend(input,nullptr,commandLoader);
  invokeBackend([&] { backend.operations.copy(input,output,batch); });
}

unsigned long long trimArchive(const std::string& path,double tcut,const std::string& backup,
                               bool& hasTime,bool& increasing,PlumedMain* plumed) {
  const Backend backend(path,plumed);
  return invokeBackend([&] { return backend.operations.trimArchive(path,tcut,backup,hasTime,increasing); });
}

}
}
