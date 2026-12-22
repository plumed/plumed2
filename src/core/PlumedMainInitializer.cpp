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
#include "PlumedMainInitializer.h"
#include "PlumedMain.h"
#include "RegisterBase.h"
#include "tools/Exception.h"
#include "lepton/Exception.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#if defined __PLUMED_HAS_DLOPEN
#include <dlfcn.h>
#endif
#include <exception>
#include <stdexcept>
#include <ios>
#include <new>
#include <typeinfo>
#include <system_error>
#include <future>
#include <memory>
#include <functional>
#include <regex>
#include <any>
#include <variant>
#include <optional>
#include <filesystem>
#include "tools/TypesafePtr.h"
#include "tools/Log.h"
#include "tools/Tools.h"

static bool getenvTypesafeDebug() noexcept {
  static const auto* res=std::getenv("PLUMED_TYPESAFE_DEBUG");
  return res;
}

// cppcheck-suppress passedByValue
static void typesafeDebug(const char*key,plumed_safeptr_x safe) noexcept {
  std::fprintf(stderr,"+++ PLUMED_TYPESAFE_DEBUG %s %p %zu",key,safe.ptr,safe.nelem);
  const size_t* shape=safe.shape;
  if(shape) {
    std::fprintf(stderr," (");
    while(*shape!=0) {
      std::fprintf(stderr," %zu",*shape);
      shape++;
    }
    std::fprintf(stderr," )");
  }
  std::fprintf(stderr," %zx %p\n",safe.flags,safe.opt);
}

extern "C" unsigned plumed_plumedmain_create_reference(void*plumed) {
  plumed_massert(plumed,"trying to create a reference to a plumed object which is not initialized");
  auto p=static_cast<PLMD::PlumedMain*>(plumed);
  return p->increaseReferenceCounter();
}

extern "C" unsigned plumed_plumedmain_delete_reference(void*plumed) {
  plumed_massert(plumed,"trying to delete a reference to a plumed object which is not initialized");
  auto p=static_cast<PLMD::PlumedMain*>(plumed);
  return p->decreaseReferenceCounter();
}

extern "C" unsigned plumed_plumedmain_use_count(void*plumed) {
  plumed_massert(plumed,"trying to delete a reference to a plumed object which is not initialized");
  auto p=static_cast<PLMD::PlumedMain*>(plumed);
  return p->useCountReferenceCounter();
}

extern "C" void plumed_plumedmain_cmd(void*plumed,const char*key,const void*val) {
  plumed_massert(plumed,"trying to use a plumed object which is not initialized");
  auto p=static_cast<PLMD::PlumedMain*>(plumed);
  p->cmd(key,PLMD::TypesafePtr::unchecked(val));
}

extern "C" {
  static void plumed_plumedmain_cmd_safe(void*plumed,const char*key,plumed_safeptr_x safe) {
    plumed_massert(plumed,"trying to use a plumed object which is not initialized");
    auto p=static_cast<PLMD::PlumedMain*>(plumed);
    if(getenvTypesafeDebug()) {
      typesafeDebug(key,safe);
    }
    p->cmd(key,PLMD::TypesafePtr::fromSafePtr(&safe));
  }
}

/// Internal tool
/// Throws the currently managed exception and call the nothrow handler.
/// If nested is not null, it is passed and then gets populated with a pointer that should
/// be called on the nested exception
/// If msg is not null, it overrides the message. Can be used to build a concatenated message.
static void translate_current(plumed_nothrow_handler_x nothrow,void**nested=nullptr,const char*msg=nullptr) {
  const void* opt[11]= {"n",nested,nullptr,nullptr,nullptr,nullptr,nullptr,nullptr,nullptr,nullptr,nullptr};
  try {
    // this function needs to be called while catching an exception
    // cppcheck-suppress rethrowNoCurrentException
    throw;
  } catch(const PLMD::ExceptionRegisterError & e) {
    opt[2]="k";
    opt[3]=e.getMissingKey().c_str();
    nothrow.handler(nothrow.ptr,20400,msg ? msg : e.what(),opt);
  } catch(const PLMD::ExceptionTypeError & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,20300,msg,opt);
  } catch(const PLMD::ExceptionError & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,20200,msg,opt);
  } catch(const PLMD::ExceptionDebug & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,20100,msg,opt);
  } catch(const PLMD::Exception & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,20000,msg,opt);
  } catch(const PLMD::lepton::Exception & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,19900,msg,opt);
    // 11000 to 12000 are "bad exceptions". message will be copied without new allocations
  } catch(const std::bad_variant_access & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,11700,msg,opt);
  } catch(const std::bad_optional_access & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,11600,msg,opt);
  } catch(const std::bad_exception & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,11500,msg,opt);
  } catch(const std::bad_array_new_length & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,11410,msg,opt);
  } catch(const std::bad_alloc & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,11400,msg,opt);
  } catch(const std::bad_function_call & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,11300,msg,opt);
  } catch(const std::bad_weak_ptr & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,11200,msg,opt);
  } catch(const std::bad_any_cast & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,11150,msg,opt);
  } catch(const std::bad_cast & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,11100,msg,opt);
  } catch(const std::bad_typeid & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,11000,msg,opt);
  } catch(const std::regex_error & e) {
    if(!msg) {
      msg=e.what();
    }
    if(e.code()==std::regex_constants::error_collate) {
      nothrow.handler(nothrow.ptr,10240,msg,opt);
    } else if(e.code()==std::regex_constants::error_ctype) {
      nothrow.handler(nothrow.ptr,10241,msg,opt);
    } else if(e.code()==std::regex_constants::error_escape) {
      nothrow.handler(nothrow.ptr,10242,msg,opt);
    } else if(e.code()==std::regex_constants::error_backref) {
      nothrow.handler(nothrow.ptr,10243,msg,opt);
    } else if(e.code()==std::regex_constants::error_brack) {
      nothrow.handler(nothrow.ptr,10244,msg,opt);
    } else if(e.code()==std::regex_constants::error_paren) {
      nothrow.handler(nothrow.ptr,10245,msg,opt);
    } else if(e.code()==std::regex_constants::error_brace) {
      nothrow.handler(nothrow.ptr,10246,msg,opt);
    } else if(e.code()==std::regex_constants::error_badbrace) {
      nothrow.handler(nothrow.ptr,10247,msg,opt);
    } else if(e.code()==std::regex_constants::error_range) {
      nothrow.handler(nothrow.ptr,10248,msg,opt);
    } else if(e.code()==std::regex_constants::error_space) {
      nothrow.handler(nothrow.ptr,10249,msg,opt);
    } else if(e.code()==std::regex_constants::error_badrepeat) {
      nothrow.handler(nothrow.ptr,10250,msg,opt);
    } else if(e.code()==std::regex_constants::error_complexity) {
      nothrow.handler(nothrow.ptr,10251,msg,opt);
    } else if(e.code()==std::regex_constants::error_stack) {
      nothrow.handler(nothrow.ptr,10252,msg,opt);
    }
    // fallback to generic runtime_error
    else {
      nothrow.handler(nothrow.ptr,10200,msg,opt);
    }
  } catch(const std::filesystem::filesystem_error & e) {
    if(!msg) {
      msg=e.what();
    }
    int value=e.code().value();

    opt[2]="c"; // "c" passes the error code.
    opt[3]=&value;

    opt[4]="C"; // "C" passes the error category
    int generic_category=1;
    int system_category=2;
    int iostream_category=3;
    int future_category=4;
    if(e.code().category()==std::generic_category()) {
      opt[5]=&generic_category;
    } else if(e.code().category()==std::system_category()) {
      opt[5]=&system_category;
    } else if(e.code().category()==std::iostream_category()) {
      opt[5]=&iostream_category;
    } else if(e.code().category()==std::future_category()) {
      opt[5]=&future_category;
    } else {
      opt[5]=nullptr;
    }

    // local class, just needed to propely pass path information
    // path is stored as a span of bytes.
    // in theory, could be wchar type (on Windows, not tested),
    // so we explicitly store the number of bytes
    struct Path {
      std::size_t numbytes=0;
      const void* ptr=nullptr;
      Path(const std::filesystem::path & path):
        numbytes(sizeof(std::filesystem::path::value_type)*path.native().length()),
        ptr(path.c_str())
      {}
      Path() = default;
    };

    opt[6]="p"; // path1
    Path path1; // declared here since it should survive till the end of this function
    if(!e.path1().empty()) {
      path1=Path(e.path1());
      opt[7]=&path1;
    }

    opt[8]="q"; // path2
    Path path2; // declared here since it should survive till the end of this function
    if(!e.path2().empty()) {
      path2=Path(e.path2());
      opt[9]=&path2;
    }

    nothrow.handler(nothrow.ptr,10229,msg,opt);
  } catch(const std::ios_base::failure & e) {
    if(!msg) {
      msg=e.what();
    }
    int value=e.code().value();
    opt[2]="c"; // "c" passes the error code.
    opt[3]=&value;
    if(e.code().category()==std::generic_category()) {
      nothrow.handler(nothrow.ptr,10230,msg,opt);
    } else if(e.code().category()==std::system_category()) {
      nothrow.handler(nothrow.ptr,10231,msg,opt);
    } else if(e.code().category()==std::iostream_category()) {
      nothrow.handler(nothrow.ptr,10232,msg,opt);
    } else if(e.code().category()==std::future_category()) {
      nothrow.handler(nothrow.ptr,10233,msg,opt);
    } else
      // 10239 represents std::ios_base::failure with default constructur
    {
      nothrow.handler(nothrow.ptr,10239,msg,opt);
    }
  } catch(const std::system_error & e) {
    if(!msg) {
      msg=e.what();
    }
    int value=e.code().value();
    opt[2]="c"; // "c" passes the error code.
    opt[3]=&value;
    if(e.code().category()==std::generic_category()) {
      nothrow.handler(nothrow.ptr,10220,msg,opt);
    } else if(e.code().category()==std::system_category()) {
      nothrow.handler(nothrow.ptr,10221,msg,opt);
    } else if(e.code().category()==std::iostream_category()) {
      nothrow.handler(nothrow.ptr,10222,msg,opt);
    } else if(e.code().category()==std::future_category()) {
      nothrow.handler(nothrow.ptr,10223,msg,opt);
    }
    // fallback to generic runtime_error
    else {
      nothrow.handler(nothrow.ptr,10200,msg,opt);
    }
  } catch(const std::underflow_error &e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,10215,msg,opt);
  } catch(const std::overflow_error &e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,10210,msg,opt);
  } catch(const std::range_error &e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,10205,msg,opt);
  } catch(const std::runtime_error & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,10200,msg,opt);
  } catch(const std::future_error & e) {
    if(!msg) {
      msg=e.what();
    }
    if(e.code()==std::make_error_code(std::future_errc::broken_promise)) {
      nothrow.handler(nothrow.ptr,10125,msg,opt);
    } else if(e.code()==std::make_error_code(std::future_errc::future_already_retrieved)) {
      nothrow.handler(nothrow.ptr,10126,msg,opt);
    } else if(e.code()==std::make_error_code(std::future_errc::promise_already_satisfied)) {
      nothrow.handler(nothrow.ptr,10127,msg,opt);
    } else if(e.code()==std::make_error_code(std::future_errc::no_state)) {
      nothrow.handler(nothrow.ptr,10128,msg,opt);
    }
    // fallback to generic logic_error
    else {
      nothrow.handler(nothrow.ptr,10100,msg,opt);
    }
  } catch(const std::out_of_range & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,10120,msg,opt);
  } catch(const std::length_error & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,10115,msg,opt);
  } catch(const std::domain_error & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,10110,msg,opt);
  } catch(const std::invalid_argument & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,10105,msg,opt);
  } catch(const std::logic_error & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,10100,msg,opt);
    // generic exception. message will be copied without new allocations
    // reports all non caught exceptions that are derived from std::exception
    // for instance, boost exceptions would end up here
  } catch(const std::exception & e) {
    if(!msg) {
      msg=e.what();
    }
    nothrow.handler(nothrow.ptr,10000,msg,opt);
  } catch(const char* m) {
    if(!msg) {
      msg=m ? m : "";
    }
    nothrow.handler(nothrow.ptr,10000,msg,opt);
  } catch(const std::string & s) {
    if(!msg) {
      msg=s.c_str();
    }
    nothrow.handler(nothrow.ptr,10000,msg,opt);
  } catch (...) {
    // if exception cannot be translated, we add a bad_exception to the stack
    nothrow.handler(nothrow.ptr,11500,"plumed could not translate exception",opt);
  }
}

static void translate_nested(plumed_nothrow_handler_x nothrow) {
  try {
    throw;
  } catch (const std::nested_exception & e) {
    if(!e.nested_ptr()) {
      translate_current(nothrow);
      return;
    }
// If this exception has a nested one:
    auto nothrow_nested=nothrow;
    nothrow_nested.ptr=nullptr;
// translate the current exception asking the wrapper to allocate a new exception
    translate_current(nothrow,&nothrow_nested.ptr);
// if the wrapper cannot allocate the exception, this will be a nullptr
    if(nothrow_nested.ptr) {
      try {
// transfer control to the nested exception
        e.rethrow_nested();
      } catch (...) {
// recursively translate it
        translate_nested(nothrow_nested);
      }
    }
  } catch (...) {
// otherwise, just translate the current exception
    translate_current(nothrow);
  }
}

extern "C" {
  static void* plumed_plumedmain_create_nothrow(plumed_nothrow_handler_x nothrow) {
    try {
      return new PLMD::PlumedMain;
    } catch(...) {
      // Preserve the diagnostic for callers which only check object validity.
      try {
        throw;
      } catch(const std::exception & e) {
        const char* message=e.what();
        std::fprintf(stderr,"+++ an error happened while creating a plumed object\n%s\n",message ? message : "");
      } catch(...) {
        std::fputs("+++ an unknown error happened while creating a plumed object\n",stderr);
      }
      if(nothrow.handler) {
        translate_nested(nothrow);
      }
      return nullptr;
    }
  }
}

extern "C" void* plumed_plumedmain_create() {
  return plumed_plumedmain_create_nothrow({nullptr,nullptr});
}

namespace PLMD {
class PlumedMainCommand {
public:
  static void dispatch(PlumedMain& plumed,const char* key,const TypesafePtr& val) {
    plumed.cmdInternal(key,val);
  }
};
}

extern "C" {
  static void plumed_plumedmain_cmd_safe_nothrow(void*plumed,const char*key,plumed_safeptr_x safe,plumed_nothrow_handler_x nothrow) {
// This is a workaround for a suboptimal choice in PLUMED <2.8
// In particular, the only way to bypass the exception handling process was to call the plumed_plumedmain_cmd_safe
// function directly.
// With this modification, it is possible to just call the plumed_plumedmain_cmd_safe_nothrow function
// passing a null error handler.
    if(!nothrow.handler) {
      plumed_plumedmain_cmd_safe(plumed,key,safe);
      return;
    }
    auto p=static_cast<PLMD::PlumedMain*>(plumed);
// Only the translated error crosses the library boundary.
    try {
      plumed_massert(plumed,"trying to use a plumed object which is not initialized");
      if(getenvTypesafeDebug()) {
        typesafeDebug(key,safe);
      }
      PLMD::PlumedMainCommand::dispatch(*p,key,PLMD::TypesafePtr::fromSafePtr(&safe));
    } catch(...) {
      if(p->getNestedExceptions()) {
        translate_nested(nothrow);
      } else {
// In this case, we just consider the latest thrown exception and
// supplement it with a concatenated message so as not to
// loose information.
        auto msg=PLMD::Tools::concatenateExceptionMessages();
        translate_current(nothrow,nullptr,msg.c_str());
      }
    }
  }
}

extern "C" {
  static void plumed_plumedmain_cmd_nothrow(void*plumed,const char*key,const void*val,plumed_nothrow_handler_x nothrow) {
    plumed_safeptr_x safe;
    plumed_assert(nothrow.handler) << "Accepting a null pointer here would make the calling code non compatible with plumed 2.5 to 2.7";
    safe.ptr=val;
    safe.nelem=0;
    safe.shape=NULL;
    safe.flags=0;
    safe.opt=NULL;
    plumed_plumedmain_cmd_safe_nothrow(plumed,key,safe,nothrow);
  }
}

extern "C" void plumed_plumedmain_finalize(void*plumed) {
  plumed_massert(plumed,"trying to deallocate a plumed object which is not initialized");
// I think it is not possible to replace this delete with a smart pointer
// since the ownership of this pointer is in a C structure. GB
  delete static_cast<PLMD::PlumedMain*>(plumed);
}

// Constant initialization makes the table available before any loader call.
plumed_symbol_table_type_x plumed_symbol_table= {
  5,
  {plumed_plumedmain_create,plumed_plumedmain_cmd,plumed_plumedmain_finalize},
  plumed_plumedmain_cmd_nothrow,
  plumed_plumedmain_cmd_safe,
  plumed_plumedmain_cmd_safe_nothrow,
  plumed_plumedmain_create_reference,
  plumed_plumedmain_delete_reference,
  plumed_plumedmain_use_count,
  plumed_plumedmain_create_nothrow
};

extern "C" void plumed_symbol_table_init() {
  // Keep the entry point for linked wrappers. Rewriting the exported table
  // here races with concurrent lookups and may reach an interposed table.
}

namespace PLMD {

#define plumed_convert_fptr(ptr,fptr) { ptr=NULL; std::memcpy(&ptr,&fptr,(sizeof(fptr)>sizeof(ptr)?sizeof(ptr):sizeof(fptr))); }

/// Static object which registers Plumed.
/// This is a static object which, during its construction at startup,
/// registers the pointers to plumed_plumedmain_create, plumed_plumedmain_cmd and plumed_plumedmain_finalize
/// to the plumed_kernel_register function.
/// Registration is only required with plumed loader <=2.4, but we do it anyway in order to maintain
/// backward compatibility. Notice that as of plumed 2.5 the plumed_kernel_register is found
/// using dlsym, in order to allow the libplumedKernel library to be loadable also when
/// the plumed_kernel_register symbol is not available.
namespace {
class PlumedMainInitializer {
  const bool debug;
public:
  PlumedMainInitializer():
    debug(std::getenv("PLUMED_LOAD_DEBUG")) {
    if(debug) {
      std::fprintf(stderr,"+++ Initializing PLUMED with plumed_symbol_table version %i at %p\n",plumed_symbol_table.version,(void*)&plumed_symbol_table);
    }
#if defined(__PLUMED_HAS_DLOPEN)
    if(std::getenv("PLUMED_LOAD_SKIP_REGISTRATION")) {
      if(debug) {
        std::fprintf(stderr,"+++ Skipping registration +++\n");
      }
      return;
    }
    typedef plumed_plumedmain_function_holder_x* (*plumed_kernel_register_type_x)(const plumed_plumedmain_function_holder_x*);
    plumed_kernel_register_type_x plumed_kernel_register=nullptr;
    void* handle=nullptr;
#if defined(__PLUMED_HAS_RTLD_DEFAULT)
    if(debug) {
      std::fprintf(stderr,"+++ Registering functions. Looking in RTLD_DEFAULT +++\n");
    }
    void* dls=dlsym(RTLD_DEFAULT,"plumed_kernel_register");
#else
    handle=dlopen(NULL,RTLD_LOCAL);
    if(debug) {
      std::fprintf(stderr,"+++ Registering functions. dlopen handle at %p +++\n",handle);
    }
    void* dls=dlsym(handle,"plumed_kernel_register");
#endif
    *(void **)(&plumed_kernel_register)=dls;
    if(debug) {
      if(plumed_kernel_register) {
        std::fprintf(stderr,"+++ plumed_kernel_register found at %p +++\n",dls);
      } else {
        std::fprintf(stderr,"+++ plumed_kernel_register not found +++\n");
      }
    }
    void*createp;
    void*cmdp;
    void*finalizep;
    plumed_convert_fptr(createp,plumed_symbol_table.functions.create);
    plumed_convert_fptr(cmdp,plumed_symbol_table.functions.cmd);
    plumed_convert_fptr(finalizep,plumed_symbol_table.functions.finalize);
    if(plumed_kernel_register && debug)
      std::fprintf(stderr,"+++ Registering functions at %p (%p,%p,%p) +++\n",
                   (void*)&plumed_symbol_table.functions,createp,cmdp,finalizep);
    if(plumed_kernel_register) {
      (*plumed_kernel_register)(&plumed_symbol_table.functions);
    }
// Notice that handle could be null in the following cases:
// - if we use RTLD_DEFAULT
// - on Linux if we don't use RTLD_DEFAULT, since dlopen(NULL,RTLD_LOCAL) returns a null pointer.
    if(handle) {
      dlclose(handle);
    }
#endif
  }
  ~PlumedMainInitializer() {
    if(debug) {
      std::fprintf(stderr,"+++ Finalizing PLUMED with plumed_symbol_table at %p\n",(void*)&plumed_symbol_table);
    }
  }
} PlumedMainInitializerRegisterMe;
}

}

// Include the private wrapper after the C entry points, whose parameters
// use the same name as its plumed typedef.
#define __PLUMED_WRAPPER_IMPLEMENTATION 1
#define __PLUMED_WRAPPER_EXTERN 0
#define __PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE 1
#define __PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE_PLMD_EXCEPTIONS 1
#define __PLUMED_WRAPPER_LIBCXX17 1
#include "../wrapper/Plumed.h"

[[noreturn]] void PLMD::rethrowTranslatedException() {
  plumed_error error;
  plumed_error_init(&error);
  translate_nested({&error,plumed_error_set});
  Plumed::plumed_error_rethrow_cxx(error);
}
