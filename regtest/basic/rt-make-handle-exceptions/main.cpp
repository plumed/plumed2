#include "plumed/core/PlumedMain.h"
#include "plumed/core/PlumedMainInitializer.h"
#include "plumed/core/RegisterBase.h"
#include "plumed/tools/PlumedHandle.h"
#include "plumed/tools/Exception.h"
#include "plumed/tools/Tools.h"
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <functional>
#include <future>
#include <ios>
#include <memory>
#include <new>
#include <regex>
#include <stdexcept>
#include <string>
#include <system_error>
#include <typeinfo>

// Exceptions thrown by a kernel loaded at runtime with PlumedHandle::dlopen (as done by "plumed benchmark"):
// they cross the C interface as error codes and are thrown again by the wrapper embedded in PlumedHandle.

static std::string category(const std::error_code& c) {
  if(c.category()==std::generic_category()) {
    return "generic";
  }
  if(c.category()==std::system_category()) {
    return "system";
  }
  if(c.category()==std::iostream_category()) {
    return "iostream";
  }
  if(c.category()==std::future_category()) {
    return "future";
  }
  return "other";
}

#define KIND(type) if(dynamic_cast<const type*>(&e)) return #type
static std::string kind(const std::exception& e) {
  if(auto s=dynamic_cast<const PLMD::ExceptionRegisterError*>(&e)) {
    return "PLMD::ExceptionRegisterError "+s->getMissingKey();
  }
  KIND(PLMD::ExceptionTypeError);
  KIND(PLMD::ExceptionError);
  KIND(PLMD::ExceptionDebug);
  KIND(PLMD::Exception);
  if(auto s=dynamic_cast<const std::filesystem::filesystem_error*>(&e)) {
    return "std::filesystem::filesystem_error "+category(s->code())+" "+std::to_string(s->code().value())
           +" path1="+s->path1().string()+" path2="+s->path2().string();
  }
  if(auto s=dynamic_cast<const std::ios_base::failure*>(&e)) {
    return "std::ios_base::failure "+category(s->code())+" "+std::to_string(s->code().value());
  }
  if(auto s=dynamic_cast<const std::system_error*>(&e)) {
    return "std::system_error "+category(s->code())+" "+std::to_string(s->code().value());
  }
  if(auto s=dynamic_cast<const std::regex_error*>(&e)) {
    // the values of the error codes depend on the library: their names are printed
#define REGEX(name) if(s->code()==std::regex_constants::error_##name) return "std::regex_error " #name
    REGEX(collate);
    REGEX(ctype);
    REGEX(escape);
    REGEX(backref);
    REGEX(brack);
    REGEX(paren);
    REGEX(brace);
    REGEX(badbrace);
    REGEX(range);
    REGEX(space);
    REGEX(badrepeat);
    REGEX(complexity);
    REGEX(stack);
    return "std::regex_error";
  }
  KIND(std::future_error);
  KIND(std::underflow_error);
  KIND(std::overflow_error);
  KIND(std::range_error);
  KIND(std::runtime_error);
  KIND(std::invalid_argument);
  KIND(std::domain_error);
  KIND(std::length_error);
  KIND(std::out_of_range);
  KIND(std::logic_error);
  KIND(std::bad_array_new_length);
  KIND(std::bad_alloc);
  KIND(std::bad_function_call);
  KIND(std::bad_weak_ptr);
  KIND(std::bad_cast);
  KIND(std::bad_typeid);
  KIND(std::bad_exception);
  return "std::exception";
}

static void chain(std::ostream& out,const std::exception& e) {
  out<<" "<<kind(e);
  try {
    std::rethrow_if_nested(e);
  } catch(const std::exception& n) {
    chain(out,n);
  } catch(...) {
    out<<" (not a std::exception)";
  }
}

static void reportException(std::ostream& out,PLMD::WithCmd& p,const char* test) {
  try {
    p.cmd("throw",test);
    out<<" no exception";
  } catch(const std::exception& e) {
    chain(out,e);
  } catch(...) {
    out<<" not a std::exception";
  }
  out<<"\n";
}

static void checkConcatenation(std::ostream& out) {
  try {
    try {
      throw PLMD::ExceptionError("inner message\n\nwith a blank line");
    } catch(...) {
      std::throw_with_nested(PLMD::Exception("outer message"));
    }
  } catch(...) {
    const auto original=PLMD::Tools::concatenateExceptionMessages();
    try {
      PLMD::rethrowTranslatedException();
    } catch(...) {
      const auto translated=PLMD::Tools::concatenateExceptionMessages();
      out<<"concatenate before and after translation: "<<(original==translated ? "identical" : "different")<<"\n";
    }
  }
}

int main() {
  std::ofstream out("output");
  auto p=PLMD::PlumedHandle::dlopen(std::getenv("PLUMED_KERNEL"));
  const char* tests[]= {
    "PLMD::Exception msg",
    "PLMD::ExceptionError msg",
    "PLMD::ExceptionDebug msg",
    "PLMD::lepton::Exception msg",
    "std::bad_exception",
    "std::bad_array_new_length",
    "std::bad_alloc",
    "std::bad_function_call",
    "std::bad_weak_ptr",
    "std::bad_cast",
    "std::bad_typeid",
    "std::bad_variant_access",
    "std::underflow_error msg",
    "std::overflow_error msg",
    "std::range_error msg",
    "std::runtime_error msg",
    "std::out_of_range msg",
    "std::length_error msg",
    "std::domain_error msg",
    "std::invalid_argument msg",
    "std::logic_error msg",
    "std::system_error std::generic_category 100",
    "std::system_error std::system_category 200",
    "std::system_error std::iostream_category 300",
    "std::system_error std::future_category 400",
    "std::filesystem::filesystem_error std::generic_category 100 a/b/c x/y/z",
    "std::filesystem::filesystem_error std::system_category 200 a/b/c",
    "std::filesystem::filesystem_error std::iostream_category 300",
    "std::filesystem::filesystem_error std::future_category 400",
    "std::ios_base::failure",
    "std::ios_base::failure std::generic_category 100",
    "std::ios_base::failure std::system_category 200",
    "std::ios_base::failure std::iostream_category 300",
    "std::ios_base::failure std::future_category 400",
    "std::regex_error std::regex_constants::error_collate",
    "std::regex_error std::regex_constants::error_ctype",
    "std::regex_error std::regex_constants::error_escape",
    "std::regex_error std::regex_constants::error_backref",
    "std::regex_error std::regex_constants::error_brack",
    "std::regex_error std::regex_constants::error_paren",
    "std::regex_error std::regex_constants::error_brace",
    "std::regex_error std::regex_constants::error_badbrace",
    "std::regex_error std::regex_constants::error_range",
    "std::regex_error std::regex_constants::error_space",
    "std::regex_error std::regex_constants::error_badrepeat",
    "std::regex_error std::regex_constants::error_complexity",
    "std::regex_error std::regex_constants::error_stack",
    "std::future_error std::future_errc::broken_promise",
    "std::future_error std::future_errc::future_already_retrieved",
    "std::future_error std::future_errc::promise_already_satisfied",
    "std::future_error std::future_errc::no_state",
    "int",
    "test_nested1",
    "test_nested2",
    "test_nested3",
    "nested:test_nested1",
    "nested:test_nested2",
    "nested:test_nested3",
    "nested:test_nested_register"
  };
  for(std::string t : tests) {
    // with the prefix nested: the exceptions are passed with the nested ones
    const bool nested=t.compare(0,7,"nested:")==0;
    if(nested) {
      t.erase(0,7);
    }
    p.cmd("setNestedExceptions",int(nested));
    out<<(nested?"nested ":"")<<t<<":";
    reportException(out,p,t.c_str());
  }

  // The static test harness disables autoloading before running this executable.
  PLMD::PlumedMain native;
  native.cmd("setLogFile","native.log");
  out<<"direct int:";
  reportException(out,native,"int");
  out<<"direct test_nested2:";
  reportException(out,native,"test_nested2");
  checkConcatenation(out);
  out<<"direct test_nested_register:";
  reportException(out,native,"test_nested_register");
  native.cmd("setNatoms",1);
  native.cmd("init");
  try {
    native.cmd("readInputLine","MISSING_TEST_ACTION");
  } catch(const std::exception& e) {
    out<<"direct missing action:";
    chain(out,e);
    out<<"\n";
  }
  return 0;
}
