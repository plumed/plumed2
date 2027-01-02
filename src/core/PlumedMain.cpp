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
#include "PlumedMain.h"
#include "CommandWords.h"
#include "PlumedMainInitializer.h"
#include "ActionAtomistic.h"
#include "ActionPilot.h"
#include "ActionForInterface.h"
#include "ActionRegister.h"
#include "ActionSet.h"
#include "Checkpointing.h"
#include "ActionWithValue.h"
#include "ActionWithArguments.h"
#include "ActionWithVirtualAtom.h"
#include "ActionToGetData.h"
#include "ActionToPutData.h"
#include "CLToolMain.h"
#include "ExchangePatterns.h"
#include "GREX.h"
#include "DomainDecomposition.h"
#include "config/Config.h"
#include "tools/Citations.h"
#include "tools/Communicator.h"
#if defined(__PLUMED_MPIWRAP) && !defined(__PLUMED_HAS_MPI)
#include "../mpiwrap/internal.h"
#endif
#include "tools/DLLoader.h"
#include "tools/FileTools.h"
#include "ModuleLoader.h"
#include "tools/Exception.h"
#include "tools/IFile.h"
#include "tools/Log.h"
#include "tools/OpenMP.h"
#include "tools/Tools.h"
#include "tools/Stopwatch.h"
#include "tools/Subprocess.h"
#include "tools/ThreadContext.h"
#include "tools/TypesafePtr.h"
#include "lepton/Exception.h"
#include "DataPassingTools.h"
#include "InputBuilderMetadata.h"
#include <array>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <set>
#include <exception>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <ios>
#include <new>
#include <typeinfo>
#include <iostream>
#include <algorithm>
#include <system_error>
#include <future>
#include <memory>
#include <functional>
#include <regex>
#include <any>
#include <optional>
#include <variant>
#include <filesystem>
#include <limits>
#include <random>
#include <atomic>

namespace PLMD {

namespace {
// An action's unlinked readers can use its client's modules without changing
// command-context inheritance or the registration visibility of other clients.
struct ActionInputTag;
using ActionInputContext=ThreadContext<PlumedMain,ActionInputTag>;

// An action that is calculated on update (e.g. one that analyses the frames stored by
// COLLECT_FRAMES) can be asked for its output before there is any data: at the first step
// when the frames are collected without CLEAR, if something is output at that step.
// Such an action has an argument with no values, and it is not calculated.
bool hasArgumentWithNoValues(Action* p) {
  const auto* aa=dynamic_cast<const ActionWithArguments*>(p);
  if(!aa) {
    return false;
  }
  for(const auto* arg : aa->getArguments()) {
    if(arg->getRank()>0 && arg->getNumberOfValues()==0) {
      return true;
    }
  }
  return false;
}
}


namespace {

const std::set<std::string>& nonFiniteActionTraceLabels() {
  static const std::set<std::string> labels=[]() {
    std::set<std::string> result;
    const char* environment=std::getenv("PLUMED_NONFINITE_ACTION_TRACE");
    if(!environment) {
      return result;
    }
    std::string selection(environment);
    std::replace(selection.begin(),selection.end(),',',' ');
    std::istringstream words(selection);
    std::string label;
    while(words >> label) {
      result.insert(label);
    }
    return result;
  }
  ();
  return labels;
}

bool traceActionSelected(const std::string& label) {
  const std::set<std::string>& labels=nonFiniteActionTraceLabels();
  return labels.count("*")>0 || labels.count(label)>0;
}

void traceActionNonFiniteLocal(const ActionSet& actions, const Action& trigger,
                               const long long step, const char* phase,
                               const bool checkValues, const bool checkForces) {
  if(nonFiniteActionTraceLabels().empty()) {
    return;
  }
  for(const auto& actionPointer : actions) {
    Action* action=actionPointer.get();
    // Forward data are only current after their owning action has run.
    // Backward atom/box interface forces must also be checked: finite scalar
    // forces and derivatives can overflow when multiplied or accumulated.
    const bool interfaceForce=checkForces &&
                              dynamic_cast<ActionForInterface*>(action);
    if(!traceActionSelected(action->getLabel()) && !interfaceForce) {
      continue;
    }
    if(checkValues && action!=&trigger) {
      continue;
    }
    ActionWithValue* actionWithValue=action->castToActionWithValue();
    if(!actionWithValue) {
      continue;
    }
    for(unsigned component=0;
        component<actionWithValue->getNumberOfComponents(); ++component) {
      Value* value=actionWithValue->copyOutput(component);
      const std::size_t numberOfValues=value->getNumberOfValues();
      if(checkValues && value->valueHasBeenSet()) {
        for(std::size_t element=0; element<numberOfValues; ++element) {
          const double current=value->get(element);
          if(std::isfinite(current)) {
            continue;
          }
          std::ostringstream message;
          message << std::setprecision(17)
                  << "PLUMED action non-finite trace: step=" << step
                  << " phase=" << phase
                  << " after_action=" << trigger.getLabel()
                  << " after_action_type=" << trigger.getName()
                  << " target=" << value->getName()
                  << " field=value element=" << element
                  << " value=" << current;
          plumed_merror(message.str());
        }
        // Scalar actions store a derivative array. Grid derivatives have a
        // different layout and are deliberately not treated as scalar data.
        if(value->hasDerivatives() && value->getRank()==0) {
          for(unsigned derivative=0;
              derivative<value->getNumberOfDerivatives(); ++derivative) {
            const double current=value->getDerivative(derivative);
            if(std::isfinite(current)) {
              continue;
            }
            std::ostringstream message;
            message << std::setprecision(17)
                    << "PLUMED action non-finite trace: step=" << step
                    << " phase=" << phase
                    << " after_action=" << trigger.getLabel()
                    << " after_action_type=" << trigger.getName()
                    << " target=" << value->getName()
                    << " field=derivative element=" << derivative
                    << " value=" << current;
            plumed_merror(message.str());
          }
        }
      }
      if(checkForces && value->forcesWereAdded()) {
        for(std::size_t element=0; element<numberOfValues; ++element) {
          const double current=value->getForce(element);
          if(std::isfinite(current)) {
            continue;
          }
          std::ostringstream message;
          message << std::setprecision(17)
                  << "PLUMED action non-finite trace: step=" << step
                  << " phase=" << phase
                  << " after_action=" << trigger.getLabel()
                  << " after_action_type=" << trigger.getName()
                  << " target=" << value->getName()
                  << " field=force element=" << element
                  << " value=" << current;
          plumed_merror(message.str());
        }
      }
    }
  }
}


void traceActionNonFinite(const ActionSet& actions, const Action& trigger,
                          const long long step, const char* phase,
                          const bool checkValues, const bool checkForces,
                          Communicator& comm) {
  if(nonFiniteActionTraceLabels().empty()) {
    return;
  }
  std::string message;
  try {
    traceActionNonFiniteLocal(actions,trigger,step,phase,checkValues,checkForces);
  } catch(const std::exception& error) {
    message=error.what();
  }
  // A derivative or force may be non-finite on only one spatial rank.
  // Report the first failing rank to every participant before throwing.
  int reporter=message.empty() ? comm.Get_size() : comm.Get_rank();
  comm.Min(reporter);
  if(reporter<comm.Get_size()) {
    unsigned length=message.size();
    comm.Bcast(length,reporter);
    message.resize(length);
    comm.Bcast(message,reporter);
    plumed_merror("non-finite action trace on MPI rank="+std::to_string(reporter)+": "+message);
  }
}

}

/// Small utility just used in this file to throw arbitrary exceptions
[[noreturn]] static void testThrow(const char* what) {
  auto words=Tools::getWords(what);
  plumed_assert(words.size()>0);
#define __PLUMED_THROW_NOMSG(type) if(words[0]==#type) throw type()
#define __PLUMED_THROW_MSG(type) if(words[0]==#type) throw type(what)
  __PLUMED_THROW_MSG(PLMD::ExceptionError);
  __PLUMED_THROW_MSG(PLMD::ExceptionDebug);
  __PLUMED_THROW_MSG(PLMD::Exception);
  __PLUMED_THROW_MSG(PLMD::lepton::Exception);
  __PLUMED_THROW_NOMSG(std::bad_exception);
  __PLUMED_THROW_NOMSG(std::bad_array_new_length);
  __PLUMED_THROW_NOMSG(std::bad_alloc);
  __PLUMED_THROW_NOMSG(std::bad_function_call);
  __PLUMED_THROW_NOMSG(std::bad_weak_ptr);
  __PLUMED_THROW_NOMSG(std::bad_cast);
  __PLUMED_THROW_NOMSG(std::bad_typeid);
  __PLUMED_THROW_NOMSG(std::bad_variant_access);
  __PLUMED_THROW_NOMSG(std::bad_optional_access);
  __PLUMED_THROW_NOMSG(std::bad_any_cast);
  __PLUMED_THROW_MSG(std::underflow_error);
  __PLUMED_THROW_MSG(std::overflow_error);
  __PLUMED_THROW_MSG(std::range_error);
  __PLUMED_THROW_MSG(std::runtime_error);
  __PLUMED_THROW_MSG(std::out_of_range);
  __PLUMED_THROW_MSG(std::length_error);
  __PLUMED_THROW_MSG(std::domain_error);
  __PLUMED_THROW_MSG(std::invalid_argument);
  __PLUMED_THROW_MSG(std::logic_error);



  if(words[0]=="std::system_error") {
    plumed_assert(words.size()>2);
    int error_code;
    Tools::convert(words[2],error_code);
    if(words[1]=="std::generic_category") {
      throw std::system_error(error_code,std::generic_category(),what);
    }
    if(words[1]=="std::system_category") {
      throw std::system_error(error_code,std::system_category(),what);
    }
    if(words[1]=="std::iostream_category") {
      throw std::system_error(error_code,std::iostream_category(),what);
    }
    if(words[1]=="std::future_category") {
      throw std::system_error(error_code,std::future_category(),what);
    }
  }

  if(words[0]=="std::filesystem::filesystem_error") {
    int error_code;
    plumed_assert(words.size()>2);
    Tools::convert(words[2],error_code);
    std::error_code x_error_code;
    if(words[1]=="std::generic_category") {
      x_error_code=::std::error_code(error_code,::std::generic_category());
    }
    if(words[1]=="std::system_category") {
      x_error_code=::std::error_code(error_code,::std::system_category());
    }
    if(words[1]=="std::iostream_category") {
      x_error_code=::std::error_code(error_code,::std::iostream_category());
    }
    if(words[1]=="std::future_category") {
      x_error_code=::std::error_code(error_code,::std::future_category());
    }

    if(words.size()<4) {
      throw std::filesystem::filesystem_error(what,x_error_code);
    }
    if(words.size()<5) {
      throw std::filesystem::filesystem_error(what,std::filesystem::path(words[3]),x_error_code);
    }
    throw std::filesystem::filesystem_error(what,std::filesystem::path(words[3]),std::filesystem::path(words[4]),x_error_code);
  }

#define __PLUMED_THROW_REGEX(name) if(words[1]=="std::regex_constants::error_" #name) throw std::regex_error(std::regex_constants::error_ ##name)
  if(words[0]=="std::regex_error") {
    plumed_assert(words.size()>1);
    __PLUMED_THROW_REGEX(collate);
    __PLUMED_THROW_REGEX(ctype);
    __PLUMED_THROW_REGEX(escape);
    __PLUMED_THROW_REGEX(backref);
    __PLUMED_THROW_REGEX(brack);
    __PLUMED_THROW_REGEX(paren);
    __PLUMED_THROW_REGEX(brace);
    __PLUMED_THROW_REGEX(badbrace);
    __PLUMED_THROW_REGEX(range);
    __PLUMED_THROW_REGEX(space);
    __PLUMED_THROW_REGEX(badrepeat);
    __PLUMED_THROW_REGEX(complexity);
    __PLUMED_THROW_REGEX(stack);
  }

#define __PLUMED_THROW_FUTURE(name) if(words[1]=="std::future_errc::" #name) throw std::future_error(::std::future_errc::name)
  if(words[0]=="std::future_error") {
    plumed_assert(words.size()>1);
    __PLUMED_THROW_FUTURE(broken_promise);
    __PLUMED_THROW_FUTURE(future_already_retrieved);
    __PLUMED_THROW_FUTURE(promise_already_satisfied);
    __PLUMED_THROW_FUTURE(no_state);
  }

  if(words[0]=="std::ios_base::failure") {
    int error_code=0;
    if(words.size()>2) {
      Tools::convert(words[2],error_code);
    }
    if(words.size()>1 && words[1]=="std::generic_category") {
      throw std::ios_base::failure(what,std::error_code(error_code,std::generic_category()));
    }
    if(words.size()>1 && words[1]=="std::system_category") {
      throw std::ios_base::failure(what,std::error_code(error_code,std::system_category()));
    }
    if(words.size()>1 && words[1]=="std::iostream_category") {
      throw std::ios_base::failure(what,std::error_code(error_code,std::iostream_category()));
    }
    if(words.size()>1 && words[1]=="std::future_category") {
      throw std::ios_base::failure(what,std::error_code(error_code,std::future_category()));
    }
    throw std::ios_base::failure(what);
  }

  if(words[0]=="int") {
    int value=0;
    if(words.size()>1) {
      Tools::convert(words[1],value);
    }
    throw value;
  }

  if(words[0]=="test_nested_empty") {
    // No active exception: the generated nested_exception has a null pointer.
    std::throw_with_nested(std::runtime_error(what));
  }

  if(words[0]=="test_nested1") {
    try {
      throw Exception(std::string("inner ")+what);
    } catch(...) {
      try {
        std::throw_with_nested(Exception(std::string("middle ")+what));
      } catch(...) {
        std::throw_with_nested(Exception(std::string("outer ")+what));
      }
    }
  }

  if(words[0]=="test_nested2") {
    try {
      throw std::bad_alloc();
    } catch(...) {
      try {
        std::throw_with_nested(Exception(std::string("middle ")+what));
      } catch(...) {
        std::throw_with_nested(Exception(std::string("outer ")+what));
      }
    }
  }

  if(words[0]=="test_nested3") {
    try {
      throw "inner";
    } catch(...) {
      try {
        std::throw_with_nested(Exception(std::string("middle ")+what));
      } catch(...) {
        std::throw_with_nested(Exception(std::string("outer ")+what));
      }
    }
  }

  if(words[0]=="test_nested_register") {
    try {
      throw ExceptionRegisterError("missing action").setMissingKey("MISSING_TEST_ACTION");
    } catch(...) {
      std::throw_with_nested(Exception("outer exception"));
    }
  }

  plumed_error() << "unknown exception " << what;
}

namespace {
/// This is an internal tool used to count how many PlumedMain objects have been created
/// and if they were correctly destroyed.
/// When using debug options, it leads to a crash
/// Otherwise, it just prints a message
class CountInstances {
  std::atomic<int> counter{};
  // private constructor to avoid direct usage
  CountInstances() noexcept {}
  ~CountInstances() {
    if(counter!=0) {
      std::cerr<<"WARNING: internal inconsistency in allocated PlumedMain instances (" <<counter<< ")\n";
      std::cerr<<"Might be a consequence of incorrectly paired plumed_create/plumed_finalize in the C interface\n";
      std::cerr<<"Or it could be due to incorrect calls to std::exit, without properly destroying all PlumedMain objects\n";
#ifndef NDEBUG
      std::cerr<<"This is a debug build, so the warning will make PLUMED abort\n";
      std::abort();
#endif
    }
  }
  static CountInstances & instance() {
    static CountInstances counter;
    return counter;
  }
public:
  /// Only access through these static functions
  /// The first call to increase() ensures the instance is constructed
  /// This should provide the correct construction and destruction order
  /// also in cases where the PlumedMain object is constructed in the
  /// constructor of a static object
  static void increase() noexcept {
    ++instance().counter;
  }
  /// See increase()
  static void decrease() noexcept {
    --instance().counter;
  }
};

}


PlumedMain::PlumedMain():
  datoms_fwd(*this),
// automatically write on log in destructor
  stopwatch_fwd(log),
  checkpointing_fwd(*this),
  actionSet_fwd(*this),
  passtools(DataPassingTools::create(sizeof(double))) {
  ModuleLoader::autoload(dlloader);
  ModuleLoader::inheritContext(dlloader);
  OpenMP::retainRuntime();
  passtools->usingNaturalUnits=false;
  increaseReferenceCounter();
  log.link(comm);
  log.setLinePrefix("PLUMED: ");
  multi_sim_comm.setCommunicationCheck([this]() {
    // GREX uses synchronized mode-0 passes and remains supported. Only the
    // independently scheduled local shell/lambda protocol needs this guard.
    if(evaluationMode_!=0 && nReplicas>1 && currentAction_) {
      std::fprintf(stderr,
                   "\nPLUMED: ERROR: action %s (%s) communicates between replicas and cannot "
                   "be evaluated in local auxiliary mode %d (shell forces/lambda trials).\n",
                   currentAction_->getLabel().c_str(),currentAction_->getName().c_str(),evaluationMode_);
      std::fflush(stderr);
      // Throwing on replica leaders alone can strand their other ranks in an
      // intra-replica collective before the exception reaches the host. Abort
      // without attempting any further communication or collective logging.
      comm.Abort(1);
    }
  });

  // this is at last so as to avoid inconsistencies if an exception is thrown
  CountInstances::increase(); // noexcept
}

// destructor needed to delete forward declarated objects
PlumedMain::~PlumedMain() {
  // final checkpoint, if the MD engine did not call runFinalJobs (and not while an exception
  // is propagating, since the state of the run could be inconsistent)
  if(initialized && std::uncaught_exceptions()==0) {
    try {
      checkpointing.atRunEnd(true);
    } catch(const std::exception& e) {
      log<<"Final checkpoint not written: "<<e.what()<<"\n";
    } catch(...) {
      log<<"Final checkpoint not written: unknown error\n";
    }
  }
  if(numThreadsLocked) {
    OpenMP::unlockNumThreads();
  }
  CountInstances::decrease();
}

/////////////////////////////////////////////////////////////
//  MAIN INTERPRETER

#define CHECK_INIT(ini,word) plumed_assert(ini)<<"cmd(\"" << word << "\") should be only used after plumed initialization"
#define CHECK_NOTINIT(ini,word) plumed_assert(!(ini))<<"cmd(\"" << word << "\") should be only used before plumed initialization"
#define CHECK_NOTNULL(val,word) plumed_assert(val)<<"NULL pointer received in cmd(\"" << word << "\")"


void PlumedMain::cmd(std::string_view word,const TypesafePtr& val) try {
  cmdInternal(word,val);
} catch(...) {
  // Copy the entire chain while its dynamic types and what() methods are live.
  rethrowTranslatedException();
}

void PlumedMain::cmdInternal(std::string_view word,const TypesafePtr & val) {

// Enumerate all possible commands:
  enum {
#include "PlumedMainEnum.inc"
  };

// Static object (initialized once) containing the map of commands:
  static const Tools::FastStringUnorderedMap<int> word_map = {
#include "PlumedMainMap.inc"
  };

  try {

    auto ss=stopwatch.startPause();

    std::array<std::string_view,3> words;
    auto remaining=word;
    words[0]=commandWords::next(remaining);
    const auto arguments=remaining;
    std::size_t nw=0;
    if(!words[0].empty()) {
      nw=1;
      while(!remaining.empty()) {
        const auto token=commandWords::next(remaining);
        if(token.empty()) {
          break;
        }
        if(nw<words.size()) {
          words[nw]=token;
        }
        ++nw;
      }
    }
    if(nw==0) {
      // do nothing
    } else {
      int iword=-1;
      const auto it=word_map.find(words[0]);
      if(it!=word_map.end()) {
        iword=it->second;
      }

      switch(iword) {
      case cmd_setBox:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        setInputValue( "Box", 0, 1, val );
        break;
      case cmd_setPositions:
        CHECK_INIT(initialized,word);
        setInputValue("posx", 0, 3, val );
        setInputValue("posy", 1, 3, val );
        setInputValue("posz", 2, 3, val );
        break;
      case cmd_setMasses:
        CHECK_INIT(initialized,word);
        setInputValue("Masses", 0, 1, val );
        break;
      case cmd_setCharges:
        CHECK_INIT(initialized,word);
        setInputValue("Charges", 0, 1, val);
        break;
      case cmd_setPositionsX:
        CHECK_INIT(initialized,word);
        setInputValue("posx", 0, 1, val);
        break;
      case cmd_setPositionsY:
        CHECK_INIT(initialized,word);
        setInputValue("posy", 0, 1, val);
        break;
      case cmd_setPositionsZ:
        CHECK_INIT(initialized,word);
        setInputValue("posz", 0, 1, val);
        break;
      case cmd_setVirial:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        setInputForce("Box",val);
        break;
      case cmd_setEnergy:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        if( name_of_energy!="" ) {
          setInputValue( name_of_energy, 0, 1,  val );
        }
        break;
      case cmd_setForces:
        CHECK_INIT(initialized,word);
        setInputForce("posx",val);
        setInputForce("posy",val);
        setInputForce("posz",val);
        break;
      case cmd_setForcesX:
        CHECK_INIT(initialized,word);
        setInputForce("posx",val);
        break;
      case cmd_setForcesY:
        CHECK_INIT(initialized,word);
        setInputForce("posy",val);
        break;
      case cmd_setForcesZ:
        CHECK_INIT(initialized,word);
        setInputForce("posz",val);
        break;
      case cmd_calc:
        CHECK_INIT(initialized,word);
        calc();
        break;
      case cmd_setExchangeStep:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        setExchangeStep(val.get<int>()!=0);
        break;
      /* ADDED WITH API=14 */
      case cmd_setEvaluationMode:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        setEvaluationMode(val.get<int>());
        break;
      case cmd_prepareDependencies:
        CHECK_INIT(initialized,word);
        prepareDependencies();
        break;
      case cmd_shareData:
        CHECK_INIT(initialized,word);
        shareData();
        break;
      case cmd_prepareCalc:
        CHECK_INIT(initialized,word);
        prepareCalc();
        break;
      case cmd_performCalc:
        CHECK_INIT(initialized,word);
        performCalc();
        break;
      case cmd_performCalcNoUpdate:
        CHECK_INIT(initialized,word);
        performCalcNoUpdate();
        break;
      case cmd_performCalcNoForces:
        CHECK_INIT(initialized,word);
        performCalcNoForces();
        break;
      case cmd_update:
        CHECK_INIT(initialized,word);
        update();
        break;
      case cmd_setStep:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        step=val.get<int>();
        startStep();
        break;
      case cmd_setStepLong:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        step=val.get<long int>();
        startStep();
        break;
      case cmd_setStepLongLong:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        step=val.get<long long int>();
        startStep();
        break;
      case cmd_setValue: {
        CHECK_INIT(initialized,words[0]);
        plumed_assert(nw==2);
        setInputValue( std::string(words[1]), 0, 1, val );
      }
      break;
      /* ADDED WITH API=7 */
      case cmd_setValueForces: {
        CHECK_INIT(initialized,words[0]);
        plumed_assert(nw==2);
        setInputForce( std::string(words[1]), val );
      }
      break;
      // words used less frequently:
      case cmd_setAtomsNlocal:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        for(const auto & pp : inputs ) {
          plumed_assert(pp);
          DomainDecomposition* dd=pp->castToDomainDecomposition();
          if( dd ) {
            dd->setAtomsNlocal(val.get<int>());
          }
        }
        break;
      case cmd_setAtomsGatindex:
        CHECK_INIT(initialized,word);
        for(const auto & pp : inputs ) {
          plumed_assert(pp);
          DomainDecomposition* dd=pp->castToDomainDecomposition();
          if( dd ) {
            dd->setAtomsGatindex(val,false);
          }
        }
        break;
      case cmd_setAtomsFGatindex:
        CHECK_INIT(initialized,word);
        for(const auto & pp : inputs ) {
          plumed_assert(pp);
          DomainDecomposition* dd=pp->castToDomainDecomposition();
          if( dd ) {
            dd->setAtomsGatindex(val,true);
          }
        }
        break;
      case cmd_setAtomsContiguous:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        for(const auto & pp : inputs ) {
          plumed_assert(pp);
          DomainDecomposition* dd=pp->castToDomainDecomposition();
          if( dd ) {
            dd->setAtomsContiguous(val.get<int>());
          }
        }
        break;
      case cmd_createFullList:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        for(const auto & pp : inputs ) {
          plumed_assert(pp);
          DomainDecomposition* dd=pp->castToDomainDecomposition();
          if( dd ) {
            dd->createFullList(val);
          }
        }
        break;
      case cmd_getFullList: {
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        unsigned nlists=0;
        for(const auto & pp : inputs ) {
          plumed_assert(pp);
          DomainDecomposition* dd=pp->castToDomainDecomposition();
          if( dd ) {
            dd->getFullList(val);
            nlists++;
          }
        }
        plumed_assert( nlists==1 );
      }
      break;
      case cmd_clearFullList:
        CHECK_INIT(initialized,word);
        for(const auto & pp : inputs ) {
          plumed_assert(pp);
          DomainDecomposition* dd=pp->castToDomainDecomposition();
          if( dd ) {
            dd->clearFullList();
          }
        }
        break;
      /* ADDED WITH API==6 */
      case cmd_getDataRank: {
        CHECK_INIT(initialized,words[0]);
        plumed_assert(nw==2 || nw==3);
        std::string vtype="";
        if( nw==3 ) {
          vtype=" TYPE="+std::string(words[2]);
        }
        readInputLine( "grab_" + std::string(words[1]) + ": GET ARG=" + std::string(words[1]) + vtype );
        ActionToGetData* as=actionSet.selectWithLabel<ActionToGetData*>("grab_"+std::string(words[1]));
        plumed_assert( as );
        as->get_rank( val );
      }
      break;
      /* ADDED WITH API==6 */
      case cmd_getDataShape: {
        CHECK_INIT(initialized,std::string(words[0]));
        plumed_assert(nw>=2);
        ActionToGetData* as1=actionSet.selectWithLabel<ActionToGetData*>("grab_"+std::string(words[1]));
        plumed_assert( as1 );
        as1->get_shape( val );
      }
      break;
      /* ADDED WITH API==6 */
      case cmd_setMemoryForData: {
        CHECK_INIT(initialized,words[0]);
        plumed_assert(nw==2 || nw==3);
        ActionToGetData* as2=actionSet.selectWithLabel<ActionToGetData*>("grab_"+std::string(words[1]));
        plumed_assert( as2 );
        as2->set_memory( val );
      }
      break;
      /* ADDED WITH API==6 */
      case cmd_setErrorHandler: {
        if(val) {
          error_handler=*static_cast<const plumed_error_handler*>(val.get<const void*>());
        } else {
          error_handler.handler=NULL;
        }
      }
      break;
      case cmd_read:
        CHECK_INIT(initialized,word);
        if(val) {
          readInputFile(val.getCString());
        } else {
          readInputFile("plumed.dat");
        }
        break;
      case cmd_readInputLine:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        readInputLine(val.getCString());
        break;
      case cmd_readInputLines:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        readInputLines(val.getCString());
        break;
      case cmd_clear: {
        CHECK_INIT(initialized,word);
        evaluationMode_=0;
        std::vector<int> natoms;
        for(const auto & pp : inputs ) {
          plumed_assert(pp);
          DomainDecomposition* dd=pp->castToDomainDecomposition();
          if ( dd ) {
            natoms.push_back( dd->getNumberOfAtoms() );
          }
        }
        actionSet.clearDelete();
        inputs.clear();
        for(unsigned i=0; i<natoms.size(); ++i) {
          std::string str_natoms;
          Tools::convert( natoms[i], str_natoms );
          readInputLine( MDEngine + ": DOMAIN_DECOMPOSITION NATOMS=" + str_natoms +
                         " VALUE1=posx UNIT1=length PERIODIC1=NO CONSTANT1=False ROLE1=x" +
                         " VALUE2=posy UNIT2=length PERIODIC2=NO CONSTANT2=False ROLE2=y" +
                         " VALUE3=posz UNIT3=length PERIODIC3=NO CONSTANT3=False ROLE3=z" +
                         " VALUE4=Masses UNIT4=mass PERIODIC4=NO CONSTANT4=True ROLE4=m" +
                         " VALUE5=Charges UNIT5=charge PERIODIC5=NO CONSTANT5=True ROLE5=q");

        }
        setUnits( passtools->usingNaturalUnits, passtools->units );
      }
      break;
      case cmd_getApiVersion:
        CHECK_NOTNULL(val,word);
        val.set(int(15));
        break;
      case cmd_getInputBuilderJSONLength: {
        CHECK_NOTNULL(val,word);
        std::ostringstream output;
        writeInputBuilderJSON(output,nullptr,dlloader.getHandles());
        std::string metadata=output.str();
        if(metadata.size()>static_cast<std::size_t>(std::numeric_limits<int>::max())) {
          plumed_merror("InputBuilder metadata exceeds the supported transfer size");
        }
        inputBuilderMetadataJSON=std::move(metadata);
        val.set(static_cast<int>(inputBuilderMetadataJSON.size()));
      }
      break;
      case cmd_getInputBuilderJSON: {
        CHECK_NOTNULL(val,word);
        const std::size_t size=inputBuilderMetadataJSON.size();
        if(size==0) {
          plumed_merror("call getInputBuilderJSONLength before getInputBuilderJSON");
        }
        if(val.getNelem()<size) {
          plumed_merror("buffer passed to getInputBuilderJSON is too small");
        }
        int* buffer=val.get<int*>(static_cast<int>(size));
        for(std::size_t i=0; i<size; ++i) {
          buffer[i]=static_cast<unsigned char>(inputBuilderMetadataJSON[i]);
        }
      }
      break;
      // commands which can be used only before initialization:
      case cmd_init:
        CHECK_NOTINIT(initialized,word);
        init();
        break;
      case cmd_setRealPrecision:
        CHECK_NOTINIT(initialized,word);
        CHECK_NOTNULL(val,word);
        passtools=DataPassingTools::create(val.get<int>());
        passtools->usingNaturalUnits=false;
        break;
      case cmd_setMDLengthUnits:
        CHECK_NOTINIT(initialized,word);
        CHECK_NOTNULL(val,word);
        passtools->MDUnits.setLength(passtools->MD2double(val));
        break;
      case cmd_setMDChargeUnits:
        CHECK_NOTINIT(initialized,word);
        CHECK_NOTNULL(val,word);
        passtools->MDUnits.setCharge(passtools->MD2double(val));
        break;
      case cmd_setMDMassUnits:
        CHECK_NOTINIT(initialized,word);
        CHECK_NOTNULL(val,word);
        passtools->MDUnits.setMass(passtools->MD2double(val));
        break;
      case cmd_setMDEnergyUnits: {
        CHECK_NOTINIT(initialized,word);
        CHECK_NOTNULL(val,word);
        passtools->MDUnits.setEnergy(passtools->MD2double(val));
        // Some engines set kBT before specifying their energy units.
        // Actions can read it during construction, before init finishes.
        ActionToPutData* kb = actionSet.selectWithLabel<ActionToPutData*>("kBT");
        if( kb ) {
          kb->updateUnits( passtools.get() );
        }
      }
      break;
      case cmd_setMDTimeUnits:
        CHECK_NOTINIT(initialized,word);
        CHECK_NOTNULL(val,word);
        passtools->MDUnits.setTime(passtools->MD2double(val));
        break;
      case cmd_setNaturalUnits:
        // set the boltzman constant for MD in natural units (kb=1)
        // only needed in LJ codes if the MD is passing temperatures to plumed (so, not yet...)
        // use as cmd("setNaturalUnits")
        CHECK_NOTINIT(initialized,word);
        passtools->usingNaturalUnits=true;
        break;
      case cmd_setNoVirial: {
        CHECK_NOTINIT(initialized,word);
        ActionToPutData* ap=actionSet.selectWithLabel<ActionToPutData*>("Box");
        if( ap ) {
          ap->noforce=true;
        } else {
          ActionForInterface* af = actionSet.selectWithLabel<ActionForInterface*>(MDEngine);
          if( af ) {
            plumed_merror("setNoVirial should be called after number of atoms have been set");
          }
        }
      }
      break;
      case cmd_setPlumedDat:
        CHECK_NOTINIT(initialized,word);
        CHECK_NOTNULL(val,word);
        plumedDat=val.getCString();
        break;
      /* ADDED WITH API==13 */
      case cmd_injectMPIImplementation:
#if defined(__PLUMED_HAS_MPI)
        // Native MPI already owns the implementation. Ignore injection without
        // inspecting the descriptor, including tables supplied by MD engines.
#else
        CHECK_NOTINIT(initialized,word);
        CHECK_NOTNULL(val,word);
#if !defined(__PLUMED_MPIWRAP)
        plumed_merror("MPI provider injection is unavailable in a fully serial kernel");
#else
        if(!mpiwrap::forceEnvironmentProvider()) {
          std::string error;
          if(!mpiwrap::currentRegistry().install(
                val.get<const mpiwrap::plumed_mpi_provider*>(),error)) {
            plumed_merror(error);
          }
        }
#endif
#endif
        break;
      case cmd_setMPIComm:
        CHECK_NOTINIT(initialized,word);
        comm.Set_comm(val);
        for(const auto & pp : inputs ) {
          pp->Set_comm(comm);
        }
        break;
      case cmd_setMPIFComm:
        CHECK_NOTINIT(initialized,word);
        comm.Set_fcomm(val);
        for(const auto & pp : inputs ) {
          pp->Set_comm(comm);
        }
        break;
      case cmd_setMPImultiSimComm:
        CHECK_NOTINIT(initialized,word);
        multi_sim_comm.Set_comm(val);
        break;
      case cmd_setNatoms: {
        CHECK_NOTINIT(initialized,word);
        CHECK_NOTNULL(val,word);
        int natoms = val.get<int>();
        std::string str_natoms;
        Tools::convert( natoms, str_natoms );
        ActionForInterface* dd=actionSet.selectWithLabel<ActionForInterface*>(MDEngine);
        if( !dd && natoms>0 )
          readInputLine( MDEngine + ": DOMAIN_DECOMPOSITION NATOMS=" + str_natoms +  +
                         " VALUE1=posx UNIT1=length PERIODIC1=NO CONSTANT1=False ROLE1=x" +
                         " VALUE2=posy UNIT2=length PERIODIC2=NO CONSTANT2=False ROLE2=y" +
                         " VALUE3=posz UNIT3=length PERIODIC3=NO CONSTANT3=False ROLE3=z" +
                         " VALUE4=Masses UNIT4=mass PERIODIC4=NO CONSTANT4=True ROLE4=m" +
                         " VALUE5=Charges UNIT5=charge PERIODIC5=NO CONSTANT5=True ROLE5=q", true );
      }
      break;
      case cmd_setTimestep: {
        CHECK_NOTINIT(initialized,word);
        CHECK_NOTNULL(val,word);
        ActionToPutData* ts = actionSet.selectWithLabel<ActionToPutData*>("timestep");
        if( !ts ) {
          readInputLine("timestep: PUT UNIT=time PERIODIC=NO CONSTANT ROUND_TO_BASE_TEN", true);
          ts = actionSet.selectWithLabel<ActionToPutData*>("timestep");
        }
        if( !ts->setValuePointer("timestep", val ) ) {
          plumed_error();
        }
        ts->updateUnits( passtools.get() );
      }
      break;
      /* ADDED WITH API==2 */
      case cmd_setKbT: {
        CHECK_NOTINIT(initialized,word);
        CHECK_NOTNULL(val,word);
        readInputLine("kBT: PUT CONSTANT PERIODIC=NO UNIT=energy", true);
        ActionToPutData* kb = actionSet.selectWithLabel<ActionToPutData*>("kBT");
        if( !kb->setValuePointer("kBT", val ) ) {
          plumed_error();
        }
        kb->updateUnits( passtools.get() );
      }
      break;
      /* ADDED WITH API==3 */
      case cmd_setRestart:
        CHECK_NOTINIT(initialized,word);
        CHECK_NOTNULL(val,word);
        if(val.get<int>()!=0) {
          restart=true;
        }
        break;
      /* ADDED WITH API==12 */
      case cmd_setRestartStep:
        // the step from which the MD engine restarts: the lines written at or after
        // it in the files that are appended are removed (see RESTART)
        CHECK_NOTINIT(initialized,word);
        CHECK_NOTNULL(val,word);
        checkpointing.setEngineRestartStep(val.get<long long int>());
        break;
      /* ADDED WITH API==4 */
      case cmd_doCheckPoint:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        doCheckPoint = false;
        if(val.get<int>()!=0) {
          doCheckPoint = true;
        }
        break;
      /* ADDED WITH API==6 */
      case cmd_setNumOMPthreads:
        CHECK_NOTNULL(val,word);
        {
          auto nt=val.get<unsigned>();
          if(nt==0) {
            nt=1;
          }
          numThreadsFromEngine=nt;
          // while an initialized PLUMED instance exists the number of threads can only decrease
          if(!OpenMP::setNumThreads(nt)) {
            std::string msg="WARNING: setNumOMPthreads("+std::to_string(nt)+") ignored: the number of OpenMP threads cannot be increased "
                            "after PLUMED has been initialized, "+std::to_string(OpenMP::getNumThreads())+" threads are used\n";
            if(log.isOpen()) {
              log<<msg;
            } else {
              std::fprintf(stderr,"PLUMED: %s",msg.c_str());
            }
          }
        }
        break;
      /* ADDED WITH API==10 */
      case cmd_setGpuDeviceId:
        CHECK_NOTNULL(val,word);
        {
          auto id=val.get<int>();
          if(id>=0) {
            gpuDeviceId=id;
          }
        }
        break;
      /* ADDED WITH API==6 */
      /* only used for testing */
      case cmd_throw:
        CHECK_NOTNULL(val,word);
        testThrow(val.getCString());
      /* ADDED WITH API==10 */
      case cmd_setNestedExceptions:
        CHECK_NOTNULL(val,word);
        if(val.get<int>()!=0) {
          nestedExceptions=true;
        } else {
          nestedExceptions=false;
        }
        break;
      /* STOP API */
      case cmd_setMDEngine:
        CHECK_NOTINIT(initialized,word);
        CHECK_NOTNULL(val,word);
        MDEngine=val.getCString();
        break;
      case cmd_setLog:
        CHECK_NOTINIT(initialized,word);
        log.link(val.get<FILE*>());
        break;
      case cmd_setLogFile:
        CHECK_NOTINIT(initialized,word);
        CHECK_NOTNULL(val,word);
        log.open(val.getCString());
        break;
      // other commands that should be used after initialization:
      case cmd_setStopFlag:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        val.get<int*>(); // just check type and discard pointer
        stopFlag=val.copy();
        break;
      case cmd_getExchangesFlag:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        exchangePatterns.getFlag(*val.get<int*>()); // note: getFlag changes the value of the reference!
        break;
      case cmd_setExchangesSeed:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        exchangePatterns.setSeed(val.get<int>());
        break;
      case cmd_setNumberOfReplicas:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        exchangePatterns.setNofR(val.get<int>());
        break;
      case cmd_getExchangesList:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        exchangePatterns.getList(val);
        break;
      case cmd_runFinalJobs:
        CHECK_INIT(initialized,word);
        // before the final jobs, whose output would be written again at the end of the continuation
        checkpointing.atRunEnd();
        runJobsAtEndOfCalculation();
        break;
      case cmd_isEnergyNeeded: {
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        if( name_of_energy =="" ) {
          val.set(int(0));
        } else {
          ActionToPutData* ap=actionSet.selectWithLabel<ActionToPutData*>(name_of_energy);
          if(ap->isActive()) {
            val.set(int(1));
          } else {
            val.set(int(0));
          }
        }
      }
      break;
      case cmd_getBias:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        plumedQuantityToMD( "energy", getBias(), val );
        break;
      case cmd_getWork:
        CHECK_INIT(initialized,word);
        CHECK_NOTNULL(val,word);
        if(!workNotComputedWarned && !workNotComputed.empty()) {
          log<<"WARNING: the MD code asks for the work done by the biases, but these time-dependent biases do not compute their work:";
          for(const auto & a : workNotComputed) {
            log<<" "<<a;
          }
          log<<". The work is not complete, and the energy that the MD code computes with it is not conserved\n";
          workNotComputedWarned=true;
        }
        plumedQuantityToMD( "energy", getWork(), val );
        break;
      case cmd_checkModule:
        CHECK_NOTNULL(val,word);
        plumed_assert(nw==2);
        val.set(int(ModuleLoader::available(std::string(words[1]),dlloader) ? 1:0));
        break;
      case cmd_checkAction:
        CHECK_NOTNULL(val,word);
        plumed_assert(nw==2);
        val.set(int(checkAction(std::string(words[1])) ? 1:0));
        break;
      case cmd_setExtraCV: {
        CHECK_NOTNULL(val,word);
        plumed_assert(nw==2);
        if( valueExists(std::string(words[1])) ) {
          setInputValue( std::string(words[1]), 0, 1, val );
        }
      }
      break;
      case cmd_setExtraCVForce: {
        CHECK_NOTNULL(val,word);
        plumed_assert(nw==2);
        if( valueExists(std::string(words[1])) ) {
          setInputForce( std::string(words[1]), val );
        }
      }
      break;
      /* ADDED WITH API==10 */
      case cmd_isExtraCVNeeded:
        CHECK_NOTNULL(val,word);
        plumed_assert(nw==2);
        val.set(int(0));
        for(const auto & p : inputs) {
          if( p->getLabel()==words[1] && p->isActive() ) {
            val.set(int(1));
            break;
          }
        }
        break;
      case cmd_GREX:
        if(!grex) {
          grex=Tools::make_unique<GREX>(*this);
        }
        plumed_massert(grex,"error allocating grex");
        plumed_assert(nw>=2);
        grex->cmd(commandWords::normalize(arguments).c_str(),val);
        break;
      case cmd_CLTool:
        CHECK_NOTINIT(initialized,word);
        if(!cltool) {
          cltool=Tools::make_unique<CLToolMain>();
        }
        plumed_assert(nw>=2);
        cltool->cmd(commandWords::normalize(arguments).c_str(),val);
        break;
      /* ADDED WITH API==7 */
      case cmd_convert: {
        double v;
        plumed_assert(nw==2);
        if(Tools::convertNoexcept(std::string(words[1]),v)) {
          passtools->double2MD(v,val);
        }
      }
      break;
      default:
        plumed_error() << "cannot interpret cmd(\"" << word << "\"). check plumed developers manual to see the available commands.";
        break;
      }
    }

  } catch (...) {
    if(log.isOpen()) {
      try {
        log<<"\n################################################################################\n";
        log<<Tools::concatenateExceptionMessages();
        log<<"\n################################################################################\n";
        log.flush();
      } catch(...) {
        // ignore errors here.
        // in any case, we are rethrowing this below
      }
    }
    throw;
  }
}

////////////////////////////////////////////////////////////////////////

void PlumedMain::updateReplicaIdentity(Communicator& intra) {
  // The engine normally hands the inter-replica communicator to a single rank of
  // each replica (see GREX setMPIIntercomm); on the other ranks multi_sim_comm keeps
  // its MPI_COMM_SELF default and reports size 1, rank 0. Taking the maximum over
  // the intra-replica communicator gives every rank the same, correct answer,
  // whichever rank or ranks the engine chose. This is a collective over intra.
  // This can run twice (GREX init and init), so clear the stand-in mark first.
  multi_sim_comm.setStandIn(false);
  const int localSize=multi_sim_comm.Get_size();
  nReplicas=localSize;
  replicaIndex=multi_sim_comm.Get_rank();
  intra.Max(nReplicas);
  intra.Max(replicaIndex);
  // With more than one replica, a rank whose multi_sim_comm has size 1 was not
  // given the inter-replica communicator. Mark it, so that using it there
  // raises an error in debug builds instead of silently acting on one replica.
  multi_sim_comm.setStandIn(nReplicas>1 && localSize==1);
}

void PlumedMain::init() {
// check that initialization just happens once
  initialized=true;
  if(!log.isOpen()) {
    log.link(stdout);
  }
  log<<"PLUMED is starting\n";
  log<<"Version: "<<config::getVersionLong()<<" (git: "<<config::getVersionGit()<<") "
     <<"compiled on " <<config::getCompilationDate() << " at " << config::getCompilationTime() << "\n";
  log<<"Please cite these papers when using PLUMED ";
  log<<cite("The PLUMED consortium, Nat. Methods 16, 670 (2019)");
  log<<cite("Tribello, Bonomi, Branduardi, Camilloni, and Bussi, Comput. Phys. Commun. 185, 604 (2014)");
  log<<"\n";
  log<<"For further information see the PLUMED web page at http://www.plumed.org\n";
  log<<"Root: "<<config::getPlumedRoot()<<"\n";
  log<<"LibraryPath: "<<config::getLibraryPath()<<"\n";
  log<<"For installed feature, see "<<config::getPlumedRoot() + "/src/config/config.txt\n";
  log.printf("Molecular dynamics engine: %s\n",MDEngine.c_str());
  log.printf("Precision of reals: %d\n",passtools->getRealPrecision());
  log.printf("Running over %d %s\n",comm.Get_size(),(comm.Get_size()>1?"nodes":"node"));
  // the actions size their per-thread storage when they are created: from now on the
  // number of threads can only decrease (see setNumOMPthreads)
  OpenMP::lockNumThreads();
  numThreadsLocked=true;
  log<<"Number of threads: "<<OpenMP::getNumThreads()<<"\n";
#ifdef _OPENMP
  // PLUMED shares the OpenMP threads of the MD code: with the GNU OpenMP runtime, a region with a different
  // number of threads (other than 1) replaces some of them at every step (see OpenMP.h).
  // PLUMED_NUM_THREADS takes precedence over setNumOMPthreads.
  if(numThreadsFromEngine>0 && OpenMP::getNumThreads()>1 && OpenMP::getNumThreads()!=numThreadsFromEngine) {
    log<<"WARNING: PLUMED uses "<<OpenMP::getNumThreads()<<" OpenMP threads, but the MD code set "<<numThreadsFromEngine<<" (PLUMED_NUM_THREADS takes precedence).\n"
       <<"  PLUMED uses the OpenMP threads of the MD code: with the GNU OpenMP runtime a different number of threads (other than 1)\n"
       <<"  makes the runtime destroy and create threads at every step, and the new ones run on the core of the main thread\n"
       <<"  (this can make the MD code much slower). Unset PLUMED_NUM_THREADS, or set it to 1 or "<<numThreadsFromEngine<<".\n";
  }
#endif
  log<<"Cache line size: "<<OpenMP::getCachelineSize()<<"\n";
  for(const auto & pp : inputs ) {
    plumed_assert(pp);
    DomainDecomposition* dd=pp->castToDomainDecomposition();
    if ( dd ) {
      log.printf("Number of atoms: %d\n",dd->getNumberOfAtoms());
    }
  }
  if(grex) {
    log.printf("GROMACS-like replica exchange is on\n");
  }
  log.printf("File suffix: %s\n",getSuffix().c_str());
  // Before any action is created, so that their constructors can rely on it.
  updateReplicaIdentity(comm);
  if(plumedDat.length()>0) {
    readInputFile(plumedDat);
    plumedDat="";
  }
  setUnits( passtools->usingNaturalUnits, passtools->units );
  ActionToPutData* ts = actionSet.selectWithLabel<ActionToPutData*>("timestep");
  if(ts) {
    log.printf("Timestep: %f\n",(ts->copyOutput(0))->get());
  }
  ActionToPutData* kb = actionSet.selectWithLabel<ActionToPutData*>("kBT");
  if(kb) {
    log.printf("KbT: %f\n",(kb->copyOutput(0))->get());
  } else {
    log.printf("KbT has not been set by the MD engine\n");
    log.printf("It should be set by hand where needed\n");
  }
  log<<"Relevant bibliography:\n";
  log<<citations;
  log<<"Please read and cite where appropriate!\n";
  log<<"Finished setup\n";
}

void PlumedMain::setupInterfaceActions() {
  inputs.clear();
  std::vector<ActionForInterface*> ap=actionSet.select<ActionForInterface*>();
  for(unsigned i=0; i<ap.size(); ++i) {
    if( ap[i]->getName()=="ENERGY" || ap[i]->getDependencies().size()==0 ) {
      inputs.push_back( ap[i] );
    }
  }
}

void PlumedMain::readInputFile(const std::string & str) {
  plumed_assert(initialized);
  log<<"FILE: "<<str<<"\n";
  IFile ifile;
  ifile.link(*this);
  ifile.open(str);
  ifile.allowNoEOL();
  readInputFile(ifile);
  log<<"END FILE: "<<str<<"\n";
  log.flush();

}

void PlumedMain::readInputFile(IFile & ifile) {
  std::vector<std::string> words;
  while(Tools::getParsedLine(ifile,words) && !endPlumed) {
    readInputWords(words,false);
  }
  endPlumed=false;
  pilots=actionSet.select<ActionPilot*>();
  setupInterfaceActions();
}

void PlumedMain::readInputLine(const std::string & str, const bool& before_init) {
  if( !before_init ) {
    plumed_assert(initialized);
  }
  if(str.empty()) {
    return;
  }
  std::vector<std::string> words=Tools::getWords(str);
  if( before_init ) {
    plumed_assert( citations.empty() );
  }
  citations.clear();
  readInputWords(words,before_init);
  if(!citations.empty()) {
    log<<"Relevant bibliography:\n";
    log<<citations;
    log<<"Please read and cite where appropriate!\n";
  }
}

void PlumedMain::readInputLines(const std::string & str) {
  plumed_assert(initialized);
  if(str.empty()) {
    return;
  }

  log<<"FILE: (temporary)\n";

  // Open a temporary file
  auto fp=std::tmpfile();
  plumed_assert(fp);

  // make sure file is closed (and thus deleted) also if an exception occurs
  auto deleter=[](auto FP) {
    std::fclose(FP);
  };
  std::unique_ptr<FILE,decltype(deleter)> fp_deleter(fp,deleter);

  auto ret=std::fputs(str.c_str(),fp);
  plumed_assert(ret!=EOF);

  std::rewind(fp);

  IFile ifile;
  ifile.link(*this);
  ifile.link(fp);
  ifile.allowNoEOL();

  readInputFile(ifile);
  log<<"END FILE: (temporary)\n";
}

PlumedMain* PlumedMain::actionInputClient() {
  return ActionInputContext::get();
}

void PlumedMain::readInputWords(const std::vector<std::string> & words, const bool& before_init) {
  if( !before_init ) {
    plumed_assert(initialized);
  }
  if(words.empty()) {
    return;
  } else if(words[0]=="_SET_SUFFIX") {
    plumed_assert(words.size()==2);
    setSuffix(words[1]);
  } else {
    std::vector<std::string> interpreted(words);
    Tools::interpretLabel(interpreted);
    if(autoloadModules && !interpreted.empty()) {
      resolveAction(interpreted[0]);
    }
    const ActionInputContext::Scope context(this);
    auto action=actionRegister().create(dlloader.getHandles(),ActionOptions(*this,interpreted));
    if(!action) {
      std::string msg;
      msg ="ERROR\nI cannot understand line:";
      for(unsigned i=0; i<interpreted.size(); ++i) {
        msg+=" "+interpreted[i];
      }
      msg+="\nMaybe a missing space or a typo?";
      log << msg;
      log.flush();
      plumed_merror(msg);
    }
    action->checkRead();
    actionSet.emplace_back(std::move(action));
    // update the lists incrementally: rebuilding them by scanning the whole action set
    // after every line makes reading the input quadratic in the number of actions
    Action* last=actionSet.back().get();
    if( auto* pilot=dynamic_cast<ActionPilot*>(last) ) {
      pilots.push_back(pilot);
    }
    if( dynamic_cast<ActionForInterface*>(last) ) {
      setupInterfaceActions();
    }
  };
}

////////////////////////////////////////////////////////////////////////

void PlumedMain::exit(int c) {
  comm.Abort(c);
}

Log& PlumedMain::getLog() {
  return log;
}

void PlumedMain::calc() {
  prepareCalc();
  performCalc();
}

void PlumedMain::setEvaluationMode(int mode) {
  plumed_massert(mode>=0 && mode<=2,"setEvaluationMode accepts 0 (normal), 1 (auxiliary forces), or 2 (full auxiliary potential)");
  evaluationMode_=mode;
}

void PlumedMain::prepareCalc() {
  prepareDependencies();
  shareData();
}

//////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// here we have the main steps in "calc()"
// they can be called individually, but the standard thing is to
// traverse them in this order:
void PlumedMain::prepareDependencies() {

// Stopwatch is stopped when sw goes out of scope
  auto sw=stopwatch.startStop("1 Prepare dependencies");

// When the MD engine writes its checkpoint at this step, the files are flushed before anything
// of this step is written, so that at a restart from this step they are trimmed exactly at the
// end of what was flushed (e.g. an archive of HDF5 tables at the end of a member, which is not rewritten).
  if(doCheckPoint) {
    fflush();
    for(const auto & p : actionSet) {
      p->fflush();
    }
  }
// Restore the checkpoint at the first step after a restart and write one when
// requested: before anything of this step is computed, see Checkpointing.
  checkpointing.atStepStart(doCheckPoint);

// activate all the actions which are on step
// activation is recursive and enables also the dependencies
// before doing that, the prepare() method is called to see if there is some
// new/changed dependency (up to now, only useful for dependences on virtual atoms,
// which can be dynamically changed).

// First switch off all actions
  for(const auto & p : actionSet) {
    p->deactivate();
  }

// for optimization, an "active" flag remains false if no action at all is active
  active=false;
  for(unsigned i=0; i<pilots.size(); ++i) {
    const bool fullPotential=exchangeStep || evaluationMode_==2;
    auto* value=fullPotential ? dynamic_cast<ActionWithValue*>(pilots[i]) : nullptr;
    // Calculation-only exchange trials need the full potential even when an
    // MTS bias does not apply forces on this MD step.
    const bool exchangeBias=fullPotential && value && value->exists(value->getLabel()+".bias");
    if(pilots[i]->onStep() || exchangeBias) {
      pilots[i]->activate();
      active=true;
    }
  };

// This stops the driver calculation if there is not a read action
  if( !active && !inputsAreActive() ) {
    stopFlag.set(int(1));
  }

// also, if one of them is the total energy, tell to atoms that energy should be collected
  for(const auto & p : actionSet) {
    if(p->isActive()) {
      if(p->checkNeedsGradients()) {
        p->setOption("GRADIENTS");
      }
    }
  }

}

bool PlumedMain::inputsAreActive() const {
  for(const auto & ip : inputs) {
    if( ip->onStep() ) {
      return true;
    }
  }
  return false;
}

void PlumedMain::shareAll() {
  for(const auto & ip : inputs) {
    ip->shareAll();
  }
}

void PlumedMain::shareData() {
// atom positions are shared (but only if there is something to do)
  if(!active) {
    return;
  }
// Stopwatch is stopped when sw goes out of scope
  auto sw=stopwatch.startStop("2 Sharing data");
  for(const auto & ip : inputs) {
    ip->share();
  }
}

void PlumedMain::performCalcNoUpdate() {
  plumed_massert(evaluationMode_!=2,"full auxiliary potential mode requires performCalcNoForces");
  waitData();
  justCalculate();
  backwardPropagate();
  resetInputs();
}

void PlumedMain::performCalcNoForces() {
  plumed_massert(evaluationMode_!=1,"auxiliary force mode requires performCalcNoUpdate");
  waitData();
  justCalculate(true,false);
}

void PlumedMain::performCalc() {
  plumed_massert(evaluationMode_==0,"auxiliary evaluation mode does not permit update; restore normal mode before performCalc");
// In case the checkpointing signal arrived after prepareCalc() (2024 GROMACS patch);
// does nothing if the checkpoint of this step was already written
  if(doCheckPoint) {
    fflush();
    for(const auto & p : actionSet) {
      p->fflush();
    }
  }
  checkpointing.atStepStart(doCheckPoint);
  waitData();
  justCalculate();
  backwardPropagate();
  update();
  resetInputs();
}

void PlumedMain::waitData() {
  if(!active) {
    return;
  }
// Stopwatch is stopped when sw goes out of scope
  auto sw=stopwatch.startStop("3 Waiting for data");
  for(const auto & ip : inputs) {
    // shareData also starts the first-step domain exchange for inactive
    // inputs, to initialize fixed masses and charges. Complete that exchange
    // before clearing firststep, or later atomic actions receive stale data.
    if( (ip->isActive() || ip->firststep) && ip->hasBeenSet() ) {
      ip->wait();
    } else if( ip->isActive() ) {
      ip->warning("input requested but this quantity has not been set");
    }
  }
}

void PlumedMain::prepareLaunch() {
  launchQueue.clear();
  launchBarriers.clear();
  for(std::size_t k=0; k<actionSet.size(); ++k) {
    Action* a=actionSet[k].get();
    if(!a->isActive()) {
      continue;
    }
    const ActionAtomistic* aa=a->castToActionAtomistic();
    if(aa && aa->modifiesGlobalAtoms) {
      launchBarriers.push_back(k);
    }
    ActionWithValue* av=a->castToActionWithValue();
    if(a->launchable && !a->checkNumericalDerivatives() && !(av && av->calculateOnUpdate())) {
      launchQueue.push_back(k);
    }
  }
}

void PlumedMain::launchReady(const std::size_t done) {
  // what comes after an action that moves the atoms is launched when that action has been calculated
  const auto barrier=std::upper_bound(launchBarriers.begin(),launchBarriers.end(),done);
  const std::size_t limit = barrier==launchBarriers.end() ? actionSet.size() : *barrier;
  std::size_t kept=0;
  for(std::size_t i=0; i<launchQueue.size(); ++i) {
    const std::size_t k=launchQueue[i];
    if(k<=done) {
      // reached before being launched: calculated as usual
      continue;
    }
    Action* a=actionSet[k].get();
    bool ready=k<limit && !a->launched;
    for(const Action* d : a->getDependencies()) {
      // the inactive dependencies are constant (see Action::setupConstantValues())
      if(!ready || (d->isActive() && d->forwardLoop!=forwardLoop)) {
        ready=false;
        break;
      }
    }
    if(!ready) {
      launchQueue[kept++]=k;
      continue;
    }
    if(ActionAtomistic* aa=a->castToActionAtomistic()) {
      aa->retrieveAtoms();
    }
    a->launch();
    a->launched=true;
    a->launchAtomsVersion=atomsVersion;
  }
  launchQueue.resize(kept);
}

void PlumedMain::justCalculate(bool calculationOnly, bool forcesRequested) {
  if(!active) {
    return;
  }
  // Restore the context even if an action throws, or an evaluation is nested.
  struct RestoreContext {
    bool& flag;
    bool previous;
    bool& forceFlag;
    bool previousForceFlag;
    ~RestoreContext() {
      flag=previous;
      forceFlag=previousForceFlag;
    }
  } restore {calculationOnly_,calculationOnly_,forcesRequested_,forcesRequested_};
  calculationOnly_=calculationOnly || exchangeStep;
  forcesRequested_=forcesRequested;
// Stopwatch is stopped when sw goes out of scope
  auto sw=stopwatch.startStop("4 Calculating (forward loop)");
  bias=0.0;
  work=0.0;

  // Check the input actions to determine if we need to calculate constants that
  // depend on masses and charges
  bool firststep=false;
  for(const auto & ip : inputs) {
    if( ip->firststep ) {
      firststep=true;
    }
  }
  if( firststep ) {
    for(const auto & ip : inputs) {
      ip->firststep=false;
    }
  }

  forwardLoop++;
  // the atoms are new: a launch that was not used (after an error) is not valid any more
  atomsVersion++;
  if(useLaunch) {
    prepareLaunch();
  }
  // the counter is incremented at the top of the loop so that the labels of the
  // detailed timers stay aligned also after the actions skipped with continue
  int iaction=-1;
// calculate the active actions in order (assuming *backward* dependence)
  for(const auto & pp : actionSet) {
    iaction++;
    Action* p(pp.get());
    plumed_assert(p);
    ActionScope actionScope(*this,p);
    try {
      if(p->isActive()) {
// Stopwatch is stopped when sw goes out of scope.
// We explicitly declare a Stopwatch::Handler here to allow for conditional initialization.
        Stopwatch::Handler swh;
        if(detailedTimers) {
          auto actionNumberLabel=std::to_string(iaction);
          const unsigned m=actionSet.size();
          unsigned k=0;
          unsigned n=1;
          while(n<m) {
            n*=10;
            k++;
          }
          auto spaces=std::string(k-actionNumberLabel.length(),' ');
          swh=stopwatch.startStop("4A " + spaces + actionNumberLabel+" "+p->getLabel());
        }
        ActionWithValue*av=p->castToActionWithValue();
        ActionAtomistic*aa=p->castToActionAtomistic();
        {
          if(av) {
            av->clearInputForces();
          }
          if(av) {
            av->clearDerivatives();
          }
          if( av && av->calculateOnUpdate() ) {
            continue ;
          }
        }
        // the atoms of a launched action were retrieved before launch()
        bool launched=false;
        if(useLaunch) {
          if(p->launched && p->launchAtomsVersion!=atomsVersion) {
            // an action in between changed the atoms (or the box, which is changed only with them): the work is done again
            p->cancelLaunch();
            p->launched=false;
          }
          launched=p->launched;
        }
        if(aa && !launched) {
          aa->retrieveAtoms();
        }
        if(p->checkNumericalDerivatives()) {
          p->calculateNumericalDerivatives();
        } else {
          p->calculate();
        }
        if(useLaunch) {
          p->launched=false;
          p->forwardLoop=forwardLoop;
          if(aa && aa->modifiesGlobalAtoms) {
            atomsVersion++;
          }
          // the actions that were waiting for this one are started
          launchReady(iaction);
        }
        traceActionNonFinite(actionSet,*p,step,"forward",true,false,comm);

        // This retrieves components called bias
        if(av) {
          av->setCalculatedAtThisStep();
          bias+=av->getOutputQuantity("bias");
          work+=av->getOutputQuantity("work");
          av->setGradientsIfNeeded();
        }
        // This makes all values that depend on the (fixed) masses and charges constant
        if( firststep ) {
          p->setupConstantValues( true );
        }
        ActionWithVirtualAtom*avv=p->castToActionWithVirtualAtom();
        if(avv) {
          avv->setGradientsIfNeeded();
        }
      }
    } catch(...) {
      plumed_error_nested() << "An error happened while calculating " << p->getLabel();
    }
  }
}

void PlumedMain::justApply() {
  backwardPropagate();
  update();
  resetInputs();
}

void PlumedMain::backwardPropagate() {
  if(!active) {
    return;
  }
  int iaction=0;
// Stopwatch is stopped when sw goes out of scope
  auto sw=stopwatch.startStop("5 Applying (backward loop)");
// apply them in reverse order
  for(auto pp=actionSet.rbegin(); pp!=actionSet.rend(); ++pp) {
    const auto & p(pp->get());
    if(p->isActive()) {
      ActionScope actionScope(*this,p);

// Stopwatch is stopped when sw goes out of scope.
// We explicitly declare a Stopwatch::Handler here to allow for conditional initialization.
      Stopwatch::Handler swh;
      if(detailedTimers) {
        auto actionNumberLabel=std::to_string(iaction);
        const unsigned m=actionSet.size();
        unsigned k=0;
        unsigned n=1;
        while(n<m) {
          n*=10;
          k++;
        }
        auto spaces=std::string(k-actionNumberLabel.length(),' ');
        swh=stopwatch.startStop("5A " + spaces + actionNumberLabel+" "+p->getLabel());
      }

      p->apply();
      traceActionNonFinite(actionSet,*p,step,"backward",false,true,comm);
    }
    iaction++;
  }
}

void PlumedMain::update() {
  plumed_massert(evaluationMode_==0,"auxiliary evaluation mode does not permit update");
  if(!active) {
    checkpointing.atStepEnd();
    return;
  }

// Some MD engines repeat the first force evaluation during startup (see #1690).
// Warn on that step, retaining the error for repeated updates after advancing.
  if(lastUpdateStep && *lastUpdateStep==step) {
    std::string message="update() called more than once at step "+std::to_string(step)+", this most likely leads to incorrect results";
    if(firstUpdateStep) {
      log<<"WARNING: "<<message<<"\n";
    } else {
      plumed_merror(message);
    }
  } else if(lastUpdateStep) {
    firstUpdateStep=false;
  }
  lastUpdateStep=step;

// Stopwatch is stopped when sw goes out of scope
  auto sw=stopwatch.startStop("6 Update");

// update step (for statistics, etc)
  updateFlags.push(true);
  for(const auto & p : actionSet) {
    p->beforeUpdate();
    if(p->isActive() && p->checkUpdate() && updateFlagsTop()) {
      ActionWithValue* av=p->castToActionWithValue();
      if( av && av->calculateOnUpdate() ) {
        p->prepare();
        if(!hasArgumentWithNoValues(p.get())) {
          p->calculate();
        }
      } else {
        p->update();
      }
    }
  }
  // an UPDATE_IF block that is not closed with END extends to the end of the input,
  // so more than one flag can be left here. Extra END lines are rejected when reading the input.
  if(updateFlags.empty()) {
    plumed_merror("non matching changes in the update flags");
  }
  while(!updateFlags.empty()) {
    updateFlags.pop();
  }
// Check that no action has told the calculation to stop
  if(stopNow) {
    if(stopFlag) {
      stopFlag.set(int(1));
    } else {
      plumed_merror("your md code cannot handle plumed stop events - add a call to plumed.comm(stopFlag,stopCondition)");
    }
  }

// flush by default every 10000 steps
// hopefully will not affect performance
// also if receive checkpointing signal
  if(step%10000==0||doCheckPoint) {
    fflush();
    log.flush();
    for(const auto & p : actionSet) {
      p->fflush();
    }
  }
// invalidate the checkpoint status
// this fix issues like #1428
  doCheckPoint = false;
  checkpointing.atStepEnd();
}

void PlumedMain::loadModule(const std::string& name) {
  ModuleLoader::load(name,dlloader);
}

void PlumedMain::load(const std::string& fileName, const std::vector<std::string>& includeDirs) {
  struct BuildDirectory {
    std::filesystem::path path;
    ~BuildDirectory() {
      if(!path.empty()) {
        std::error_code ec;
        std::filesystem::remove_all(path,ec);
      }
    }
  } buildDirectory;
  if(DLLoader::installed()) {
    std::string libName=fileName;
    size_t n=libName.find_last_of(".");
    std::string extension="";
    std::string base=libName;
    if(n!=std::string::npos && n<libName.length()-1) {
      extension=libName.substr(n+1);
    }
    if(n!=std::string::npos && n<libName.length()) {
      base=libName.substr(0,n);
    }

    if(extension=="cpp") {
      const auto script=config::getPlumedRoot()+"/scripts/mklib.sh";
      plumed_massert(std::filesystem::is_regular_file(pathFromUTF8(script)),
                     "LOAD of C++ source requires mklib; for conda install plumed-mklib");
      libName="./"+base+"."+config::getVersionLong()+"."+config::getModuleBuildID()+"."+config::getSoExt();
// full path command, including environment setup
// this will work even if plumed is not in the execution path or if it has been
// installed with a name different from "plumed"
      if(!includeDirs.empty()) {
        // Separate output paths also prevent dlopen from returning an older
        // image when another Plumed object still owns a previous compilation.
        int created=0;
        if(comm.Get_rank()==0) {
          try {
            std::random_device random;
            // Never reuse a path in this process, even after its directory was
            // removed: an earlier image can still be held by another object.
            static std::atomic<unsigned long long> sequence{0};
            for(unsigned attempt=0; attempt<100; ++attempt) {
              auto candidate=std::filesystem::absolute(base+".load-"+std::to_string(random())+"-"+std::to_string(sequence++));
              if(std::filesystem::create_directory(candidate)) {
                buildDirectory.path=candidate;
                break;
              }
            }
            if(!buildDirectory.path.empty()) {
              libName=(buildDirectory.path/("extension."+config::getSoExt())).string();
              created=1;
            }
          } catch(const std::exception& e) {
            log<<"Cannot create LOAD build directory: "<<e.what()<<"\n";
          }
        }
        // Report root failures on every rank before broadcasting the path.
        comm.Bcast(created,0);
        plumed_massert(created,"Cannot create LOAD build directory next to "+fileName);
        unsigned length=libName.size();
        comm.Bcast(length,0);
        libName.resize(length);
        comm.Bcast(libName,0);
      }
      std::vector<std::string> options;
      if(includeDirs.empty()) {
        options.push_back("-n");
      }
      for(const auto& dir : includeDirs) {
        options.push_back("--include");
        options.push_back(dir);
      }
      options.insert(options.end(), {"-o",libName,fileName});
      // Keep a readable command for logging and the per-command build lock.
      // This string is not executed.
      std::string cmd=config::getEnvCommand()+" "+Tools::quoteForShell(config::getPlumedRoot()+"/scripts/mklib.sh");
      for(const auto& option : options) {
        cmd+=" "+Tools::quoteForShell(option);
      }

      if(std::getenv("PLUMED_LOAD_ACTION_DEBUG")) {
        log<<"Executing: "<<cmd;
      } else {
        log<<"Compiling: "<<fileName<<" to "<<libName;
      }

      if(comm.Get_size()>0) {
        log<<" (only on master node)";
      }
      log<<"\n";

      // On MPI process (intracomm), we use Get_rank to make sure a single process does the compilation
      // Processes from multiple replicas might simultaneously do the compilation.
      int ret=0;
      if(comm.Get_rank()==0) {
        static Tools::CriticalSectionWithKey<std::string> section;
        // This is only locking commands that are running with identical arguments.
        // It is not necessary for correctness (a second mklib would just result in a no op since
        // the library is already there, even if running simultaneously).
        // It however decreases the system load if many threads are used.
        auto s=section.startStop(cmd);
        std::vector<std::string> arguments{"--",config::getPlumedRoot()+"/scripts/mklib.sh"};
        arguments.insert(arguments.end(),options.begin(),options.end());
        ret=Subprocess::run("/bin/bash",arguments, {
          {"PLUMED_ROOT",config::getPlumedRoot()},
          {"PLUMED_VERSION",config::getVersionLong()},
          {"PLUMED_HTMLDIR",config::getPlumedHtmldir()},
          {"PLUMED_INCLUDEDIR",config::getPlumedIncludedir()},
          {"PLUMED_PROGRAM_NAME",config::getPlumedProgramName()},
          {"PLUMED_IS_INSTALLED",config::isInstalled() ? "yes" : "no"}
        });
      }
      comm.Bcast(ret,0);
      if(ret!=0) {
        plumed_error() <<"An error happened while executing command "<<cmd<<"\n";
      }
      comm.Barrier();
    } else {
      plumed_massert(includeDirs.empty(),"INCLUDE_PATH requires a .cpp source file");
      libName=base+"."+config::getSoExt();
    }

    // If we have multiple threads (each holding a Plumed object), each of them
    // will load the library, but each of them will only see actions registered
    // from the owned library
    auto *p=dlloader.load(libName);
    if(!includeDirs.empty()) {
      // Every rank must finish dlopen before the root removes the library.
      comm.Barrier();
    }
    log<<"Loading shared library "<<libName.c_str()<<" at "<<p<<"\n";
    log<<"Here is the list of new actions\n";
    log<<"\n";
    for(const auto & a : actionRegister().getKeysWithDLHandle(p)) {
      log<<a<<"\n";
    }
    log<<"\n";
  } else {
    plumed_error()<<"While loading library "<< fileName << " loading was not enabled, please check if dlopen was found at configure time";
  }
}

void PlumedMain::resetInputs() {
  for(const auto & ip : inputs) {
    if( ip->isActive() && ip->hasBeenSet() ) {
      ip->reset();
    }
  }
}

double PlumedMain::getBias() const {
  return bias;
}

double PlumedMain::getWork() const {
  return work;
}

double PlumedMain::getMDForcesScale() const {
  const auto* positions=actionSet.selectWithLabel<ActionToPutData*>("posx");
  return positions && positions->isActive() ? positions->forceScale : 1.0;
}

void PlumedMain::workNotComputedBy(const Action& action,const std::string& hint) {
  workNotComputed.push_back(action.getName()+" "+action.getLabel()+(hint.empty() ? "" : " ("+hint+")"));
}

FILE* PlumedMain::fopen(const char *path, const char *mode) {
  std::string mmode(mode);
  std::string ppath(path);
  if(ppath=="/dev/null") {
    ppath=FileBase::nullDevice;
  }
  std::string ppathsuf=ppath+getSuffix();
  FILE*fp=fopenUTF8(ppathsuf,mmode.c_str());
  if(!fp) {
    fp=fopenUTF8(ppath,mmode.c_str());
  }
  if(!fp) {
    plumed_error() << "file " << ppath << " cannot be found";
  }
  return fp;
}

int PlumedMain::fclose(FILE*fp) {
  return std::fclose(fp);
}

std::string PlumedMain::cite(const std::string&item) {
  return citations.cite(item);
}

void PlumedMain::fflush() {
  for(const auto  & p : files) {
    p->flush();
  }
}

void PlumedMain::insertFile(FileBase&f) {
  files.insert(&f);
}

void PlumedMain::eraseFile(FileBase&f) {
  files.erase(&f);
}

void PlumedMain::stop() {
  stopNow=true;
}

void PlumedMain::runJobsAtEndOfCalculation() {
  for(const auto & p : actionSet) {
    ActionWithValue* av=dynamic_cast<ActionWithValue*>(p.get());
    if( av && av->calculateOnUpdate() ) {
      p->activate();
    }
  }
  for(const auto & p : actionSet) {
    ActionPilot* ap=dynamic_cast<ActionPilot*>(p.get());
    ActionWithValue* av=dynamic_cast<ActionWithValue*>(p.get());
    if( av && av->calculateOnUpdate() ) {
      p->prepare();
      if(!hasArgumentWithNoValues(p.get())) {
        p->calculate();
      }
    } else if( ap && ap->doOnFinalStep() ) {
      p->update();
    } else {
      p->runFinalJobs();
    }
  }
}

unsigned PlumedMain::increaseReferenceCounter() noexcept {
  return ++referenceCounter;
}

unsigned PlumedMain::decreaseReferenceCounter() noexcept {
  return --referenceCounter;
}

unsigned PlumedMain::useCountReferenceCounter() const noexcept {
  return referenceCounter;
}

bool PlumedMain::valueExists( const std::string& name ) const {
  for(const auto & p : inputs) {
    if( p->getLabel()==name ) {
      return true;
    }
  }
  return false;
}

void PlumedMain::setInputValue( const std::string& name, const unsigned& start, const unsigned& stride, const TypesafePtr & val ) {
  bool found=false;
  for(const auto & pp : inputs) {
    if( pp->setValuePointer( name, val ) ) {
      pp->setStart(name, start);
      pp->setStride(name, stride);
      found=true;
      break;
    }
  }
  plumed_massert( found, "found no action to set named " + name );
}

void PlumedMain::setInputForce( const std::string& name, const TypesafePtr & val ) {
  bool found=false;
  for(const auto & pp : inputs) {
    if( pp->setForcePointer( name, val ) ) {
      found=true;
      break;
    }
  }
  plumed_massert( found, "found no action to set named " + name );
}

void PlumedMain::setUnits( const bool& natural, const Units& u ) {
  passtools->usingNaturalUnits = natural;
  passtools->units=u;
  std::vector<ActionToPutData*> idata = actionSet.select<ActionToPutData*>();
  for(const auto & ip : idata) {
    ip->updateUnits( passtools.get() );
  }
  for(const auto & p : actionSet ) {
    p->resetStoredTimestep();
  }
}

void PlumedMain::startStep() {
  for(const auto & ip : inputs) {
    ip->resetForStepStart();
  }
}

void PlumedMain::writeBinary(std::ostream&o)const {
  for(const auto & ip : inputs) {
    ip->writeBinary(o);
  }
}

void PlumedMain::readBinary(std::istream&i) {
  for(const auto & ip : inputs) {
    ip->readBinary(i);
  }
}

void PlumedMain::setEnergyValue( const std::string& name ) {
  name_of_energy = name;
}

int PlumedMain::getRealPrecision() const {
  return passtools->getRealPrecision();
}

bool PlumedMain::usingNaturalUnits() const {
  return passtools->usingNaturalUnits;
}

const Units& PlumedMain::getUnits() {
  return passtools->units;
}

PlumedMain::DeprecatedAtoms& PlumedMain::getAtoms() {
  return datoms;
}

void PlumedMain::plumedQuantityToMD( const std::string& unit, const double& eng, const TypesafePtr & m) const {
  passtools->double2MD( eng/passtools->getUnitConversion(unit),m );
}

double PlumedMain::MDQuantityToPLUMED( const std::string& unit, const TypesafePtr & m) const {
  double x=passtools->MD2double(m);
  return x*passtools->getUnitConversion(unit);
}

double PlumedMain::DeprecatedAtoms::getKBoltzmann() const {
  if( plumed.usingNaturalUnits() ) {
    return 1.0;
  }
  return kBoltzmann/plumed.getUnits().getEnergy();
}

double PlumedMain::DeprecatedAtoms::getKbT() const {
  ActionForInterface* kb=plumed.getActionSet().selectWithLabel<ActionForInterface*>("kBT");
  if( kb ) {
    return (kb->copyOutput(0))->get();
  }
  return 0.0;
}

int PlumedMain::DeprecatedAtoms::getNatoms() const {
  std::vector<ActionToPutData*> atpd=plumed.getActionSet().select<ActionToPutData*>();
  for(const auto & pp : atpd ) {
    if( pp->getRole()=="x" ) {
      return (pp->copyOutput(0))->getShape()[0];
    }
  }
  return 0;
}

bool PlumedMain::DeprecatedAtoms::usingNaturalUnits() const {
  return plumed.usingNaturalUnits();
}

void PlumedMain::DeprecatedAtoms::setCollectEnergy(bool b) const {
  plumed.readInputWords( Tools::getWords(plumed.MDEngine + "_energy: ENERGY"), false );
  plumed.setEnergyValue( plumed.MDEngine + "_energy" );
}

double PlumedMain::DeprecatedAtoms::getEnergy() const {
  ActionToPutData* av = plumed.getActionSet().selectWithLabel<ActionToPutData*>( plumed.MDEngine + "_energy" );
  return (av->copyOutput(0))->get();
}

void PlumedMain::activateParseOnlyMode() {
  doParseOnly=true;
}

bool PlumedMain::parseOnlyMode() const {
  return doParseOnly;
}

void PlumedMain::getKeywordsForAction( const std::string& action, Keywords& keys ) const {
  actionRegister().getKeywords( dlloader.getHandles(), action, keys );
}

bool PlumedMain::checkAction(const std::string& action) const {
  return actionRegister().check(dlloader.getHandles(),action);
}

bool PlumedMain::resolveAction(const std::string& action) {
  return checkAction(action) || (autoloadModules && ModuleLoader::loadAction(action,dlloader));
}

const std::vector<void*>& PlumedMain::getLoadedLibraryHandles() const {
  return dlloader.getHandles();
}
#ifdef __PLUMED_HAS_PYTHON
// This is here to stop cppcheck throwing an error
#endif

#ifdef __PLUMED_HAS_DLADDR
// This is here to stop cppcheck throwing an error
#endif

}

//////////////////////////////////////////////////////////////////////////////////////////////////////////////////
