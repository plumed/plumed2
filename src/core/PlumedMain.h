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
#ifndef __PLUMED_core_PlumedMain_h
#define __PLUMED_core_PlumedMain_h

#include "WithCmd.h"
#include "ModuleLoader.h"
#include "tools/ForwardDecl.h"
#include <cstdio>
#include <string>
#include <vector>
#include <set>
#include <stack>
#include <memory>
#include <map>
#include <atomic>
#include <cstdint>
#include <optional>

// !!!!!!!!!!!!!!!!!!!!!!    DANGER   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!11
// THE FOLLOWING ARE DEFINITIONS WHICH ARE NECESSARY FOR DYNAMIC LOADING OF THE PLUMED KERNEL:
// This section should be consistent with the Plumed.h file.
// Since the Plumed.h file may be included in host MD codes, **NEVER** MODIFY THE CODE DOWN HERE

/* Generic function pointer */
typedef void (*plumed_function_pointer)(void);

/* Holder for function pointer */
typedef struct {
  plumed_function_pointer p;
} plumed_function_holder;

// END OF DANGER
////////////////////////////////////////////////////////////

namespace PLMD {
namespace h5table {
class Backend;
}
class Action;



class ActionAtomistic;
class ActionPilot;
class ActionForInterface;
class Log;
class Atoms;
class ActionSet;
class Checkpointing;
class DLLoader;
class Communicator;
class Stopwatch;
class Citations;
class ExchangePatterns;
class FileBase;
class TypesafePtr;
class IFile;
class Units;
class Keywords;
class DataPassingTools;

/**
Main plumed object.
In MD engines this object is not manipulated directly but it is wrapped in
plumed or PLMD::Plumed objects. Its main method is cmd(),
which defines completely the external plumed interface.
It does not contain any static data.
*/
class PlumedMain:
  public WithCmd {
/// Destroyed after all members, including actions and their per-object handles.
/// In particular this also covers exceptions thrown during construction.
  ModuleLoader::Lifetime moduleLifetime;
/// Pointers to files opened in actions associated to this object.
/// Notice that with the current implementation this should precede actions in
/// this structure. Indeed, this should be destroyed *after* all the actions allocated
/// in this PlumedMain object have been destroyed.
  std::set<FileBase*> files;
/// Forward declaration.
  ForwardDecl<Communicator> comm_fwd;
  friend class Action;
public:
/// Communicator for plumed.
/// Includes all the processors used by plumed in this replica.
/// See Action::comm.
  Communicator&comm=*comm_fwd;

private:
  class DeprecatedAtoms {
  private:
    PlumedMain & plumed;
  public:
    explicit DeprecatedAtoms(PlumedMain& p): plumed(p) {}
    [[deprecated("Use Action::getKBoltzmann().")]]
    double getKBoltzmann() const ;
    [[deprecated("Use Action::getkBT() N.B. this function also reads the TEMP keyword from the input for you.")]]
    double getKbT() const ;
    [[deprecated]]
    int getNatoms() const ;
    [[deprecated("Use Action::usingNaturalUnits().")]]
    bool usingNaturalUnits() const ;
    [[deprecated]]
    void setCollectEnergy(bool b) const;
    [[deprecated]]
    double getEnergy() const ;
  };
/// Forward declaration.
  ForwardDecl<DeprecatedAtoms> datoms_fwd;
/// Object containing old bits of atoms that are used by many folks
  DeprecatedAtoms&    datoms=*datoms_fwd;
/// Forward declaration.
  ForwardDecl<Communicator> multi_sim_comm_fwd;
public:
  DeprecatedAtoms& getAtoms();
/// Communicator between replicas.
/// Valid only on process 0 of comm; MPI_COMM_SELF elsewhere.
/// See Action::multi_sim_comm.
  Communicator&multi_sim_comm=*multi_sim_comm_fwd;

private:
/// The wrapper calls the same interpreter while it owns the exception translation.
  friend class PlumedMainCommand;
  void cmdInternal(std::string_view key,const TypesafePtr& val);

/// Error handler.
/// Pointer to a function that is called an exception thrown within
/// the library is about to leave the library.
/// Can be used to remap exceptions in case the plumed wrapper was compiled
/// with a different version of the C++ standard library.
/// Should only be called from \ref plumed_plumedmain_cmd().
  typedef struct {
    void* ptr;
    void(*handler)(void* ptr,int code,const char*);
  } plumed_error_handler;

  plumed_error_handler error_handler= {NULL,NULL};

  bool nestedExceptions=false;

  friend class h5table::Backend;
/// Module lookup for unlinked I/O during action construction.
  static PlumedMain* actionInputClient();
/// Keep extensions loaded while actions, checkpointing and the log are destroyed.
  ForwardDecl<DLLoader> dlloader_fwd;
  DLLoader& dlloader=*dlloader_fwd;
  const bool autoloadModules=ModuleLoader::onDemand();

  std::unique_ptr<WithCmd> cltool;

  std::unique_ptr<WithCmd> grex;
/// UTF-8 JSON snapshot for the two-call metadata transfer (API version 11).
/// The length query refreshes this from the live registry; the copy command
/// transfers exactly that many bytes, one unsigned byte per int, without a
/// terminator. Keeping the snapshot on this object makes intervening registry
/// changes harmless. The caller owns its destination buffer.
  std::string inputBuilderMetadataJSON;
/// Flag to avoid double initialization
  bool  initialized=false;
/// True if OpenMP::lockNumThreads() was called at init (it is undone in the destructor)
  bool numThreadsLocked=false;
/// Number of OpenMP threads set by the MD code with setNumOMPthreads (0 if it did not set it)
  unsigned numThreadsFromEngine=0;
/// Name of MD engine
  std::string MDEngine{"mdcode"};

/// Forward declaration.
  ForwardDecl<Log> log_fwd;
/// Log stream
  Log& log=*log_fwd;

/// Forward declaration.
/// Should be placed after log since its constructor takes a log reference as an argument.
  ForwardDecl<Stopwatch> stopwatch_fwd;
  Stopwatch& stopwatch=*stopwatch_fwd;

/// Forward declaration.
  ForwardDecl<Citations> citations_fwd;
/// tools/Citations.holder
  Citations& citations=*citations_fwd;

/// Forward declaration.
  ForwardDecl<Checkpointing> checkpointing_fwd;
public:
/// Exact-restart checkpoint, see CHECKPOINT.
  Checkpointing& checkpointing=*checkpointing_fwd;
private:

/// Present step number.
  long long int step=0;

/// Step at which update() was last called.
/// Repeated updates warn on the first update step for MD startup compatibility,
/// and raise an error on subsequent steps (see issues #512 and #1690).
  std::optional<long long int> lastUpdateStep;
/// Cleared permanently once an update is performed at a different step.
  bool firstUpdateStep=true;

/// Condition for plumed to be active.
/// At every step, PlumedMain is checking if there are Action's requiring some work.
/// If at least one Action requires some work, this variable is set to true.
  bool active=false;

/// Name of the input file
  std::string plumedDat;

/// End of input file.
/// Set to true to terminate reading
  bool endPlumed=false;

/// Forward declaration.
  ForwardDecl<ActionSet> actionSet_fwd;
/// Set of actions found in plumed.dat file
  ActionSet& actionSet=*actionSet_fwd;

/// These are tools to pass data to PLUMED
  std::unique_ptr<DataPassingTools> passtools;

/// Vector of actions that are passed data from the MD code
  std::vector<ActionForInterface*> inputs;

/// Set of Pilot actions.
/// These are the action the, if they are Pilot::onStep(), can trigger execution
  std::vector<ActionPilot*> pilots;

/// Suffix string for file opening, useful for multiple simulations in the same directory
  std::string suffix;

/// The total bias (=total energy of the restraints)
  double bias=0.0;

/// The total work.
/// This computed by accumulating the change in external potentials.
  double work=0.0;
/// The time-dependent biases whose work is not computed: they are listed in a warning
/// the first time the MD code asks for the work (getWork)
  std::vector<std::string> workNotComputed;
  bool workNotComputedWarned=false;

/// Forward declaration.
  ForwardDecl<ExchangePatterns> exchangePatterns_fwd;
/// Class of possible exchange patterns, used for BIASEXCHANGE but also for future parallel tempering
  ExchangePatterns& exchangePatterns=*exchangePatterns_fwd;

/// Set to true if on an exchange step
  bool exchangeStep=false;

/// Flag for restart
  bool restart=false;

/// Flag for checkpointig
  bool doCheckPoint=false;

/// A string that holds the name of the action that gets the energy from the MD
/// code.  Set empty if energy is not used.
  std::string name_of_energy{""};

/// This sets up the values that are set from the MD code
  void startStep();

/// This sets up the vector that contains the interface to the MD code
  void setupInterfaceActions();

/// Flag for parse only mode -- basically just forces restart to turn off
  bool doParseOnly=false;

private:
/// Forward declaration.
  ForwardDecl<TypesafePtr> stopFlag_fwd;
public:
/// Stuff to make plumed stop the MD code cleanly
  TypesafePtr& stopFlag=*stopFlag_fwd;
  bool stopNow=false;

/// Stack for update flags.
/// Store information used in class \ref generic::UpdateIf
  std::stack<bool> updateFlags;

public:
/// This determines if the user has created a value to hold the quantity that is being passed
  bool valueExists( const std::string& name ) const ;

/// This sets the value with a particular name to the pointer to the data in the MD code
  void setInputValue( const std::string& name, const unsigned& start, const unsigned& stride, const TypesafePtr & val );

/// This sets the forces with a particular name to the pointer to the data in the MD code
  void setInputForce( const std::string& name, const TypesafePtr & val );

/// This updates the units of the input quantities
  void setUnits( const bool& natural, const Units& u );

/// Flag to switch off virial calculation (for debug and MD codes with no barostat)
  bool novirial=false;

/// Flag to switch on detailed timers
  bool detailedTimers=false;

/// GpuDevice Identifier
  int gpuDeviceId=-1;

private:
/// Some action asked for Action::launch(), see Action::setLaunchable().
/// Until then the forward loop does nothing more than before
  bool useLaunch=false;
/// Counts the forward loops, see Action::forwardLoop
  std::uint64_t forwardLoop=0;
/// Internal evaluation context; no additional MD command or API version is needed.
  bool calculationOnly_=false;
/// Explicit early context: 0 normal, 1 auxiliary forces, 2 full auxiliary potential.
  int evaluationMode_=0;
/// Action executing prepare/calculate/apply, including recursive preparation.
  Action* currentAction_=nullptr;
  class ActionScope {
    Action*& slot_;
    Action* previous_;
  public:
    ActionScope(PlumedMain& main,Action* action): slot_(main.currentAction_),previous_(slot_) {
      slot_=action;
    }
    ~ActionScope() {
      slot_=previous_;
    }
    ActionScope(const ActionScope&)=delete;
    ActionScope& operator=(const ActionScope&)=delete;
  };

/// State freezing and force propagation are independent for shell iterations.
  bool forcesRequested_=true;
/// Incremented at each forward loop, and when an action that changes the shared positions of the atoms has been calculated
  std::uint64_t atomsVersion=0;
/// Positions in actionSet of the active launchable actions not launched yet in this forward loop,
/// and of the active actions that move the atoms (both increasing)
  std::vector<std::size_t> launchQueue;
  std::vector<std::size_t> launchBarriers;
/// Fills launchQueue and launchBarriers at the start of the forward loop
  void prepareLaunch();
/// Called when the action at position done has been calculated: calls Action::launch() for the actions
/// of launchQueue whose dependencies have all been calculated, up to the next action that moves the atoms
  void launchReady(std::size_t done);
public:
/// Number of replicas, and the index of this one, as seen from every rank.
/// Set by updateReplicaIdentity(); see getNumberOfReplicas().
  int nReplicas=1;
  int replicaIndex=0;

/// Generic map string -> double
/// intended to pass information across Actions
  std::map<std::string,double> passMap;

/// Add a citation, returning a string containing the reference number, something like "[10]"
  std::string cite(const std::string&);

/// Get number of threads that can be used by openmp
  unsigned getNumThreads()const;

/// Get a reasonable number of threads so as to access to an array of size s located at x
  template<typename T>
  unsigned getGoodNumThreads(const T*x,unsigned s)const;

/// Get a reasonable number of threads so as to access to vector v;
  template<typename T>
  unsigned getGoodNumThreads(const std::vector<T> & v)const;

public:
  PlumedMain();
// this is to access to WithCmd versions of cmd (allowing overloading of a virtual method)
  using WithCmd::cmd;
  /**
   cmd method, accessible with standard Plumed.h interface.
   \param key The name of the command to be executed.
   \param val The argument of the command to be executed.
   It is called as plumed_cmd() or as PLMD::Plumed::cmd()
   It is the interpreter for plumed commands. It basically contains the definition of the plumed interface.
   If you want to add a new functionality to the interface between plumed
   and an MD engine, this is the right place
   Notice that this interface should always keep retro-compatibility
  */
  void cmd(std::string_view key,const TypesafePtr & val) override;
  ~PlumedMain();
  /**
    Turn on parse only mode to deactivate restart in all actions.
    This is only used by plumed driver --parse-only
  */
  void activateParseOnlyMode();
  /**
    This checks if parse only mode is active and turns off any restart.
  */
  bool parseOnlyMode() const ;
  /**
    Read an input file.
    \param str name of the file
  */
  void readInputFile(const std::string & str);
  /**
    Read an input file.
    \param ifile
  */
  void readInputFile(IFile & ifile);
  /**
    Read an input string.
    \param str name of the string
  */
  void readInputWords(const std::vector<std::string> &  str, const bool& before_init);

  /**
    Read an input string.
    \param str name of the string
    At variance with readInputWords(), this is splitting the string into words
  */
  void readInputLine(const std::string & str, const bool& before_init=false);

  /**
    Read an input buffer.
    \param str name of the string
    Same as readInputFile, but first write str on a temporary file and then read
    that files. At variance with readInputLine, it can take care of comments and
    continuation lines.
  */
  void readInputLines(const std::string & str);

  /**
    Initialize the object.
    Should be called once.
  */
  void init();
  /**
    Prepare the calculation.
    Here it is checked which are the active Actions and communication of the relevant atoms is initiated.
    Shortcut for prepareDependencies() + shareData()
  */
  void prepareCalc();
  /**
    Prepare the list of active Actions and needed atoms.
    Scan the Actions to see which are active and which are not, so as to prepare a list of
    the atoms needed at this step.
  */
  void prepareDependencies();
  /**
    Ensure that all the atoms are shared.
    This is used in GREX to ensure that we transfer all the positions from the MD code to PLUMED.
  */
  void shareAll();
  /**
    Share the needed atoms.
    In asynchronous implementations, this method sends the required atoms to all the plumed processes,
    without waiting for the communication to complete.
  */
  void shareData();
  /**
    Perform the calculation.
    Shortcut for waitData() + justCalculate() + justApply().
    Equivalently: waitData() + justCalculate() + backwardPropagate() + update().
  */
  void performCalc();
  /**
    Perform the calculation without update()
    Shortcut for: waitData() + justCalculate() + backwardPropagate()
  */
  void performCalcNoUpdate();
  /**
    Perform the calculation without backpropagation nor update()
    Shortcut for: waitData() + justCalculate()
  */
  void performCalcNoForces();
  /**
    Complete PLUMED calculation.
    Shortcut for prepareCalc() + performCalc()
  */
  void calc();
  /**
    Scatters the needed atoms.
    In asynchronous implementations, this method waits for the communications started in shareData()
    to be completed. Otherwise, just send around needed atoms.
  */
  void waitData();
  /**
    Perform the forward loop on active actions.
  */
  void justCalculate(bool calculationOnly=false, bool forcesRequested=true);
/// Whether this forward evaluation must leave persistent action state unchanged.
  bool isCalculationOnly() const {
    return calculationOnly_ || exchangeStep || evaluationMode_!=0;
  }
  bool areForcesRequested() const {
    return forcesRequested_;
  }
  void setEvaluationMode(int mode);
  int getEvaluationMode() const {
    return evaluationMode_;
  }
  /**
    Backward propagate and update.
    Shortcut for backwardPropagate() + update()
    I leave it here for backward compatibility
  */
  void justApply();
  /**
    Perform the backward loop on active actions.
    Needed to apply the forces back.
  */
  void backwardPropagate();
  /**
    Call the update() method.
  */
  void update();
  /**
    If there are calculations that need to be done at the very end of the calculations this
    makes sures they are done
  */
  /**
    This function does clearInputForces for the list of atoms that have a force on them. This
    is an optimisation to prevent calling std::fill over a large array
  */
  void resetInputs();
  void runJobsAtEndOfCalculation();
/// Reference to the list of Action's
  const ActionSet & getActionSet()const;
/// Referenge to the log stream
  Log & getLog();
/// Return the number of the step
  long long int getStep()const {
    return step;
  }
/// Stop the run
  void exit(int c=0);
/// Load a shared library
  void load(const std::string&, const std::vector<std::string>& includeDirs = {});
  void loadModule(const std::string&);
/// Get the suffix string
  const std::string & getSuffix()const;
/// Set the suffix string
  void setSuffix(const std::string&);
/// get the value of the bias
  double getBias()const;
/// get the value of the work
  double getWork()const;
/// Product of multipliers applied to the MD forces in the latest calculation
  double getMDForcesScale() const;
/// Called by a time-dependent bias that does not compute its work (e.g. METAD without CALC_WORK):
/// if the MD code asks for the work, a warning says that it is not complete.
/// The hint is added to the warning (e.g. "use CALC_WORK").
  void workNotComputedBy(const Action& action,const std::string& hint="");
/// Opens a file.
/// Similar to plain fopen, but, if it finds an error in opening the file, it also tries with
/// path+suffix.  This trick is useful for multiple replica simulations.
  FILE* fopen(const char *path, const char *mode);
/// Closes a file opened with PlumedMain::fopen()
  int fclose(FILE*fp);
/// Insert a file
  void insertFile(FileBase&);
/// Erase a file
  void eraseFile(FileBase&);
/// Get the files currently registered with insertFile()
  const std::set<FileBase*> & getFiles()const {
    return files;
  }
/// Flush all files
  void fflush();
/// Check if restarting
  bool getRestart()const;
/// Set restart flag
  void setRestart(bool f) {
    if(!doParseOnly) {
      restart=f;
    }
  }
/// Check if checkpointing
  bool getCPT()const;
/// Set exchangeStep flag
  void setExchangeStep(bool f);
/// Get exchangeStep flag
  bool getExchangeStep()const;
/// Stop the calculation cleanly (both the MD code and plumed)
  void stop();
/// Enforce active flag.
/// This is a (bit dirty) hack to solve a bug. When there is no active ActionPilot,
/// several shortcuts are used. However, these shortcuts can block GREX module.
/// This function allows to enforce active plumed when doing exchanges,
/// thus fixing the bug.
  void resetActive(bool active);

/// Access to exchange patterns
  ExchangePatterns& getExchangePatterns() {
    return exchangePatterns;
  }

/// Push a state to update flags
  void updateFlagsPush(bool);
/// Pop a state from update flags
  void updateFlagsPop();
/// Get top of update flags
  bool updateFlagsTop();
/// Set end of input file
  void setEndPlumed();
/// Get the value of the end plumed flag
  bool getEndPlumed() const ;
/// Get the value of the gpuDeviceId
  int getGpuDeviceId() const ;
/// Get the name of the MD engine (cmd "setMDEngine")
  const std::string& getMDEngine() const ;
/// Number of replicas in a multi-replica simulation (1 otherwise).
/// Unlike multi_sim_comm.Get_size(), this is correct on every rank of a replica,
/// not only on the rank that received the inter-replica communicator.
  int getNumberOfReplicas() const ;
/// Index of this replica, in [0, getNumberOfReplicas()). Correct on every rank.
  int getReplicaIndex() const ;
/// Recompute getNumberOfReplicas() and getReplicaIndex() from multi_sim_comm.
/// Collective over intra, the intra-replica communicator. Called from init() and
/// from GREX init, so the result does not depend on which the engine calls first.
  void updateReplicaIdentity(Communicator& intra);
/// Call error handler.
/// Should only be called from \ref plumed_plumedmain_cmd().
/// If the error handler was not set, returns false.
  bool callErrorHandler(int code,const char* msg)const;
private:
  std::atomic<unsigned> referenceCounter{};
public:
/// Atomically increase reference counter and return the new value
  unsigned increaseReferenceCounter() noexcept;
/// Atomically decrease reference counter and return the new value
  unsigned decreaseReferenceCounter() noexcept;
/// Report the reference counter
  unsigned useCountReferenceCounter() const noexcept;
  void enableNestedExceptions();
  bool getNestedExceptions()const {
    return nestedExceptions;
  }
/// Check if there is active input in the action set
  bool inputsAreActive() const ;
/// Transfer information from input MD code
  void writeBinary(std::ostream&)const;
  void readBinary(std::istream&);
/// Used to set the name of the action that holds the energy
  void setEnergyValue( const std::string& name );
/// Get the real preicision
  int getRealPrecision() const;
/// Are we using natural units
  bool usingNaturalUnits() const ;
/// Get the units that are being used
  const Units& getUnits();
/// Take an energy that is calculated by PLUMED and pass it to a typesafe pointer
/// that the MD code can access.
  void plumedQuantityToMD( const std::string& unit, const double& eng, const TypesafePtr & m) const ;
/// Take a typesafe pointer from the MD code and convert it to a double
  double MDQuantityToPLUMED( const std::string& unit, const TypesafePtr & m) const ;
/// Get the keywords for a particular action
  void getKeywordsForAction( const std::string& action, Keywords& keys ) const ;
/// Check if the input has been initialized
  bool hasBeenInitialized() const ;
/// Check if an action with the given name has been registered by default or LOADed
  bool checkAction(const std::string& action) const;
/// Look up an action requested by input or a shortcut, loading its extension when enabled.
  bool resolveAction(const std::string& action);
  bool isOnDemandLoadingEnabled() const {
    return autoloadModules;
  }
/// Handles of libraries visible to this PLUMED instance, for plugin registers.
  const std::vector<void*>& getLoadedLibraryHandles() const;
};

/////
// FAST INLINE METHODS:

inline
const ActionSet & PlumedMain::getActionSet()const {
  return actionSet;
}

inline
const std::string & PlumedMain::getSuffix()const {
  return suffix;
}

inline
void PlumedMain::setSuffix(const std::string&s) {
  suffix=s;
}

inline
bool PlumedMain::getRestart()const {
  return restart;
}

inline
bool PlumedMain::getCPT()const {
  return doCheckPoint;
}

inline
void PlumedMain::setExchangeStep(bool s) {
  exchangeStep=s;
}

inline
bool PlumedMain::getExchangeStep()const {
  return exchangeStep;
}

inline
void PlumedMain::resetActive(bool setactive) {
  active=setactive;
}

inline
void PlumedMain::updateFlagsPush(bool on) {
  updateFlags.push(on);
}

inline
void PlumedMain::updateFlagsPop() {
  updateFlags.pop();
}

inline
bool PlumedMain::updateFlagsTop() {
  return updateFlags.top();
}

inline
void PlumedMain::setEndPlumed() {
  endPlumed=true;
}

inline
bool PlumedMain::getEndPlumed() const {
  return endPlumed;
}

inline
int PlumedMain::getGpuDeviceId() const {
  return gpuDeviceId;
}

inline
const std::string& PlumedMain::getMDEngine() const {
  return MDEngine;
}

inline
int PlumedMain::getNumberOfReplicas() const {
  return nReplicas;
}

inline
int PlumedMain::getReplicaIndex() const {
  return replicaIndex;
}

inline
bool PlumedMain::callErrorHandler(int code,const char* msg)const {
  if(error_handler.handler) {
    error_handler.handler(error_handler.ptr,code,msg);
    return true;
  } else {
    return false;
  }
}

inline
bool PlumedMain::hasBeenInitialized() const {
  return initialized;
}


}

#endif

