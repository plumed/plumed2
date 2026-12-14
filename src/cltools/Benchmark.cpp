/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2019-2026 The plumed team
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
#include "CLTool.h"
#include "core/CLToolRegister.h"
#include "mpiwrap/mpiwrap.h"
#include "tools/Communicator.h"
#include "tools/Tools.h"
#include "config/Config.h"
#include "tools/PlumedHandle.h"
#include "tools/Stopwatch.h"
#include "tools/Log.h"
#include "tools/DLLoader.h"
#include "tools/Random.h"
#include "tools/TrajectoryParser.h"
#include "tools/AtomDistribution.h"
#include "tools/AtomDistributionFiles.h"

#include <cstdio>
#include <string>
#include <vector>
#include <fstream>
#include <atomic>
#include <csignal>
#include <cstdio>
#include <algorithm>
#include <array>
#include <chrono>
#include <limits>
#include <numeric>
#include <string_view>
#include <optional>
#include <type_traits>

namespace PLMD {
namespace cltools {

//+PLUMEDOC TOOLS benchmark
/*
benchmark is a lightweight reimplementation of [driver](driver.md) that can be used to run benchmark calculations

The main difference between [driver](driver.md) and benchmark is that benchmark generates a trajectory in memory rather than reading a
trajectory from a file. This approach is better for timing the overhead of the plumed library.  If you do similar benchmarking with driver
the timings you get are dominated by the time spent doing the I/O operations that are required to read the trajectory.

## Basic usage

If you want to use benchmark you first create a sample `plumed.dat` file for testing. For example:

```plumed
WHOLEMOLECULES ENTITY0=1-10000
p: POSITION ATOM=1
RESTRAINT ARG=p.x KAPPA=1 AT=0
```

You can then run this benchmark using the following command:

```plumed
plumed benchmark
```

Notice, that benchmark will read an input file called `plumed.dat` by default.  You can specify a different name for you PLUMED input file
by using the `--plumed` flag.

## Matching an MD workload

Use `--precision float` to pass single-precision positions, masses, charges,
forces, box and virial, as a mixed-precision MD engine would. The default is
`--precision double`. Trajectory generation and conversion to the selected
MD precision happen outside the measured interval.

For a dense synthetic system, scaling both the lattice and the box gives 512
atoms at about 94 atoms/nm³. The independent small displacements keep the
geometry close to the lattice on each frame. Save this example as `dense.dat`:

```plumed
c: COORDINATION GROUPA=1-256 GROUPB=257-512 SWITCH={RATIONAL R_0=0.30 D_MAX=0.45} NLIST NL_CUTOFF=0.55 NL_STRIDE=10
RESTRAINT ARG=c AT=0 KAPPA=1e-6
```

```sh
plumed benchmark --plumed dense.dat --natoms 512 --atom-distribution 'sc|scale 0.22|wiggle 0.002' --precision float
```

To measure neighbor-list rebuilds under MD motion, replay consecutive frames
from an actual simulation. For example, with at least 2000 consecutive frames in
`md.xtc` and an input that requests atoms from that trajectory:

```sh
plumed benchmark --plumed plumed.dat --ixtc md.xtc --nsteps 2000 --precision float --timings-csv timings.csv
```

## Running with a different PLUMED version

If you want to run a benchmark against a previous plumed version in a controlled setting you can do so by using the command:

```plumed
plumed-runtime benchmark --kernel /path/to/lib/libplumedKernel.so
```

If you use this command the version of PLUMED that is in your environment calls the version of the library that is specified using the
`--kernel` flag.  Running the benchmark in this way ensures that you are running in a controlled setting, where systematic errors
in the comparison are minimized.

!!! warning "using plumed-runtime"

    You use the `plumed-runtime` executable here to avoid conflicts between different
    plumed versions. You will find the `plumed-runtime` executable in your path if you are using the non installed version of plumed,
    and in `$prefix/lib/plumed` if you installed plumed in $prefix,.

## Comparing multiple versions

The best way to compare two versions of plumed on the same input is to pass multiple colon-separated kernels as shown below:

```plumed
plumed-runtime benchmark --kernel /path/to/lib/libplumedKernel.so:/path2/to/lib/libplumedKernel.so:this
```

Here `this` means the kernel of the version with which you are running the benchmark. This comparison runs the three
instances simultaneously (alternating them) so that systematic differences in the load of your machine will affect them
to the same extent.

In case the different versions require modified plumed.dat files, or if you simply want to compare
two different plumed input files that compute the same thing, you can also use multiple plumed input files:

```plumed
plumed-runtime benchmark --kernel /path/to/lib/libplumedKernel.so:this --plumed plumed1.dat:plumed2.dat
```

Similarly, you might want to run two different inputs using the same kernel by using an input like this:

```plumed
plumed-runtime benchmark --plumed plumed1.dat:plumed2.dat
```

## Profiling

If you want to attach a profiler to the process on the fly, you might find it convenient to use `--nsteps -1`.
This options ensures that the simulation runs forever unless interrupted with CTRL-C. When interrupted, the result of the timers
should be displayed anyway.
You can also set a maximum time for the calculating by using the `--maxtime` flag.

If you run a profiler when testing multiple PLUMED versions it can be difficult to determine which function is from
each version. We therefore recommended you recompile separate PLUMED instances with a separate C++ namespace (`-DPLMD=PLUMED_version_1`)
so that you will be able to distinguish them. In addition, compiling with `CXXFLAGS="-g -O3"` will make the profiling
report more complete and will likely highlight lines of code that are particularly computationally demanding.

## MPI runs

You can also run a benchmark that emulates a domain decomposition if plumed has been compiled with MPI
and you run with `mpirun` and a command like the one shown below:

```plumed
mpirun -np 4 plumed-runtime benchmark
```

If you load separate PLUMED instances as discussed above, they should all be compiled against the same MPI version.
With thread MPI, Ctrl-C during the benchmark loop stops all ranks after the
current step. With native MPI, PLUMED can handle a stop signal delivered to a
rank, but the launcher may consume Ctrl-C and terminate the job itself.
On POSIX systems the benchmark also accepts `SIGUSR1`. With Open MPI, send
`kill -USR1 <mpirun-pid>` during the benchmark loop to forward a stop request
to the ranks and collect the timings. To use Ctrl-C with Open MPI, launch it
in a separate session and translate the interrupt to `SIGUSR1`. For example,
save this as `mpi-interrupt.py` and run `python3 mpi-interrupt.py mpirun -np 4 plumed benchmark --nsteps -1`:

```python
import signal
import subprocess
import sys

with subprocess.Popen(sys.argv[1:], start_new_session=True) as job:
    signal.signal(signal.SIGINT, lambda *_: job.send_signal(signal.SIGUSR1))
    sys.exit(job.wait())
```

Since some of the data transfer could happen asynchronously, you might want to use the `--sleep` option
to simulate a lag between the `prepareCalc` and `performCalc` actions. This part of the calculation will not contribute
to the output timings, but will obviously slow down your test.

## Output

In the output you will see the usual reports about timings produced by the internal
timers of the tested plumed instances.

In addition, this tool monitors the timing externally, with some slightly different criterion:

- First, the initialization (construction of the input) will be shown with a separate timer,
  as well as the timing for the first step.
- Second, the timer corresponding to the calculation will be split in three parts, reporting
  execution of the first 20% (warm-up) and the next two blocks of 40% each.
- Finally, you might notice some discrepancies because some of the actions that are usually
  not expensive are not included in the internal timers. The external timer will
  thus provide a better estimate of the total elapsed time that includes everything.

The internal timers are still useful to monitor what happens at the different stages
of the calculattion.  If you want more detailed information you can also use a
[DEBUG](DEBUG.md) action with the `DETAILED_TIMERS`, to determine how much time is spnt in each action.

Use `--timings-csv timings.csv` to record the two parts of the external timer for
each kernel invocation. The CSV includes the step number, one-based kernel index
in input order, one-based execution position within the step, and phase (0 for
the first step, 1 for warm-up, and 2 or 3 for the calculation). `prepare_ns`
includes the input API calls through `prepareCalc`, and `perform_ns` measures
`performCalc`, both on rank zero. `max_total_ns` is the maximum of the combined
prepare and perform time across ranks for that invocation. In a single-rank
run it is their sum. The trace is held in memory and written after the loop,
including after a graceful stop.

When you run multiple version, a comparative analisys of the time spent within PLUMED in the various
instances will be done.  For each PLUMED instance you run, this analysis shows the ratio between the total time each PLUMED instance ran for and the total time the first
PLUMED instance ran for. In MPI the comparison uses `max_total_ns` for each step,
with rank zero setting the warm-up boundary and the reduction taking place after
the loop. Errors on these estimates are calculated using bootstrapping and the
warm-up phase is discarded in the analysis.

*/
//+ENDPLUMEDOC

// We use an anonymous namespace here to avoid clashes with variables
// declared in other parts of the code
namespace {

static_assert(std::atomic<bool>::is_always_lock_free, "Benchmark signal flag must be lock-free");
std::atomic<bool> signalReceived(false);
enum StopReason { keep_running, stop_requested, stop_signal };

using SignalHandler = decltype(std::signal(SIGINT, SIG_DFL));

class SignalHandlerGuard {
public:
  SignalHandlerGuard(int signal, SignalHandler newHandler) : signal_(signal) {
    // Store the current handler before setting the new one
    prevHandler_ = std::signal(signal, newHandler);
    if (prevHandler_ == SIG_ERR) {
      throw std::runtime_error("Failed to set signal handler");
    }
  }

  ~SignalHandlerGuard() {
    // Restore the previous handler upon destruction
    std::signal(signal_, prevHandler_);
  }

  // Delete copy constructor and assignment operator to prevent copying
  SignalHandlerGuard(const SignalHandlerGuard&) = delete;
  SignalHandlerGuard& operator=(const SignalHandlerGuard&) = delete;

private:
  int signal_;
  SignalHandler prevHandler_;
};

extern "C" {
  static void signalHandler(int) {
    signalReceived.store(true,std::memory_order_relaxed);
  }
}

/// This base class contains members that are movable with default operations
struct KernelBase {
  std::string path;
  std::string plumed_dat;
  PlumedHandle handle;
  Stopwatch stopwatch;
  std::vector<double> timings;
  double mean_max_timing=-1.0;
  double comparative_timing=-1.0;
  double comparative_timing_error=-1.0;
  KernelBase(const std::string & path_,const std::string & plumed_dat_, Log* log_):
    path(path_),
    plumed_dat(plumed_dat_),
    handle([&]() {
    if(path_=="this") {
      return PlumedHandle();
    } else {
      return PlumedHandle::dlopen(path.c_str());
    }
  }()),
  stopwatch(*log_) {
  }
};

/// Local structure handling a kernel and the related timers.
/// This structure specifically contain the Log, which needs special treatment
/// in move semantics
struct Kernel :
  public KernelBase {
  Log* log=nullptr;
  Kernel(const std::string & path_,const std::string & the_plumed_dat, Log* log_):
    KernelBase(path_,the_plumed_dat,log_),
    log(log_) {
  }

  ~Kernel() {
    if(log) {
      (*log)<<"\n";
      (*log)        <<"Kernel:      "<<path<<"\n";
      (*log)        <<"Input:       "<<plumed_dat<<"\n";
      if(mean_max_timing>=0.0) {
        (*log).printf("Mean slowest-rank PLUMED time: %.3f us/step\n",mean_max_timing/1000.0);
      }
      if(comparative_timing>0.0) {
        (*log).printf("Comparative: %.3f +- %.3f\n",comparative_timing,comparative_timing_error);
      }
    }
  }

  Kernel(Kernel && other) noexcept:
    KernelBase(std::move(other)),
    log(other.log) {
    other.log=nullptr; // ensure no log is done in the moved away object
  }

  Kernel & operator=(Kernel && other) noexcept {
    if(this != &other) {
      KernelBase::operator=(std::move(other));
      log=other.log;
      other.log=nullptr; // ensure no log is done in the moved away object
    }
    return *this;
  }
};


void compareKernels(std::vector<Kernel>& kernels, std::size_t first, Log& log) {
  if(kernels.size()<2) {
    log<<"Single run, skipping comparative analysis\n";
    return;
  }
  const auto size=kernels.back().timings.size()-first;
  if(size<10) {
    log<<"Too small sample, skipping comparative analysis\n";
    return;
  }

  log<<"Running comparative analysis, "<<size<<" blocks with size 1\n";
  Random bootstrapRng;
  constexpr int replicates=200;
  std::vector<std::size_t> choice(size);
  std::vector<std::vector<double>> ratios(kernels.size(), std::vector<double>(replicates));
  for(int replicate=0; replicate<replicates; ++replicate) {
    // Use the same sampled steps for every kernel to preserve the pairing.
    for(auto& step : choice) {
      step=first+bootstrapRng.RandUInt64(size);
    }
    double reference=0.0;
    for(const auto step : choice) {
      reference+=kernels.back().timings[step];
    }
    for(std::size_t kernel=0; kernel<kernels.size(); ++kernel) {
      double estimate=0.0;
      for(const auto step : choice) {
        estimate+=kernels[kernel].timings[step];
      }
      ratios[kernel][replicate]=estimate/reference;
    }
  }

  for(std::size_t kernel=0; kernel<kernels.size(); ++kernel) {
    double sum=0.0;
    double sum2=0.0;
    for(const auto ratio : ratios[kernel]) {
      sum+=ratio;
      sum2+=ratio*ratio;
    }
    kernels[kernel].comparative_timing=sum/replicates;
    kernels[kernel].comparative_timing_error=std::sqrt(sum2/replicates-sum*sum/(replicates*replicates));
  }
}

struct StepTiming {
  int step;
  std::size_t kernel;
  unsigned order;
  int phase;
  long long int prepare_ns;
  long long int perform_ns;
};

bool writeStepTimings(const std::string& path, const std::vector<StepTiming>& timings,
                      const std::vector<Kernel>& kernels) {
  std::ofstream trace(path);
  if(!trace) {
    return false;
  }
  trace<<"step,kernel,order,phase,prepare_ns,perform_ns,max_total_ns\n";
  for(const auto& row : timings) {
    const auto& totals=kernels[kernels.size()-row.kernel].timings;
    trace<<row.step<<','<<row.kernel<<','<<row.order<<','<<row.phase<<','
         <<row.prepare_ns<<','<<row.perform_ns<<','<<static_cast<long long int>(totals[row.step])<<'\n';
  }
  trace.close();
  return bool(trace);
}


class Benchmark:
  public CLTool {
  template<typename Real>
  int run(FILE* out, Communicator& pc);
public:
  static void registerKeywords( Keywords& keys );
  explicit Benchmark(const CLToolOptions& co );
  int main(FILE* in, FILE*out,Communicator& pc) override;

  std::string description()const override {
    return "run a calculation with a fixed trajectory to find bottlenecks in PLUMED";
  }

  //this does the parsing
  std::optional<std::unique_ptr<AtomDistribution>> parseAtomDistribution(Log& log) {
    {
      std::string trajectoryFile="";
      int nn=0;
      std::string trajectory_fmt="";
      for (const auto & trj_type : TrajectoryParser::trajectoryOptions()) {
        std::string tmp;
        parse("--i"+trj_type, tmp);
        if (tmp.length()>0) {
          log << "Using --i"<<trj_type<<"=" << tmp << "\n";
          trajectory_fmt=trj_type;
          ++nn;
          trajectoryFile=tmp;
        }
      }
      for (const auto & opt : TrajectoryParser::deprecatedOptions()) {
        std::string tmp;
        parse(opt.first, tmp);
        if (tmp.length()>0) {
          log << "Using "<<opt.first<<"=" << tmp << " (deprecated: use --i"<<opt.second<<")\n";
          std::fprintf(stderr,"WARNING: %s is deprecated (the molfile plugins were removed in v2.11) and will be removed in a future version: use --i%s\n",opt.first.c_str(),opt.second.c_str());
          trajectory_fmt=opt.second;
          ++nn;
          trajectoryFile=tmp;
        }
      }
      for (const auto & opt : TrajectoryParser::removedOptions()) {
        std::string tmp;
        parse(opt, tmp);
        if (tmp.length()>0) {
          std::fprintf(stderr,"ERROR: %s\n",TrajectoryParser::removedOptionMessage(opt).c_str());
          return std::nullopt;
        }
      }
      if(nn>1) {
        std::fprintf(stderr,"ERROR: cannot provide more than one trajectory file\n");
        //let the "main"
        return std::nullopt;
      }
      std::string trajFormat;
      parse("--traj-format",trajFormat);
      if(trajFormat.length()>0 && trajectory_fmt!="traj") {
        std::fprintf(stderr,"ERROR: --traj-format can only be used with --itraj\n");
        return std::nullopt;
      }
      if (nn==1) {
        return std::make_unique<fileTraj>(
                 trajectory_fmt,
                 trajectoryFile,
                 trajFormat
               );
      }
    }
    std::string atomicDistr;
    parse("--atom-distribution",atomicDistr);
    if(atomicDistr != "") {
      log << "Using --atom-distribution=" << atomicDistr << "\n";
      return AtomDistribution::getAtomDistribution(atomicDistr);
    }
    return std::nullopt;
  }

//parse and evenually decorate the AtomDistribution
  std::optional<std::unique_ptr<AtomDistribution>> createAtomDistribution(Log& log, unsigned nat) {
    auto toret= parseAtomDistribution(log);
    if (!toret.has_value()) {
      return std::nullopt;
    }

    if(std::string trajectoryModifications="";
        parse("--modify-trajectory",trajectoryModifications)) {

      log << "Using --modify-trajectory=" << trajectoryModifications << "\n";
      std::unique_ptr<AtomDistribution> tmp = std::move(*toret);
      toret = AtomDistribution::decorateAtomDistribution(std::move(tmp),trajectoryModifications);
    }

    return toret;
  }
};

PLUMED_REGISTER_CLTOOL(Benchmark,"benchmark")

void Benchmark::registerKeywords( Keywords& keys ) {
  CLTool::registerKeywords( keys );
  keys.add("compulsory","--plumed/-p","plumed.dat","colon separated path(s) to the input file(s)");
  keys.add("compulsory","--kernel","this","colon separated path(s) to kernel(s)");
  keys.add("compulsory","--natoms","100000","the number of atoms to use for the simulation");
  // Maybe "--natoms" can be more clear when calling --help if we use reset_style to "atoms"
  keys.add("compulsory","--nsteps","2000","number of steps of MD to perform (-1 means forever)");
  keys.add("compulsory","--maxtime","-1","maximum number of seconds (-1 means forever)");
  keys.add("compulsory","--sleep","0","number of seconds of sleep, mimicking MD calculation");
  keys.add("compulsory","--precision","double","MD interface precision (float or double)");
  keys.add("compulsory","--atom-distribution","line|wiggle 0.5","the kind of possible atomic displacement at each step");
  // Maybe "--atom-distribution" can be more clear when calling --help if we use reset_style to "atoms"
  keys.add("optional","--dump-trajectory","dump the trajectory to this file");
  keys.add("optional","--timings-csv","write per-step external timings, including the slowest-rank total, to this CSV file after the loop");
  keys.addFlag("--ad-help",false,"print a small help text for the atom distributions");
  keys.addFlag("--domain-decomposition",false,"simulate domain decomposition, implies --shuffle");
  keys.addFlag("--shuffled",false,"reshuffle atoms");
  TrajectoryParser::registerKeywords(keys);
  keys.add("optional","--modify-trajectory","apply some modifications to the trajectory used in the benchmark, can modify a parsed file");
}

Benchmark::Benchmark(const CLToolOptions& co ):
  CLTool(co) {
  inputdata=inputType::commandline;
}


int Benchmark::main(FILE*, FILE* out, Communicator& pc) {
  std::string precision;
  parse("--precision",precision);
  if(precision=="float") {
    return run<float>(out,pc);
  }
  if(precision=="double") {
    return run<double>(out,pc);
  }
  std::fprintf(stderr,"ERROR: --precision must be float or double\n");
  return 1;
}

template<typename Real>
int Benchmark::run(FILE* out, Communicator& pc) {
  // deterministic initializations to avoid issues with MPI
  Random rng;
  PLMD::Random atomicGenerator;

  struct FileDeleter {
    void operator()(FILE*f) const noexcept {
      if(f) {
        std::fclose(f);
      }
    }
  };

  // "r+": the null device exists, nothing is created
  std::unique_ptr<FILE,FileDeleter> log_dev_null{std::fopen(FileBase::nullDevice,"r+")};

  const int rank=pc.Get_rank();
  const bool mpi=pc.Get_size()>1;
  Log log;
  if(rank==0) {
    log.link(out);
  } else {
    log.link(log_dev_null.get());
  }

  bool printADHelp=false;
  parseFlag("--ad-help",printADHelp);
  if (printADHelp) {
    log << "Documentation for the atomic distributions:\n";
    log << "\nThese are the basic atomic distributions:\n";
    auto distrs = AtomDistribution::getDistributionDocumentation();
    for(const auto& d:distrs) {
      log.printf("%8s - %s\n\n",d.id.c_str(),d.doc.c_str());
    }
    auto modifiers = AtomDistribution::getDecoratorsDocumentation();

    log << "\nThese are the modifiers that can be applied to any atomic distributions:\n";
    for(const auto& d:modifiers) {
      log.printf("%8s - %s\n\n",d.id.c_str(),d.doc.c_str());
    }
    log << R"==(
To use these distributions in the benchmark you can simple the cli option --atom-distribution
like:
  --atom-distribution="sc", with no extra modifiers
  --atom-distribution="line|wiggle 0.5", use the pipe for modify the base distribution
  --atom-distribution="ifcc|scale 2.3|reply 2 1 1", do not add spaces before or after the pipes

As an extra tool you can append more modificators with --modify-trajectory,
it is not necessary since you can use --atom-distribution, but can be applied
to a trajectory read from a file, for example "box" can be used for adding
the pbcs to certain file parsers.
Remember that --modify-trajectory accepts only  modifiers, with the
same syntax of --atom-distribution
  --modify-trajectory="box 5 5 5"
  --modify-trajectory="box 0 1 1 1 1 0 1 0 1|reply 4 2 6"
)==";
    return 0;
  }

  log.setLinePrefix("BENCH:  ");
  log <<"Welcome to PLUMED benchmark\n";
  log <<"Using --precision="<<(std::is_same_v<Real,float> ? "float" : "double")<<"\n";
  std::vector<Kernel> kernels;

  // Print summaries and destroy kernels in input order, including on early exits.
  auto kernels_deleter=[](auto* f) {
    while(!f->empty()) {
      f->pop_back();
    }
  };
  std::unique_ptr<decltype(kernels),decltype(kernels_deleter)> kernels_deleter_obj(&kernels,kernels_deleter);


  // construct the kernels vector:
  {
    std::vector<std::string> allpaths;

    {
      std::string paths;
      parse("--kernel",paths);
      log <<"Using --kernel=" << paths << "\n";
      allpaths=Tools::getWords(paths,":");
    }

    std::vector<std::string> allplumed;
    {
      std::string paths;
      parse("--plumed",paths);
      log <<"Using --plumed=" << paths << "\n";
      allplumed=Tools::getWords(paths,":");
    }

    plumed_assert(allplumed.size()>0 && allpaths.size()>0);

    // this check only works on MacOS
#if defined(__APPLE__)
    // if any of the paths if different from "this", we check if libplumed was loaded locally to avoid conflicts.
    if(std::any_of(allpaths.begin(),allpaths.end(),[](auto value) {
    return value != "this";
  })) {
      if(DLLoader::isPlumedGlobal()) {
        plumed_error()<<"It looks like libplumed is loaded in the global namespace, you cannot load a different version of the kernel\n"
                      <<"Please make sure you use the plumed-runtime executable and that the env var PLUMED_LOAD_NAMESPACE is not set to GLOBAL";
      }
    }
#endif

    if(allplumed.size()>1 && allpaths.size()>1 && allplumed.size() != allpaths.size()) {
      plumed_error() << "--kernel and --plumed should have either one element or the same number of elements";
    }

    if(allplumed.size()>1 && allpaths.size()==1)
      for(unsigned i=1; i<allplumed.size(); i++) {
        allpaths.push_back(allpaths[0]);
      }
    if(allplumed.size()==1 && allpaths.size()>1)
      for(unsigned i=1; i<allpaths.size(); i++) {
        allplumed.push_back(allplumed[0]);
      }

    for(unsigned i=0; i<allpaths.size(); i++) {
      kernels.emplace_back(allpaths[i],allplumed[i],&log);
    }
  }

  // reverse order so that log happens in the forward order:
  std::reverse(kernels.begin(),kernels.end());

  // read other flags:
  bool shuffled=false;
  parseFlag("--shuffled",shuffled);

  int nf;
  parse("--nsteps",nf);
  log << "Using --nsteps=" << nf << "\n";
  unsigned natoms;
  parse("--natoms",natoms);
  log << "Using --natoms=" << natoms << "\n";
  double maxtime;
  parse("--maxtime",maxtime);
  log << "Using --maxtime=" << maxtime << "\n";

  bool domain_decomposition=false;
  parseFlag("--domain-decomposition",domain_decomposition);

  if(mpi) {
    domain_decomposition=true;
  }
  if(domain_decomposition) {
    shuffled=true;
  }

  if (shuffled) {
    log << "Using --shuffled\n";
  }
  if (domain_decomposition) {
    log << "Using --domain-decomposition\n";
  }

  double timeToSleep;
  parse("--sleep",timeToSleep);
  log << "Using --sleep=" << timeToSleep << "\n";

  std::vector<int> shuffled_indexes;
  std::unique_ptr<AtomDistribution> distribution;
  if(auto checkDistr = createAtomDistribution(log,natoms);
      checkDistr.has_value()) {
    distribution = std::move (*checkDistr);
    if (distribution->overrideNat(natoms)) {
      log << "Distribution overrode --natoms, Using --natoms=" << natoms << "\n";
    }
  } else {
    std::fprintf(stderr,"ERROR: problem with setting up the trajectory for the benchmark\n");
    return 1;
  }

  {
    std::string fileToDump;
    if(parse("--dump-trajectory",fileToDump)) {
      log << "Saving the trajectory to \"" << fileToDump << "\" and exiting\n";
      std::vector<double> cell(9);
      std::vector<Vector> pos(natoms);
      std::ofstream ofile(fileToDump);
      if (nf<0) {
        //if the user accidentally sets infinite steps, we set it to print only one
        nf=1;
      }
      for(int step=0; step<nf; ++step) {
        auto sw=kernels[0].stopwatch.startStop("TrajectoryGeneration");
        distribution->frame(pos,cell,step,atomicGenerator);

        ofile << natoms << "\n"
              << cell[0] << " " << cell[1] << " " << cell[2] << " "
              << cell[3] << " " << cell[4] << " " << cell[5] << " "
              << cell[6] << " " << cell[7] << " " << cell[8]
              << "\n";
        for(unsigned i=0; i<natoms; ++i) {
          ofile << "X\t" << pos[i]<< "\n";
        }
      }
      ofile.close();
      return 0;
    }
  }

  log <<"Initializing the setup of the kernel(s)\n";
  const auto initial_time=std::chrono::high_resolution_clock::now();

  for(auto & k : kernels) {
    auto & p(k.handle);
    auto sw=k.stopwatch.startStop("A Initialization");
    // MPI should also be initialized (it is not with plumed --no-mpi)
    if(Communicator::initialized() && domain_decomposition) {
      p.cmd("setMPIComm",&pc.Get_comm());
    }
    p.cmd("setRealPrecision",(int)sizeof(Real));
    p.cmd("setMDLengthUnits",Real(1));
    p.cmd("setMDChargeUnits",Real(1));
    p.cmd("setMDMassUnits",Real(1));
    p.cmd("setMDEngine","benchmarks");
    p.cmd("setTimestep",Real(1));
    p.cmd("setPlumedDat",k.plumed_dat.c_str());
    p.cmd("setLog",out);
    p.cmd("setNatoms",natoms);
    p.cmd("init");
  }

  std::vector<double> cell(9);
  std::vector<Vector> pos(natoms);
  std::vector<VectorT<Real>> forces(natoms), md_pos;
  std::vector<Real> virial(9), masses(natoms,1), charges(natoms,0);
  if(shuffled || !std::is_same_v<Real,double>) {
    md_pos.resize(natoms);
  }

  if(shuffled) {
    shuffled_indexes.resize(natoms);
    for(unsigned i=0; i<natoms; i++) {
      shuffled_indexes[i]=i;
    }
    rng.Shuffle(shuffled_indexes);
  }

  std::vector<std::size_t> kernel_order(kernels.size());
  std::iota(kernel_order.begin(),kernel_order.end(),std::size_t{0});

  int plumedStopCondition=0;
  bool fast_finish=false;
  int part=0;
  std::size_t warmup_steps=0;
  std::string timing_path;
  parse("--timings-csv",timing_path);
  const bool trace_requested=!timing_path.empty();
  const bool record_timings=trace_requested && rank==0;
  std::vector<StepTiming> step_timings;

  // Threads share signal dispositions. Only rank zero installs and restores
  // the handlers in a thread-MPI process. Native MPI needs one set per rank.
  const bool threaded_ranks=mpiwrap::provider_ranks_are_threads();
  std::optional<SignalHandlerGuard> sigIntGuard, sigTermGuard;
#ifdef SIGUSR1
  std::optional<SignalHandlerGuard> sigUserGuard;
#endif
  if(!threaded_ranks || rank==0) {
    signalReceived.store(false,std::memory_order_relaxed);
    sigIntGuard.emplace(SIGINT,signalHandler);
    sigTermGuard.emplace(SIGTERM,signalHandler);
#ifdef SIGUSR1
    sigUserGuard.emplace(SIGUSR1,signalHandler);
#endif
  }
  pc.Barrier();
  log<<"Starting MD loop\n";
  if(!mpi || threaded_ranks) {
    log<<"Use CTRL+C to stop after the current step and collect timers\n";
  } else {
    log<<"A stop signal delivered to an MPI rank stops after the current step and collects timers\n";
#ifdef SIGUSR1
    log<<"With Open MPI, send SIGUSR1 to the launcher to request a graceful stop\n";
#endif
  }

  for(int step=0; nf<0 || step<nf; ++step) {
    rng.Shuffle(kernel_order);
    distribution->frame(pos,cell,step,atomicGenerator);
    VectorT<Real>* pos_passed=md_pos.data();
    if(shuffled) {
      // atom shuffled_indexes[k] is passed in place k, so its position is copied there:
      // the structure seen by PLUMED does not depend on the permutation
      // (which is not portable, since std::shuffle is implementation defined)
      for(unsigned k=0; k<natoms; k++) {
        md_pos[k]=pos[shuffled_indexes[k]].template convert<Real>();
      }
    } else if constexpr(std::is_same_v<Real,double>) {
      pos_passed=pos.data();
    } else {
      std::transform(pos.begin(),pos.end(),md_pos.begin(),[](const Vector& v) {
        return v.template convert<Real>();
      });
    }
    std::array<Real,9> converted_box;
    Real* box_ptr;
    if constexpr(std::is_same_v<Real,double>) {
      box_ptr=cell.data();
    } else {
      std::copy(cell.begin(),cell.end(),converted_box.begin());
      box_ptr=converted_box.data();
    }

    Real* pos_ptr;
    Real* for_ptr;
    Real* charges_ptr;
    Real* masses_ptr;
    int* indexes_ptr=nullptr;
    int n_local_atoms;
    int shift=0;

    if(domain_decomposition) {
      const auto nproc=pc.Get_size();
      const auto nn=natoms/nproc;
      //using int to remove warning, MPI don't work with unsigned
      int excess=natoms%nproc;
      const auto myrank=pc.Get_rank();
      n_local_atoms=nn;
      if(myrank<excess) {
        n_local_atoms+=1;
      }
      for(int i=0; i<myrank; i++) {
        shift+=nn;
        if(i<excess) {
          shift+=1;
        }
      }
      // An empty rank has no local values to read or write.
      const auto first=n_local_atoms ? shift : 0;
      pos_ptr=&pos_passed[first][0];
      for_ptr=&forces[first][0];
      charges_ptr=&charges[first];
      masses_ptr=&masses[first];
      indexes_ptr=shuffled_indexes.data()+shift;
    } else {
      pos_ptr=&pos_passed[0][0];
      for_ptr=&forces[0][0];
      charges_ptr=&charges[0];
      masses_ptr=&masses[0];
      n_local_atoms=natoms;
      indexes_ptr=shuffled_indexes.data();
    }

    const char* sw_name;
    if(part==0) {
      sw_name="B0 First step";
    } else if(part==1) {
      sw_name="B1 Warm-up";
    } else if(part==2) {
      sw_name="B2 Calculation part 1";
    } else {
      sw_name="B3 Calculation part 2";
    }


    for(unsigned i=0; i<kernel_order.size(); i++) {
      const auto kernel_index=kernel_order[i];
      auto& kernel=kernels[kernel_index];
      auto& p=kernel.handle;

      // PLUMED adds to the MD force and virial buffers. Start each invocation
      // from the same values even when another kernel ran on this step.
      std::fill_n(forces.begin()+shift,n_local_atoms,VectorT<Real>{});
      std::fill(virial.begin(),virial.end(),Real(0));

      {
        auto sw=kernel.stopwatch.startPause(sw_name);
        p.cmd("setStep",step);
        p.cmd("setStopFlag",&plumedStopCondition);
        p.cmd("setForces",for_ptr, {n_local_atoms,3});
        p.cmd("setBox",box_ptr, {3,3});
        p.cmd("setVirial",&virial[0], {3,3});
        p.cmd("setPositions",pos_ptr, {n_local_atoms,3});
        p.cmd("setMasses",masses_ptr, {n_local_atoms});
        p.cmd("setCharges",charges_ptr, {n_local_atoms});
        if(shuffled) {
          p.cmd("setAtomsNlocal",n_local_atoms);
          p.cmd("setAtomsGatindex",indexes_ptr, {n_local_atoms});
        }
        p.cmd("prepareCalc");
      }
      const auto prepare_ns=record_timings ? kernel.stopwatch.getPausedCycle(sw_name) : 0;

      // mimick MD calculation here
      {
        unsigned k=0;
        auto start=std::chrono::high_resolution_clock::now();
        while(std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::high_resolution_clock::now()-start).count()<(long long int)1e9*timeToSleep) {
          k+=i*i;
        }
        std::fprintf(log_dev_null.get(),"%u",k);
      }

      {
        auto sw=kernel.stopwatch.startStop(sw_name);
        p.cmd("performCalc");
      }

      const bool compare=kernels.size()>1 && part>1;
      if(compare || trace_requested) {
        const auto elapsed=kernel.stopwatch.getLastCycle(sw_name);
        kernel.timings.push_back(elapsed);
        if(record_timings) {
          // Kernels are stored in reverse input order for destruction.
          const auto index=kernels.size()-kernel_index;
          step_timings.push_back({step,index,i+1,part,prepare_ns,elapsed-prepare_ns});
        }
      }
      if(plumedStopCondition) {
        fast_finish=true;
      }
    }
    warmup_steps+=(part<2);
    if(rank==0) {
      const auto elapsed=std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::high_resolution_clock::now()-initial_time).count();
      if(part==0) {
        part=1;
      }
      if(part<2 && ((maxtime>0 && elapsed>(long long int)(0.2*1e9*maxtime)) ||
                    (nf>0 && step+1>=nf/5) || (maxtime<0 && nf<0 && step+1>=100))) {
        part=2;
        log<<"Warm-up completed\n";
      }
      if(part<3 && ((maxtime>0 && elapsed>(long long int)(0.6*1e9*maxtime)) ||
                    (nf>0 && step+1>=3LL*nf/5))) {
        part=3;
        log<<"60% completed\n";
      }
      if(maxtime>0 && elapsed>(long long int)(1e9*maxtime)) {
        fast_finish=true;
      }
    }

    // Finish the whole step on every rank before honoring any stop request.
    int stop=fast_finish ? stop_requested : keep_running;
    if(signalReceived.load(std::memory_order_relaxed)) {
      stop=stop_signal;
    }
    // Share rank zero's next timing phase in the existing stop collective.
    // In particular, --maxtime must select the same samples on every rank.
    int step_state[]{stop, rank==0 ? part : 0};
    pc.Max(step_state,2);
    part=step_state[1];
    if(step_state[0]!=keep_running) {
      if(step_state[0]==stop_signal) {
        log<<"Stop signal received, reporting completed steps\n";
      }
      break;
    }
  }

  const std::size_t first=trace_requested ? warmup_steps : 0;
  if(mpi) {
    for(auto& kernel : kernels) {
      auto& timings=kernel.timings;
      // Reduce combined times, so a sample always describes one rank's work.
      for(std::size_t offset=0; offset<timings.size();) {
        const auto count=std::min(timings.size()-offset,static_cast<std::size_t>(std::numeric_limits<int>::max()));
        pc.Max(timings.data()+offset,static_cast<int>(count));
        offset+=count;
      }
      if(rank==0 && timings.size()>first) {
        kernel.mean_max_timing=std::accumulate(timings.begin()+first,timings.end(),0.0)/(timings.size()-first);
      }
    }
  }
  if(rank==0) {
    compareKernels(kernels,first,log);
  }
  if(trace_requested) {
    int status=0;
    if(record_timings && !writeStepTimings(timing_path,step_timings,kernels)) {
      log<<"Could not write timing CSV: "<<timing_path<<"\n";
      status=1;
    }
    pc.Bcast(status,0);
    return status;
  }
  return 0;
}

} // namespace unnamed
} // namespace cltools
} // namespace PLMD
