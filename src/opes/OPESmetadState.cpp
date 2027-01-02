/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2020-2021 of Michele Invernizzi.

   This file is part of the OPES plumed module.

   The OPES plumed module is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   The OPES plumed module is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#include "core/CLTool.h"
#include "core/CLToolRegister.h"
#include "core/ModuleLoader.h"
#include "core/PlumedMain.h"
#include "tools/Communicator.h"
#include "tools/File.h"
#include "tools/FileTools.h"
#include "tools/H5Table.h"
#include "tools/Tools.h"

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <map>
#include <string>
#include <system_error>
#include <vector>

namespace PLMD {
namespace opes {

//+PLUMEDOC TOOLS opes_metad_state
/*
opes_metad_state builds the STATE file of [OPES_METAD](OPES_METAD.md) or [OPES_METAD_EXPLORE](OPES_METAD_EXPLORE.md) from its KERNELS file.

The STATE file contains the compressed kernels and the other quantities that define the OPES bias, such as the normalization $Z_n$.
It is normally written during the simulation with STATE_WFILE.
If only the KERNELS file is available, this tool rebuilds the STATE file from it:

```plumed
plumed opes_metad_state --kernels KERNELS --outfile STATE
```

The tool does exactly what OPES does when it is restarted from a KERNELS file:
the kernels are read in the order in which they were deposited and compressed again,
the sum of the weights is accumulated from their `logweight`, and $Z_n$ is computed from the compressed kernels.
The kind of bias (OPES_METAD or OPES_METAD_EXPLORE), BIASFACTOR, EPSILON, KERNEL_CUTOFF, COMPRESSION_THRESHOLD,
and the periodicity of the variables are read from the header of the KERNELS file.

When the tool is run with MPI, the computation of $Z_n$, which scales with the square of the number of compressed kernels, is split among the processes.

## What the STATE file can be used for

The STATE file defines the bias potential that was acting on the system when the last kernel of the KERNELS file was deposited:
$$
V(\mathbf{s}) = (1-1/\gamma)\frac{1}{\beta}\log\left(\frac{P(\mathbf{s})}{Z_n}+\epsilon\right)
$$
for [OPES_METAD](OPES_METAD.md), and
$$
V(\mathbf{s}) = (\gamma-1)\frac{1}{\beta}\log\left(\frac{p^{\text{WT}}(\mathbf{s})}{Z_n}+\epsilon\right)
$$
for [OPES_METAD_EXPLORE](OPES_METAD_EXPLORE.md), where $P(\mathbf{s})$ and $p^{\text{WT}}(\mathbf{s})$ are the sums of the compressed kernels,
divided by `sum_weights` for OPES_METAD and by `counter` for OPES_METAD_EXPLORE.
To get the bias at an earlier time, run the tool on a copy of the KERNELS file that ends at that time.

The bias can also be used to estimate the free energy surface (FES), similarly to what [sum_hills](sum_hills.md) does for [METAD](METAD.md).
For both biases, where the probability is much larger than $\epsilon Z_n$, the FES up to a constant is
$F(\mathbf{s}) = -\frac{\gamma}{\gamma-1}V(\mathbf{s})$, which becomes $F(\mathbf{s}) = -V(\mathbf{s})$ with BIASFACTOR=inf.
However, this is usually not the best estimate of the FES.
As discussed in the [OPES_METAD_EXPLORE paper](https://doi.org/10.1021/acs.jctc.2c00152), it is better to estimate the FES by reweighting the sampled configurations,
for instance with [REWEIGHT_BIAS](REWEIGHT_BIAS.md) and [HISTOGRAM](HISTOGRAM.md).

## Limitations compared to a STATE file written during the simulation

The STATE file obtained with this tool is not the same as the one written by OPES during the simulation with STATE_WFILE and STATE_WSTRIDE (or stored in a [CHECKPOINT](CHECKPOINT.md)):

- The kernels are rebuilt from the numbers printed in the KERNELS file.
  With the default format of the KERNELS file they agree with those of the simulation up to rounding errors,
  but if a coarser FMT was used the compressed kernels, the sum of the weights, and $Z_n$ can differ, and so can the number of compressed kernels,
  since the compression is sensitive to small differences.
- $Z_n$ is computed from all the compressed kernels at once, while during the simulation it is updated at each deposition, so the two can differ by rounding errors.
- With adaptive SIGMA (the default), the state of the adaptive sigma is not written in the STATE file.
- NO_ZED is not written in the KERNELS file: if it was used in the simulation you must add `--nozed`, otherwise $Z_n$ and the sum of the weights are wrong.
- The `time` column is zero for all the kernels.
- KERNELS files written with WALKERS_SHARED_BIAS are not supported.
- If the KERNELS file comes from multiple restarts, the parameters in its first header are used, so they should not have been changed.
- The KERNELS file must contain all the kernels from the beginning of the simulation, otherwise everything in the STATE file is wrong.
- $Z_n$ is computed with the current definition of the kernels. If the KERNELS file was written with PLUMED 2.9 or 2.10, or with LEGACY_KERNEL,
  $Z_n$ and the bias are different from those of the simulation, especially with a small BARRIER.
- RECURSIVE_MERGE_OFF is not written in the KERNELS file. If it was used, the compressed kernels are different from those of the simulation.

For these reasons the STATE file obtained with this tool should be used for analysis only.
Restarting from it is no better than restarting directly from the KERNELS file, which is also approximate (see [OPES_METAD](OPES_METAD.md)), and with adaptive SIGMA it fails.
For an exact restart use a STATE file written during the simulation with STATE_WFILE, or a [CHECKPOINT](CHECKPOINT.md).

*/
//+ENDPLUMEDOC

class OPESmetadState : public CLTool {
public:
  static void registerKeywords(Keywords& keys);
  explicit OPESmetadState(const CLToolOptions& co);
  int main(FILE* in,FILE* out,Communicator& pc) override;
  std::string description() const override {
    return "build the STATE file of OPES_METAD or OPES_METAD_EXPLORE from its KERNELS file";
  }
};

PLUMED_REGISTER_CLTOOL(OPESmetadState,"opes_metad_state")

void OPESmetadState::registerKeywords(Keywords& keys) {
  CLTool::registerKeywords(keys);
  keys.add("compulsory","--kernels","the KERNELS file written by OPES_METAD or OPES_METAD_EXPLORE");
  keys.add("compulsory","--outfile/-o","STATE","the output STATE file");
  keys.add("optional","--fmt","the format of the numbers in the STATE file, e.g. %.10g");
  keys.addFlag("--nozed",false,"the KERNELS file was written with NO_ZED");
}

OPESmetadState::OPESmetadState(const CLToolOptions& co)
  : CLTool(co) {
  inputdata=inputType::commandline;
}

int OPESmetadState::main(FILE* in,FILE* out,Communicator& pc) {
  std::string kernelsFileName;
  parse("--kernels",kernelsFileName);
  std::string stateFileName;
  parse("--outfile",stateFileName);
  std::string fmt;
  parse("--fmt",fmt);
  bool nozed=false;
  parseFlag("--nozed",nozed);

//read the header of the KERNELS file
  IFile ifile;
  ifile.allowIgnoredFields();
  plumed_massert(ifile.FileExist(kernelsFileName),"file '"+kernelsFileName+"' not found");
  ifile.open(kernelsFileName);
  std::error_code ec;
  plumed_massert(!std::filesystem::equivalent(pathFromUTF8(kernelsFileName),pathFromUTF8(stateFileName),ec),"the output file cannot be the KERNELS file");
  std::vector<std::string> fields;
  ifile.scanFieldList(fields);
  const std::string error_kernels="'"+kernelsFileName+"' is not a KERNELS file of OPES_METAD or OPES_METAD_EXPLORE: ";
  // the fields are: time, the variables, their sigmas, height, logweight, and then the constant ones of the header
  const auto last=std::find(fields.begin(),fields.end(),"logweight");
  plumed_massert(last!=fields.end(),error_kernels+"no 'logweight' in the FIELDS");
  fields.erase(last+1,fields.end());
  plumed_massert(fields.size()>=5 && fields.size()%2==1,error_kernels+"unexpected number of FIELDS");
  const unsigned ncv=(fields.size()-3)/2;
  plumed_massert(fields[0]=="time" && fields[2*ncv+1]=="height" && fields[2*ncv+2]=="logweight",error_kernels+"unexpected FIELDS");
  std::vector<std::string> cvs(fields.begin()+1,fields.begin()+1+ncv);
  for(unsigned i=0; i<ncv; i++) {
    plumed_massert(fields[1+ncv+i]=="sigma_"+cvs[i],error_kernels+"expected 'sigma_"+cvs[i]+"' instead of '"+fields[1+ncv+i]+"'");
  }
  plumed_massert(ifile.FieldExist("action"),error_kernels+"no 'action' in the header");
  std::string action;
  ifile.scanField("action",action);
  const std::string suffix="_kernels";
  plumed_massert(action.size()>suffix.size() && action.compare(action.size()-suffix.size(),suffix.size(),suffix)==0,error_kernels+"unexpected action '"+action+"'");
  action.erase(action.size()-suffix.size());
  plumed_massert(action=="OPES_METAD" || action=="OPES_METAD_EXPLORE",error_kernels+"unexpected action '"+action+"_kernels'");
  plumed_massert(!ifile.FieldExist("walker_weight_mode"),"KERNELS files written with WALKERS_SHARED_BIAS are not supported");
  // these are passed to OPES as they are written, OPES then checks that they match the header
  std::map<std::string,std::string> param;
  for(const std::string& key : std::vector<std::string> {"biasfactor","epsilon","kernel_cutoff","compression_threshold"}) {
    plumed_massert(ifile.FieldExist(key),error_kernels+"no '"+key+"' in the header");
    ifile.scanField(key,param[key]);
  }
  std::vector<std::string> pmin(ncv,"none");
  std::vector<std::string> pmax(ncv,"none");
  for(unsigned i=0; i<ncv; i++) {
    if(ifile.FieldExist("min_"+cvs[i])) {
      ifile.scanField("min_"+cvs[i],pmin[i]);
      ifile.scanField("max_"+cvs[i],pmax[i]);
    }
  }
  ifile.scanField();
  ifile.close();

  if(h5table::isH5(stateFileName)) {
    plumed_massert(h5table::isArchiveName(stateFileName),"use the extension .hpa for HDF5 STATE files");
    const h5table::Writer backend(stateFileName,nullptr,ModuleLoader::Context::loader());
  }

//at a restart OPES appends to the STATE file, so an existing one is first backed up as usual (bck.0.STATE),
//or removed if PLUMED_MAXBACKUP disables backups
  if(pc.Get_rank()==0) {
    OFile backup;
    backup.backupFile("bck",stateFileName);
    std::remove(stateFileName.c_str());
  }
  pc.Barrier();

//OPES opens the KERNELS file also for writing, at the end of the restart. Nothing is written, but this would modify a compressed file and
//is not possible with HDF5, thus in these cases use a plain text copy
  struct TemporaryFile {
    std::string name;
    ~TemporaryFile() {
      if(!name.empty()) {
        std::remove(name.c_str());
      }
    }
  } copy; //removed also in case of errors
  std::string restartFileName=kernelsFileName;
  if(Tools::extension(kernelsFileName)=="gz" || h5table::isTable(kernelsFileName)) {
    const std::string copyFileName=stateFileName+".tmp_kernels";
    OFile copyFile;
    copyFile.link(pc);
    copyFile.open(copyFileName);
    if(pc.Get_rank()==0) {
      copy.name=copyFileName;
      IFile original;
      original.open(kernelsFileName);
      std::string line;
      while(original.getline(line)) {
        copyFile.printf("%s\n",line.c_str());
      }
    }
    copyFile.close();
    pc.Barrier();
    restartFileName=copyFileName;
  }

//rebuild the state by restarting OPES from the KERNELS file
  {
    PlumedMain plumed;
    int natoms=1;
    plumed.cmd("setNatoms",&natoms);
    if(Communicator::initialized()) {
      plumed.cmd("setMPIComm",&pc.Get_comm());
    }
    plumed.cmd("setLogFile","/dev/null"); //its log would show the placeholder values of TEMP, PACE, SIGMA and BARRIER
    int restart=1;
    plumed.cmd("setRestart",&restart);
    plumed.cmd("init");
    // a FAKE variable with the label of each variable, with components for names like label.component
    std::vector<std::string> labels;
    std::map<std::string,std::vector<unsigned>> components;
    for(unsigned i=0; i<ncv; i++) {
      const std::string label=cvs[i].substr(0,cvs[i].find('.'));
      if(components.count(label)==0) {
        labels.push_back(label);
      }
      components[label].push_back(i);
    }
    for(const auto& label : labels) {
      std::vector<std::string> words= {"FAKE","LABEL="+label,"ATOMS=1"};
      std::string comps;
      std::string periodic;
      for(unsigned i : components[label]) {
        const bool has_component=(cvs[i].size()>label.size());
        plumed_massert(has_component || components[label].size()==1,"variable '"+label+"' is used both with and without components");
        if(has_component) {
          comps+=(comps.empty()?"":",")+cvs[i].substr(label.size()+1);
        }
        periodic+=(periodic.empty()?"":",")+pmin[i]+","+pmax[i];
      }
      if(!comps.empty()) {
        words.push_back("COMPONENTS="+comps);
      }
      words.push_back("PERIODIC="+periodic);
      plumed.readInputWords(words,false);
    }
    // only the parameters that change the state are taken from the header, the others are irrelevant
    std::string args;
    std::string sigmas;
    for(unsigned i=0; i<ncv; i++) {
      args+=(i==0?"":",")+cvs[i];
      sigmas+=(i==0?"1":",1");
    }
    std::vector<std::string> words= {action,
                                     "ARG="+args,
                                     "FILE="+restartFileName,
                                     "STATE_WFILE="+stateFileName,
                                     "BIASFACTOR="+param["biasfactor"],
                                     "EPSILON="+param["epsilon"],
                                     "KERNEL_CUTOFF="+param["kernel_cutoff"],
                                     "COMPRESSION_THRESHOLD="+param["compression_threshold"],
                                     "TEMP=1",
                                     "PACE=1",
                                     "BARRIER=1",
                                     "SIGMA="+sigmas,
                                     "STORE_STATES" //the state is written once, without the rewind that would leave an empty bck.last file
                                    };
    if(fmt.length()>0) {
      words.push_back("FMT="+fmt);
    }
    if(nozed) {
      words.push_back("NO_ZED");
    }
    plumed.readInputWords(words,false); //the STATE file is written here, at the end of the restart
  }

  pc.Barrier(); //wait for all to be done with the temporary copy

//print a summary, the number of kernels read is counter-1
  if(pc.Get_rank()==0) {
    IFile sfile;
    sfile.allowIgnoredFields();
    sfile.open(stateFileName);
    unsigned long long counter=0;
    sfile.scanField("counter",counter);
    unsigned long long nker=0;
    double time;
    while(sfile.scanField("time",time)) {
      sfile.scanField();
      nker++;
    }
    std::fprintf(out,"%llu kernels read from '%s' and compressed to %llu, written to '%s'\n",counter-1,kernelsFileName.c_str(),nker,stateFileName.c_str());
  }
  return 0;
}

}
}
