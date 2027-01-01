/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2015-2026 The plumed team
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
#include "MetainferenceBase.h"
#include "core/ActionRegister.h"
#include "tools/NeighborList.h"
#include "tools/Pbc.h"
#include <memory>

namespace PLMD {
namespace isdb {

//+PLUMEDOC ISDB_COLVAR PRE
/*
Calculates the Paramagnetic Resonance Enhancement intensity ratio between a spin label atom and a list of atoms .

The reference atom for the spin label is added with SPINLABEL, the affected atom(s)
are give as numbered GROUPA1, GROUPA2, ...
The additional parameters needed for the calculation are given as INEPT, the inept
time, TAUC the correlation time, OMEGA, the Larmor frequency and RTWO for the relaxation
time.

[METAINFERENCE](METAINFERENCE.md) can be activated using DOSCORE and the other relevant keywords. A completely bleached signal
can be used as an upper limit for the intensity ratio, see DATA_TYPE in [METAINFERENCE](METAINFERENCE.md). With NORATIO
the rate is calculated instead of the ratio, and a bleached signal is a lower limit.

## Examples

In the following example five PRE intensities are calculated using the distance between the
oxygen of the spin label and the backbone hydrogen atoms. Omega is the NMR frequency, RTWO the
R2 for the hydrogen atoms, INEPT of 8 ms for the experiment and a TAUC of 1.21 ns

```plumed
PRE ...
LABEL=HN_pre
INEPT=8
TAUC=1.21
OMEGA=900
SPINLABEL=1818
GROUPA1=86  RTWO1=0.0120272827
GROUPA2=177 RTWO2=0.0263953158
GROUPA3=285 RTWO3=0.0058899829
GROUPA4=335 RTWO4=0.0102072646
GROUPA5=451 RTWO5=0.0086341843
... PRE

PRINT ARG=HN_pre.* FILE=PRE.dat STRIDE=1
```

*/
//+ENDPLUMEDOC

class PRE :
  public MetainferenceBase {
private:
  bool             pbc;
  bool             doratio;
  double           constant;
  double           inept;
  std::vector<double>   rtwo;
  std::vector<unsigned> nga;
  std::unique_ptr<NeighborList> nl;
  unsigned         tot_size;
  // the components with the back-calculated data
  std::vector<Value*> dataValues_;
  // index of the first pair of each group in the neighbor list
  std::vector<unsigned> nga_offset_;
public:
  static void registerKeywords( Keywords& keys );
  explicit PRE(const ActionOptions&);
  void calculate() override;
};

PLUMED_REGISTER_ACTION(PRE,"PRE")

void PRE::registerKeywords( Keywords& keys ) {
  MetainferenceBase::registerKeywords(keys);
  keys.addFlag("NOPBC",false,"ignore the periodic boundary conditions when calculating distances");
  keys.addFlag("NORATIO",false,"Set to TRUE if you want to compute PRE without Intensity Ratio");
  keys.add("compulsory","INEPT","is the INEPT time (in ms).");
  keys.add("compulsory","TAUC","is the correlation time (in ns) for this electron-nuclear interaction.");
  keys.add("compulsory","OMEGA","is the Larmor frequency of the nuclear spin (in MHz).");
  keys.add("atoms","SPINLABEL","The atom to be used as the paramagnetic center.");
  keys.add("numbered","GROUPA","the atoms involved in each of the contacts you wish to calculate. "
           "Keywords like GROUPA1, GROUPA2, GROUPA3,... should be listed and one contact will be "
           "calculated for each ATOM keyword you specify.");
  keys.reset_style("GROUPA","atoms");
  keys.add("numbered","RTWO","The relaxation of the atom/atoms in the corresponding GROUPA of atoms. "
           "Keywords like RTWO1, RTWO2, RTWO3,... should be listed.");
  keys.add("numbered","PREINT","Add an experimental value for each PRE.");
  keys.addOutputComponent("pre","default","scalar","the # PRE");
  keys.addOutputComponent("exp","PREINT","scalar","the # PRE experimental intensity");
}

PRE::PRE(const ActionOptions&ao):
  PLUMED_METAINF_INIT(ao),
  pbc(true),
  doratio(true) {
  bool nopbc=!pbc;
  parseFlag("NOPBC",nopbc);
  pbc=!nopbc;

  bool noratio=!doratio;
  parseFlag("NORATIO",noratio);
  doratio=!noratio;

  std::vector<AtomNumber> atom;
  parseAtomList("SPINLABEL",atom);
  if(atom.size()!=1) {
    error("Number of specified atom should be 1");
  }

  // Read in the atoms
  std::vector<AtomNumber> t, ga_lista, gb_lista;
  for(int i=1;; ++i ) {
    parseAtomList("GROUPA", i, t );
    if( t.empty() ) {
      break;
    }
    for(unsigned j=0; j<t.size(); j++) {
      ga_lista.push_back(t[j]);
      gb_lista.push_back(atom[0]);
    }
    nga.push_back(t.size());
    t.resize(0);
  }
  if(nga.empty()) {
    error("at least one GROUPA is needed");
  }

  // Read in reference values
  rtwo.resize( nga.size() );
  if(doratio) {
    unsigned ntarget=0;
    for(unsigned i=0; i<nga.size(); ++i) {
      if( !parseNumbered( "RTWO", i+1, rtwo[i] ) ) {
        break;
      }
      ntarget++;
    }
    if( ntarget==0 ) {
      parse("RTWO",rtwo[0]);
      for(unsigned i=1; i<nga.size(); ++i) {
        rtwo[i]=rtwo[0];
      }
    } else if( ntarget!=nga.size() ) {
      error("found wrong number of RTWO values");
    }
  }

  double tauc=0.;
  parse("TAUC",tauc);
  if(tauc==0.) {
    error("TAUC must be set");
  }

  double omega=0.;
  parse("OMEGA",omega);
  if(omega==0.) {
    error("OMEGA must be set");
  }

  inept=0.;
  if(doratio) {
    parse("INEPT",inept);
    if(inept==0.) {
      error("INEPT must be set");
    }
    inept *= 0.001; // ms2s
  }

  const double ns2s   = 0.000000001;
  const double MHz2Hz = 1000000.;
  const double Kappa  = 12300000000.00; // this is 1/15*S*(S+1)*gamma^2*g^2*beta^2
  // where gamma is the nuclear gyromagnetic ratio,
  // g is the electronic g factor, and beta is the Bohr magneton
  // in nm^6/s^2
  constant = (4.*tauc*ns2s+(3.*tauc*ns2s)/(1+omega*omega*MHz2Hz*MHz2Hz*tauc*tauc*ns2s*ns2s))*Kappa;

  // Optionally add an experimental value (like with RDCs)
  std::vector<double> exppre;
  exppre.resize( nga.size() );
  unsigned ntarget=0;
  for(unsigned i=0; i<nga.size(); ++i) {
    if( !parseNumbered( "PREINT", i+1, exppre[i] ) ) {
      break;
    }
    ntarget++;
  }
  bool addexp=false;
  if(ntarget!=nga.size() && ntarget!=0) {
    error("found wrong number of PREINT values");
  }
  if(ntarget==nga.size()) {
    addexp=true;
  }
  if(getDoScore()&&!addexp) {
    error("with DOSCORE you need to set the PREINT values");
  }

  // Create neighbour lists
  nl=Tools::make_unique<NeighborList>(gb_lista,ga_lista,false,true,pbc,getPbc(),comm);

  // Output details of all contacts
  unsigned index=0;
  for(unsigned i=0; i<nga.size(); ++i) {
    log.printf("  The %uth PRE is calculated using %u equivalent atoms:\n", i, nga[i]);
    log.printf("    %d", ga_lista[index].serial());
    index++;
    for(unsigned j=1; j<nga[i]; j++) {
      log.printf(" %d", ga_lista[index].serial());
      index++;
    }
    log.printf("\n");
  }
  tot_size = index;

  if(pbc) {
    log.printf("  using periodic boundary conditions\n");
  } else {
    log.printf("  without periodic boundary conditions\n");
  }

  log << " Bibliography" << plumed.cite("Bonomi, Camilloni, Bioinformatics, 33, 3999 (2017)") << "\n";

  if(!getDoScore()) {
    for(unsigned i=0; i<nga.size(); i++) {
      std::string num;
      Tools::convert(i,num);
      addComponentWithDerivatives("pre-"+num);
      componentIsNotPeriodic("pre-"+num);
      dataValues_.push_back(getPntrToComponent(getNumberOfComponents()-1));
    }
    if(addexp) {
      for(unsigned i=0; i<nga.size(); i++) {
        std::string num;
        Tools::convert(i,num);
        addComponent("exp-"+num);
        componentIsNotPeriodic("exp-"+num);
        Value* comp=getPntrToComponent("exp-"+num);
        comp->set(exppre[i]);
      }
    }
  } else {
    for(unsigned i=0; i<nga.size(); i++) {
      std::string num;
      Tools::convert(i,num);
      addComponent("pre-"+num);
      componentIsNotPeriodic("pre-"+num);
      dataValues_.push_back(getPntrToComponent(getNumberOfComponents()-1));
    }
    for(unsigned i=0; i<nga.size(); i++) {
      std::string num;
      Tools::convert(i,num);
      addComponent("exp-"+num);
      componentIsNotPeriodic("exp-"+num);
      Value* comp=getPntrToComponent("exp-"+num);
      comp->set(exppre[i]);
    }
  }

  nga_offset_.resize(nga.size(),0);
  for(unsigned i=1; i<nga.size(); i++) {
    nga_offset_[i]=nga_offset_[i-1]+nga[i-1];
  }

  requestAtoms(nl->getFullAtomList(), false);
  if(getDoScore()) {
    setParameters(exppre);
    Initialise(nga.size());
  }
  setDerivatives();
  checkRead();
}

void PRE::calculate() {
  std::vector<Vector> deriv(tot_size, Vector{0,0,0});
  std::vector<double> fact(nga.size(), 0.);

  // cycle over the number of PRE
  OpenMP::parallelFor(nga.size(),OpenMP::getNumThreads(),[&](unsigned i) {
    Tensor dervir;
    double pre=0;
    const unsigned index=nga_offset_[i];
    const double c_aver=constant/static_cast<double>(nga[i]);
    Value* val=dataValues_[i];
    // cycle over equivalent atoms
    for(unsigned j=0; j<nga[i]; j++) {
      // the first atom is always the same (the paramagnetic group)
      const unsigned i0=nl->getClosePair(index+j).first;
      const unsigned i1=nl->getClosePair(index+j).second;

      Vector distance;
      if(pbc) {
        distance=pbcDistance(getPosition(i0),getPosition(i1));
      } else {
        distance=delta(getPosition(i0),getPosition(i1));
      }

      const double r2=distance.modulo2();
      const double r6=r2*r2*r2;
      const double r8=r6*r2;
      const double tmpir6=c_aver/r6;
      const double tmpir8=-6.*c_aver/r8;

      pre += tmpir6;
      deriv[index+j] = -tmpir8*distance;
      if(!getDoScore()) {
        dervir   +=  Tensor(distance,deriv[index+j]);
      }
    }
    double tmpratio;
    if(!doratio) {
      tmpratio = pre ; //prova a caso per vedere se lui da problemi
      fact[i] = 1.; //prova a caso per vedere se lui da problemi
    } else {
      tmpratio = rtwo[i]*std::exp(-pre*inept) / (rtwo[i]+pre);
      fact[i] = -tmpratio*(inept+1./(rtwo[i]+pre));
    }
    const double ratio = tmpratio;
    val->set(ratio) ;
    if(!getDoScore()) {
      setBoxDerivatives(val, fact[i]*dervir);
      for(unsigned j=0; j<nga[i]; j++) {
        const unsigned i0=nl->getClosePair(index+j).first;
        const unsigned i1=nl->getClosePair(index+j).second;
        setAtomsDerivatives(val, i0,  fact[i]*deriv[index+j]);
        setAtomsDerivatives(val, i1, -fact[i]*deriv[index+j]);
      }
    } else {
      setCalcData(i, ratio);
    }
  });

  if(getDoScore()) {
    /* Metainference */
    Tensor dervir;
    double score = getScore();
    setScore(score);

    /* calculate final derivatives */
    Value* val=getPntrToComponent("score");
    for(unsigned i=0; i<nga.size(); i++) {
      const unsigned index=nga_offset_[i];
      // cycle over equivalent atoms
      for(unsigned j=0; j<nga[i]; j++) {
        const unsigned i0=nl->getClosePair(index+j).first;
        const unsigned i1=nl->getClosePair(index+j).second;

        Vector distance;
        if(pbc) {
          distance=pbcDistance(getPosition(i0),getPosition(i1));
        } else {
          distance=delta(getPosition(i0),getPosition(i1));
        }

        dervir += Tensor(distance,fact[i]*deriv[index+j]*getMetaDer(i));
        setAtomsDerivatives(val, i0,  fact[i]*deriv[index+j]*getMetaDer(i));
        setAtomsDerivatives(val, i1, -fact[i]*deriv[index+j]*getMetaDer(i));
      }
    }
    setBoxDerivatives(val, dervir);
  }
}

}
}
