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
#include "Bias.h"
#include "core/ActionRegister.h"
#include "tools/Checkpoint.h"

namespace PLMD {
namespace bias {

//+PLUMEDOC BIAS MOVINGRESTRAINT
/*
Add a time-dependent, harmonic restraint on one or more variables.

This form of bias can be used to perform the steered MD
and Jarzynski sampling calculations that are discussed in the papers cited below.

The harmonic restraint on your system is given by:

$$
V(\vec{s},t) = \frac{1}{2} \kappa(t) ( \vec{s} - \vec{s}_0(t) )^2
$$

The time dependence of $\kappa$ and $\vec{s}_0$ are specified by a list of
STEP, KAPPA and AT keywords.  These keywords tell plumed what values $\kappa$ and $\vec{s}_0$
should have at the time specified by the corresponding STEP keyword.  In between these times
the values of $\kappa$ and $\vec{s}_0$ are linearly interpolated.

## Examples

The following input is dragging the distance between atoms 2 and 4
from 1 to 2 in the first 1000 steps, then back in the next 1000 steps.
In the following 500 steps the restraint is progressively switched off.

```plumed
DISTANCE ATOMS=2,4 LABEL=d
MOVINGRESTRAINT ...
  ARG=d
  STEP0=0    AT0=1.0 KAPPA0=100.0
  STEP1=1000 AT1=2.0
  STEP2=2000 AT2=1.0
  STEP3=2500         KAPPA3=0.0
... MOVINGRESTRAINT
```

The following input is progressively building restraints
distances between atoms 1 and 5 and between atoms 2 and 4
in the first 1000 steps. Afterwards, the restraint is kept
static.

```plumed
DISTANCE ATOMS=1,5 LABEL=d1
DISTANCE ATOMS=2,4 LABEL=d2
MOVINGRESTRAINT ...
  ARG=d1,d2
  STEP0=0    AT0=1.0,1.5 KAPPA0=0.0,0.0
  STEP1=1000 AT1=1.0,1.5 KAPPA1=1.0,1.0
... MOVINGRESTRAINT
```

The following input is progressively bringing atoms 1 and 2
close to each other with an upper wall

```plumed
DISTANCE ATOMS=1,2 LABEL=d1
MOVINGRESTRAINT ...
  ARG=d1
  VERSE=U
  STEP0=0    AT0=1.0 KAPPA0=10.0
  STEP1=1000 AT1=0.0
... MOVINGRESTRAINT
```

By default the Action is issuing some values which are
the work on each degree of freedom, the center of the harmonic potential,
the total bias deposited

For periodic arguments, the `_cntr` outputs give the interpolated center without
wrapping it into the periodic domain. They can jump by whole periods at a
schedule point if the next segment starts from a different periodic image.

(See also [DISTANCE](DISTANCE.md)).

!!! attention ""

    Work is not computed properly when KAPPA is time dependent.

## Restart

The centers and the force constants depend only on the step, so they are the same after a restart.
With [RESTART](RESTART.md) and no checkpoint the work starts again from zero.
With [CHECKPOINT](CHECKPOINT.md) the work and the data of the previous step are stored, and the restart is exact.
When restarting from an older checkpoint that does not contain the previous
center image, the first work increment uses the nearest periodic displacement.

*/
//+ENDPLUMEDOC


class MovingRestraint : public Bias {
  std::vector<std::vector<double> > at;
  std::vector<std::vector<double> > kappa;
  std::vector<long long int> step;
  std::vector<std::vector<double> > centerOffsets;
  std::vector<double> oldCenterOffset;
  std::vector<double> oldaa;
  std::vector<double> oldk;
  std::vector<double> olddpotdk;
  std::vector<double> oldf;
  std::vector<std::string> verse;
  std::vector<double> work;
  //memeber used as temporary working objects
  std::vector<double> kk,aa,f,dpotdk;
  std::vector<Value*> valueCntr;
  std::vector<Value*> valueWork;
  std::vector<Value*> valueKappa;
  Value* valueTotWork=nullptr;
  Value* valueForce2=nullptr;
public:
  explicit MovingRestraint(const ActionOptions&);
  void calculate() override;
  static void registerKeywords( Keywords& keys );
  bool hasCheckpointState() const override {
    return true;
  }
  void writeCheckpoint(CheckpointWriter& w) override;
  void readCheckpoint(CheckpointReader& r) override;
};

PLUMED_REGISTER_ACTION(MovingRestraint,"MOVINGRESTRAINT")

void MovingRestraint::registerKeywords( Keywords& keys ) {
  Bias::registerKeywords(keys);
  keys.add("compulsory","VERSE","B","Tells plumed whether the restraint is only acting for CV larger (U) or smaller (L) than "
           "the restraint or whether it is acting on both sides (B)");
  keys.add("numbered","STEP","This keyword appears multiple times as STEPx with x=0,1,2,...,n. Each value given represents "
           "the MD step at which the restraint parameters take the values KAPPAx and ATx.");
  keys.reset_style("STEP","compulsory");
  keys.add("numbered","AT","ATx is equal to the position of the restraint at time STEPx. For intermediate times this parameter "
           "is linearly interpolated. If no ATx is specified for STEPx then the values of AT are kept constant "
           "during the interval of time between STEP(x-1) and STEPx.");
  keys.reset_style("AT","compulsory");
  keys.add("numbered","KAPPA","KAPPAx is equal to the value of the force constants at time STEPx. For intermediate times this "
           "parameter is linearly interpolated.  If no KAPPAx is specified for STEPx then the values of KAPPAx "
           "are kept constant during the interval of time between STEP(x-1) and STEPx.");
  keys.reset_style("KAPPA","compulsory");
  keys.addOutputComponent("work","default","scalar","the total work performed changing this restraint");
  keys.addOutputComponent("force2","default","scalar","the instantaneous value of the squared force due to this bias potential");
  keys.addOutputComponent("_cntr","default","scalar","one or multiple instances of this quantity can be referenced elsewhere in the input file. "
                          "these quantities will named with  the arguments of the bias followed by "
                          "the character string _cntr. These quantities give the instantaneous position "
                          "of the center of the harmonic potential.");
  keys.addOutputComponent("_work","default","scalar","one or multiple instances of this quantity can be referenced elsewhere in the input file. "
                          "These quantities will named with the arguments of the bias followed by "
                          "the character string _work. These quantities tell the user how much work has "
                          "been done by the potential in dragging the system along the various colvar axis.");
  keys.addOutputComponent("_kappa","default","scalar","one or multiple instances of this quantity can be referenced elsewhere in the input file. "
                          "These quantities will named with the arguments of the bias followed by "
                          "the character string _kappa. These quantities tell the user the time dependent value of kappa.");
  keys.addDOI("10.1126/science.271.5251.997");
  keys.addDOI("10.1103/PhysRevLett.78.2690");
}

MovingRestraint::MovingRestraint(const ActionOptions&ao):
  PLUMED_BIAS_INIT(ao),
  verse(getNumberOfArguments()),
  kk(getNumberOfArguments()),
  aa(getNumberOfArguments()),
  f(getNumberOfArguments()),
  dpotdk(getNumberOfArguments()) {
  parseVector("VERSE",verse);
  for(const auto & v : verse) {
    if(v!="U" && v!="L" && v!="B") {
      error("VERSE should be U, L or B, found " + v);
    }
  }
  std::vector<long long int> ss(1);
  ss[0]=-1;
  for(int i=0;; i++) {
    // Read in step
    if( !parseNumberedVector("STEP",i,ss) ) {
      break;
    }
    for(unsigned j=0; j<step.size(); j++) {
      if(ss[0]<step[j]) {
        error("in moving restraint step number must always increase");
      }
    }
    step.push_back(ss[0]);

    // Try to read kappa
    if( !parseNumberedVector("KAPPA",i,kk) ) {
      if(i==0) {
        error("KAPPA0 is required");
      }
      kk=kappa[i-1];
    }
    kappa.push_back(kk);

    // Now read AT
    if( !parseNumberedVector("AT",i,aa) ) {
      if(i==0) {
        error("AT0 is required");
      }
      aa=at[i-1];
    }
    at.push_back(aa);
  }
  if(step.empty()) {
    error("STEP0 is required");
  }
  checkRead();

  // Track the periodic image of each schedule point along the interpolated path.
  centerOffsets.assign(at.size(),std::vector<double>(getNumberOfArguments(),0.0));
  for(unsigned i=1; i<at.size(); ++i) {
    for(unsigned j=0; j<getNumberOfArguments(); ++j) {
      const double previous=at[i-1][j];
      const double current=at[i][j];
      centerOffsets[i][j]=centerOffsets[i-1][j]+(difference(j,previous,current)-(current-previous));
    }
  }

  for(unsigned i=0; i<step.size(); i++) {
    log.printf("  step%u %lld\n",i,step[i]);
    log.printf("  at");
    for(unsigned j=0; j<at[i].size(); j++) {
      log.printf(" %f",at[i][j]);
    }
    log.printf("\n");
    log.printf("  with force constant");
    for(unsigned j=0; j<kappa[i].size(); j++) {
      log.printf(" %f",kappa[i][j]);
    }
    log.printf("\n");
  };

  addComponent("force2");
  componentIsNotPeriodic("force2");
  valueForce2=getPntrToComponent("force2");

  // add the centers of the restraint as additional components that can be retrieved (useful for debug)

  std::string comp;
  for(unsigned i=0; i< getNumberOfArguments() ; i++) {
    comp=getPntrToArgument(i)->getName()+"_cntr"; // each spring has its own center
    addComponent(comp);
    componentIsNotPeriodic(comp);
    valueCntr.push_back(getPntrToComponent(comp));
    comp=getPntrToArgument(i)->getName()+"_work"; // each spring has its own work
    addComponent(comp);
    componentIsNotPeriodic(comp);
    valueWork.push_back(getPntrToComponent(comp));
    comp=getPntrToArgument(i)->getName()+"_kappa"; // each spring has its own kappa
    addComponent(comp);
    componentIsNotPeriodic(comp);
    valueKappa.push_back(getPntrToComponent(comp));
    work.push_back(0.); // initialize the work value
  }
  addComponent("work");
  componentIsNotPeriodic("work");
  valueTotWork=getPntrToComponent("work");

  log<<"  Bibliography ";
  log<<cite("Grubmuller, Heymann, and Tavan, Science 271, 997 (1996)")<<"\n";

}

// the work is accumulated from the previous step, which can only be
// reproduced after a restart if the previous forces and centres are stored
void MovingRestraint::writeCheckpoint(CheckpointWriter& w) {
  w.write("work",work);
  w.write("oldaa",oldaa);
  if(!oldCenterOffset.empty()) {
    w.write("old_center_offset",oldCenterOffset);
  }
  w.write("oldk",oldk);
  w.write("olddpotdk",olddpotdk);
  w.write("oldf",oldf);
}

void MovingRestraint::readCheckpoint(CheckpointReader& r) {
  r.read("work",work);
  r.read("oldaa",oldaa);
  if(r.has("old_center_offset")) {
    r.read("old_center_offset",oldCenterOffset);
    plumed_massert(oldCenterOffset.size()==oldaa.size(),"checkpoint: wrong number of center offsets for "+getLabel());
  } else {
    oldCenterOffset.clear();
  }
  r.read("oldk",oldk);
  r.read("olddpotdk",olddpotdk);
  r.read("oldf",oldf);
  plumed_massert(work.size()==getNumberOfArguments(),"checkpoint: wrong number of arguments for "+getLabel());
}

void MovingRestraint::calculate() {
  double ene=0.0;
  double totf2=0.0;
  const bool trial=isCalculationOnly();
  unsigned narg=getNumberOfArguments();
  long long int now=getStep();
  unsigned segment=0;
  if(now<=step[0]) {
    kk=kappa[0];
    aa=at[0];
    if(!trial) {
      oldaa=at[0];
      oldCenterOffset=centerOffsets[0];
      oldk=kappa[0];
      olddpotdk.resize(narg);
      oldf.resize(narg);
    }
  } else if(now>=step[step.size()-1]) {
    segment=step.size()-1;
    kk=kappa[segment];
    aa=at[segment];
  } else {
    unsigned i=0;
    for(i=1; i<step.size()-1; i++)
      if(now<step[i]) {
        break;
      }
    segment=i-1;
    double c2=(now-step[i-1])/double(step[i]-step[i-1]);
    double c1=1.0-c2;
    for(unsigned j=0; j<narg; j++) {
      kk[j]=(c1*kappa[i-1][j]+c2*kappa[i][j]);
    }
    for(unsigned j=0; j<narg; j++) {
      const double a1=at[i-1][j];
      const double a2=at[i][j];
      aa[j]=(c1*a1+c2*(a1+difference(j,a1,a2)));
    }
  }
  const auto& centerOffset=centerOffsets[segment];
  double tot_work=0.0;
  for(unsigned i=0; i<narg; ++i) {
    const double cv=difference(i,aa[i],getArgument(i)); // this gives: getArgument(i) - aa[i]
    valueCntr[i]->set(aa[i]);
    const double k=kk[i];
    // with VERSE=U (L) the restraint acts only when the CV is larger (smaller) than the center:
    // otherwise the potential, the force and the derivative with respect to kappa are zero
    const bool acting=!( (verse[i]=="U" && cv<0) || (verse[i]=="L" && cv>0) );
    if(acting) {
      f[i]=-k*cv;
      dpotdk[i]=0.5*cv*cv;
      ene+=0.5*k*cv*cv;
    } else {
      f[i]=0.0;
      dpotdk[i]=0.0;
    }
    if(!trial && oldaa.size()==aa.size() && oldf.size()==f.size()) {
      // Older checkpoints did not store the image of the previous center.
      const double deltaCenter=oldCenterOffset.empty() ? difference(i,oldaa[i],aa[i])
                               : (aa[i]-oldaa[i])+(centerOffset[i]-oldCenterOffset[i]);
      work[i]+=0.5*(oldf[i]+f[i])*deltaCenter + 0.5*( dpotdk[i]+olddpotdk[i] )*(kk[i]-oldk[i]);
    }
    valueWork[i]->set(work[i]);
    valueKappa[i]->set(kk[i]);
    tot_work+=work[i];
    setOutputForce(i,f[i]);
    totf2+=f[i]*f[i];
  }
  valueTotWork->set(tot_work);
  if(!trial) {
    oldf=f;
    oldaa=aa;
    oldCenterOffset=centerOffset;
    oldk=kk;
    olddpotdk=dpotdk;
  }
  setBias(ene);
  valueForce2->set(totf2);
}

}
}


