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
#include "UmbrellasExpansion.h"
#include "core/ActionRegister.h"

namespace PLMD {
namespace opes {

//+PLUMEDOC OPES_EXPANSION_CV ECV_UMBRELLAS_LINE
/*
Target a multiumbrella ensemble, by combining systems each with a parabolic bias potential at a different location.

Any set of collective variables $\mathbf{s}$ can be used as ARG.

$$
  \Delta u_{\mathbf{s}_i}(\mathbf{s})=\sum_j^{\text{dim}}\frac{([s]_j-[s_i]_j)^2}{2\sigma^2}\, .
$$

The Gaussian umbrellas are placed along a line, from CV_MIN to CV_MAX.
The umbrellas are placed at a distance SIGMA*SPACING from each other, if you need more flexibility use [ECV_UMBRELLAS_FILE](ECV_UMBRELLAS_FILE.md).
The unbiased fluctuations in the basin usually are a reasonable guess for the value of SIGMA.
Typically, a SPACING greater than 1 can lead to faster convergence, by reducing the total number of umbrellas.
The umbrellas can be multidimensional, but the CVs dimensions should be rescaled since a single SIGMA must be used.

The keyword BARRIER can be helpful to avoid breaking your system due to a too strong initial bias.
It limits the initial guess for the $\Delta F$ of the umbrellas far from the starting point, which would otherwise grow with the square of the distance.
The limit is on the total initial bias, not on the one along each CV. If you combine multiple umbrellas ECVs you must set the same BARRIER for all of them, at least as high as the highest free energy barrier you expect along any of the CVs.
If you think the placed umbrellas will not cover the whole unbiased probability distribution you should add it explicitly to the target, with the flag ADD_P0, for more robust convergence.
See also Appendix B of the paper cited below for more details on these last two options.

The flag LOWER_HALF_ONLY modifies the ECVs so that they are set to zero when $\mathbf{s}>\mathbf{s}_i$, as in [LOWER_WALLS](LOWER_WALLS.md).
This can be useful e.g. when the CV used is the [ENERGY](ENERGY.md) and one wants to sample a broad range of high energy values, similar to [ECV_MULTITHERMAL](ECV_MULTITHERMAL.md) but with a flat energy distribution as target.
By pushing only from below one can avoid too extreme forces that could crash the simulation.

## Examples

```plumed
cv: DISTANCE ATOMS=1,2
ecv: ECV_UMBRELLAS_LINE ARG=cv CV_MIN=1.2 CV_MAX=4.3 SIGMA=0.5 SPACING=1.5
opes: OPES_EXPANDED ARG=ecv.* PACE=500
```

It is also possible to combine different ECV_UMBRELLAS_LINE to build a grid of CV values that will be sampled.
For example the following code will sample a whole 2D region of cv1 and cv2.

```plumed
cv1: DISTANCE ATOMS=1,2
ecv2: ECV_UMBRELLAS_LINE ARG=cv1 CV_MIN=1.2 CV_MAX=4.3 SIGMA=0.5

cv2: DISTANCE ATOMS=3,4
ecv1: ECV_UMBRELLAS_LINE ARG=cv2 CV_MIN=13.8 CV_MAX=21.4 SIGMA=4.3

opes: OPES_EXPANDED ARG=ecv1.*,ecv2.* PACE=500
```

*/
//+ENDPLUMEDOC

class ECVumbrellasLine :
  public UmbrellasExpansion {
public:
  explicit ECVumbrellasLine(const ActionOptions&);
  static void registerKeywords(Keywords& keys);
};

PLUMED_REGISTER_ACTION(ECVumbrellasLine,"ECV_UMBRELLAS_LINE")

void ECVumbrellasLine::registerKeywords(Keywords& keys) {
  UmbrellasExpansion::registerKeywords(keys);
  keys.add("compulsory","CV_MIN","the minimum of the CV range to be explored");
  keys.add("compulsory","CV_MAX","the maximum of the CV range to be explored");
  keys.add("compulsory","SIGMA","sigma of the umbrella Gaussians");
  keys.add("compulsory","SPACING","1","the distance between umbrellas, in units of SIGMA");
  keys.addDOI("10.1103/PhysRevX.10.041034");
}

ECVumbrellasLine::ECVumbrellasLine(const ActionOptions&ao)
  : Action(ao)
  , UmbrellasExpansion(ao) {
//set umbrellas
  double sigma;
  parse("SIGMA",sigma);
  plumed_massert(sigma>0,"SIGMA must be greater than zero");
  std::vector<double> cv_min;
  std::vector<double> cv_max;
  parseVector("CV_MIN",cv_min);
  parseVector("CV_MAX",cv_max);
  plumed_massert(cv_min.size()==getNumberOfArguments(),"wrong number of CV_MINs");
  plumed_massert(cv_max.size()==getNumberOfArguments(),"wrong number of CV_MAXs");
  double spacing;
  parse("SPACING",spacing);
  plumed_massert(spacing>0,"SPACING must be greater than zero");
  double length=0;
  for(unsigned j=0; j<getNumberOfArguments(); j++) {
    length+=std::pow(cv_max[j]-cv_min[j],2);
  }
  length=std::sqrt(length);
  unsigned sizeUmbrellas=1+std::round(length/(sigma*spacing));
  centers_.resize(getNumberOfArguments()); //centers_[cv][umbrellas]
  unsigned full_period=0;
  for(unsigned j=0; j<getNumberOfArguments(); j++) {
    centers_[j].resize(sizeUmbrellas);
    if(sizeUmbrellas>1)
      for(unsigned k=0; k<sizeUmbrellas; k++) {
        centers_[j][k]=cv_min[j]+k*(cv_max[j]-cv_min[j])/(sizeUmbrellas-1);
      } else {
      centers_[j][0]=(cv_min[j]+cv_max[j])/2.;
    }
    if(getPntrToArgument(j)->isPeriodic()) {
      double min,max;
      std::string min_str,max_str;
      getPntrToArgument(j)->getDomain(min,max);
      getPntrToArgument(j)->getDomain(min_str,max_str);
      plumed_massert(cv_min[j]>=min,"ARG "+std::to_string(j)+": CV_MIN cannot be smaller than the periodic bound "+min_str);
      plumed_massert(cv_max[j]<=max,"ARG "+std::to_string(j)+": CV_MAX cannot be greater than the periodic bound "+max_str);
      if(cv_min[j]==min && cv_max[j]==max) {
        full_period++;
      }
    }
  }
  if(full_period==getNumberOfArguments() && sizeUmbrellas>1) { //first and last are the same point
    sizeUmbrellas--;
    for(unsigned j=0; j<getNumberOfArguments(); j++) {
      centers_[j].pop_back();
    }
  }

  checkRead();

  setUmbrellas(std::vector<std::vector<double>>(getNumberOfArguments(),std::vector<double>(sizeUmbrellas,sigma)));

//printing some info
  std::ostringstream info;
  info<<"    with SIGMA = "<<sigma<<"\n    and SPACING = "<<spacing<<"\n";
  printUmbrellasInfo(info.str());
}

}
}
