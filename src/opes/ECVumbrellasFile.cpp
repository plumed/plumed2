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
#include "tools/File.h"

namespace PLMD {
namespace opes {

//+PLUMEDOC OPES_EXPANSION_CV ECV_UMBRELLAS_FILE
/*
Target a multiumbrella ensemble, by combining systems each with a parabolic bias potential at a different location.

Any set of collective variables $\mathbf{s}$ can be used as ARG.
The positions $\mathbf{s}_i$ and dimension $\mathbf{\sigma}_i$ of the umbrellas are read from file.

$$
  \Delta u_{\mathbf{s}_i}(\mathbf{s})=\sum_j^{\text{dim}}\frac{([s]_j-[s_i]_j)^2}{2[\sigma_i]_j^2}\, .
$$

Notice that $\mathbf{\sigma}_i$ is diagonal, thus only one SIGMA per CV has to be specified for each umbrella.
You can choose the umbrellas manually, or place them on a grid, or along a path, similar to [PATH](PATH.md).
They must cover all the CV space that one wishes to sample.

The first column of the umbrellas file is always ignored and must be called "time".
You can also use as input file a STATE file from an earlier [OPES_METAD](OPES_METAD.md) run (or an [OPES_METAD_EXPLORE](OPES_METAD_EXPLORE.md) run, if you combine it with other ECVs).

Similarly to [ECV_UMBRELLAS_LINE](ECV_UMBRELLAS_LINE.md), you should set the flag ADD_P0 if you think your umbrellas might not properly cover all the CV region relevant for the unbiased distribution.
You can also use BARRIER to set the maximum barrier height to be explored, and avoid huge biases at the beginning of your simulation.
If you combine multiple umbrellas ECVs you must set the same BARRIER for all of them.
See also Appendix B of the paper cited below for more details on these last two options.

## Examples

```plumed
#SETTINGS INPUTFILES=extras/Umbrellas.data

cv1: DISTANCE ATOMS=1,2
cv2: DISTANCE ATOMS=3,4
cv3: DISTANCE ATOMS=4,1
ecv: ECV_UMBRELLAS_FILE ...
   ARG=cv1,cv2,cv3
   FILE=extras/Umbrellas.data
   ADD_P0 BARRIER=70
...
opes: OPES_EXPANDED ARG=ecv.* PACE=500
PRINT FILE=COLVAR STRIDE=500 ARG=cv1,cv2,cv3,opes.bias
```

*/
//+ENDPLUMEDOC

class ECVumbrellasFile :
  public UmbrellasExpansion {
public:
  explicit ECVumbrellasFile(const ActionOptions&);
  static void registerKeywords(Keywords& keys);
};

PLUMED_REGISTER_ACTION(ECVumbrellasFile,"ECV_UMBRELLAS_FILE")

void ECVumbrellasFile::registerKeywords(Keywords& keys) {
  UmbrellasExpansion::registerKeywords(keys);
  keys.add("compulsory","FILE","the name of the file containing the umbrellas");
  keys.addDOI("10.1103/PhysRevX.10.041034");
}

ECVumbrellasFile::ECVumbrellasFile(const ActionOptions&ao)
  : Action(ao)
  , UmbrellasExpansion(ao) {
//get number of CVs
  const unsigned ncv=getNumberOfArguments();
  centers_.resize(ncv);
  std::vector<std::vector<double>> sigmas(ncv);

//set umbrellas
  std::string umbrellasFileName;
  parse("FILE",umbrellasFileName);
  IFile ifile;
  ifile.link(*this);
  if(ifile.FileExist(umbrellasFileName)) {
    log.printf("  reading from FILE '%s'\n",umbrellasFileName.c_str());
    ifile.open(umbrellasFileName);
    ifile.allowIgnoredFields();
    double time; //first field is ignored
    while(ifile.scanField("time",time)) {
      for(unsigned j=0; j<ncv; j++) {
        double centers_j;
        ifile.scanField(getPntrToArgument(j)->getName(),centers_j);
        centers_[j].push_back(centers_j); //this might be slow
      }
      for(unsigned j=0; j<ncv; j++) {
        double sigmas_j;
        ifile.scanField("sigma_"+getPntrToArgument(j)->getName(),sigmas_j);
        sigmas[j].push_back(sigmas_j);
      }
      ifile.scanField();
    }
  } else {
    plumed_merror("Umbrellas FILE '"+umbrellasFileName+"' not found");
  }

  checkRead();

//extra consistency checks
  const unsigned sizeUmbrellas=centers_[0].size();
  plumed_massert(sizeUmbrellas>0,"no umbrellas found in FILE");
  for(unsigned j=0; j<ncv; j++) {
    plumed_massert(centers_[j].size()==sizeUmbrellas,"mismatch in the number of centers read from file");
    plumed_massert(sigmas[j].size()==sizeUmbrellas,"mismatch in the number of sigmas read from file");
    for(double sigma : sigmas[j]) {
      plumed_massert(sigma>0,"the sigmas read from file must be greater than zero");
    }
  }

  setUmbrellas(sigmas);

//printing some info
  printUmbrellasInfo();
}

}
}
