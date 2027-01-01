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
#ifndef __PLUMED_adjmat_HbondMatrix_h
#define __PLUMED_adjmat_HbondMatrix_h

#include "AdjacencyMatrixBase.h"
#include "tools/SwitchingFunction.h"
#include "tools/Angle.h"
#include "tools/HostDevice.h"

#include <string>
#include <cmath>
#include <limits>

namespace PLMD {
namespace adjmat {
/// SF is the type of the switching function: SwitchingFunction on the CPU, SwitchingFunctionAccelerable (no CUSTOM) on the GPU
template <class SF>
class HbondMatrix {
public:
  SF distanceOOSwitch;
  SF distanceOHSwitch;
  SF angleSwitch;
  static void registerKeywords( Keywords& keys );
  template <typename myPTM>
  void parseInput( AdjacencyMatrixBase<HbondMatrix,myPTM>* action );
  PLUMED_HOST_DEVICE
  static void calculateWeight( const HbondMatrix& data,
                               const AdjacencyMatrixInput& input,
                               MatrixOutput output );
#ifdef _OPENACC
  void toACCDevice() const {
#pragma acc enter data copyin(this[0:1])
    distanceOOSwitch.toACCDevice();
    distanceOHSwitch.toACCDevice();
    angleSwitch.toACCDevice();
  }
  void removeFromACCDevice() const {
    angleSwitch.removeFromACCDevice();
    distanceOHSwitch.removeFromACCDevice();
    distanceOOSwitch.removeFromACCDevice();
#pragma acc exit data delete(this[0:1])
  }
#endif //_OPENACC
};


template <class SF>
void HbondMatrix<SF>::registerKeywords( Keywords& keys ) {
  // the CPU and GPU versions (HBOND_MATRIX_CPU, HBOND_MATRIX_ACC) are documented with the shortcut HBOND_MATRIX
  keys.setDisplayName("HBOND_MATRIX");
  keys.reset_style("GROUP","deprecated");
  keys.remove("ATOMS");
  keys.remove("GROUPA");
  keys.remove("GROUPB");
  keys.add("atoms-2","DONORS","The list of atoms which can donate a hydrogen bond");
  keys.add("atoms-2","ACCEPTORS","The list of atoms which can accept a hydrogen bond");
  keys.add("atoms","HYDROGENS","The list of atoms that can form the bridge between the two interesting parts "
           "of the structure.");
  keys.add("numbered","SWITCH","The switchingfunction that specifies how close a pair of atoms must be together for there to be a hydrogen bond between them");
  keys.linkActionInDocs("SWITCH","LESS_THAN");
  keys.add("numbered","HSWITCH","The switchingfunction that specifies how close the hydrogen must be to the donor atom of the hydrogen bond for it to be "
           "considered a hydrogen bond");
  keys.linkActionInDocs("HSWITCH","LESS_THAN");
  keys.add("numbered","ASWITCH","A switchingfunction that is used to specify what the angle between the vector connecting the donor atom to the acceptor atom and "
           "the vector connecting the donor atom to the hydrogen must be in order for it considered to be a hydrogen bond");
  keys.linkActionInDocs("ASWITCH","LESS_THAN");
}

template <class SF>
template <typename myPTM>
void HbondMatrix<SF>::parseInput( AdjacencyMatrixBase<HbondMatrix,myPTM>* action ) {
  std::string errors;
  std::string OOinput;
  action->parse("SWITCH",OOinput);
  if( OOinput.length()==0 ) {
    action->error("could not find SWITCH keyword");
  }
  distanceOOSwitch.set(OOinput,errors);
  if( errors.length()!=0 ) {
    action->error("problem reading SWITCH keyword : " + errors );
  }

  std::string OHinput;
  action->parse("HSWITCH",OHinput);
  if( OHinput.length()==0 ) {
    action->error("could not find HSWITCH keyword");
  }
  distanceOHSwitch.set(OHinput,errors);
  if( errors.length()!=0 ) {
    action->error("problem reading HSWITCH keyword : " + errors );
  }

  std::string anginput;
  action->parse("ASWITCH",anginput);
  if( anginput.length()==0 ) {
    action->error("could not find SWITCH keyword");
  }
  angleSwitch.set(anginput,errors);
  if( errors.length()!=0 ) {
    action->error("problem reading SWITCH keyword : " + errors );
  }

  // SWITCH bounds the donor-acceptor distance. Only HSWITCH bounds the
  // donor-hydrogen distance, which can be longer for a contributing triple.
  action->setLinkCellCutoff( false, distanceOOSwitch.get_dmax(), distanceOHSwitch.get_dmax(), true, true );
}

template <class SF>
PLUMED_HOST_DEVICE
void HbondMatrix<SF>::calculateWeight( const HbondMatrix& data,
                                       const AdjacencyMatrixInput& input,
                                       MatrixOutput output ) {
  // on the GPU the memory of the value is not zero when only the forces are needed
  output.val[0] = 0.0;
  Vector ood = input.pos;
  double ood_l = ood.modulo2(); // acceptor - donor
  if( ood_l<epsilon) {
    return;
  }
  double ood_df;
  double ood_sw=data.distanceOOSwitch.calculateSqr( ood_l, ood_df );

  for(unsigned i=0; i<input.natoms; ++i) {
    Vector ohd(input.extra_positions[i][0],
               input.extra_positions[i][1],
               input.extra_positions[i][2]);
    double ohd_l=ohd.modulo2();
    double ohd_df;
    double ohd_sw=data.distanceOHSwitch.calculateSqr( ohd_l, ohd_df );

    Angle a;
    Vector ood_adf;
    Vector ohd_adf;
    double angle=a.compute( ood, ohd, ood_adf, ohd_adf );
    double angle_df;
    double angle_sw=data.angleSwitch.calculate( angle, angle_df );
    output.val[0] += ood_sw*ohd_sw*angle_sw;

    if( !input.noderiv ) {
      Vector d1 = angle_sw*ohd_sw*(-ood_df)*ood
                  + angle_sw*ood_sw*(-ohd_df)*ohd
                  + ood_sw*ohd_sw*angle_df*angle*(-ood_adf-ohd_adf);
      output.deriv[0] += d1[0];
      output.deriv[1] += d1[1];
      output.deriv[2] += d1[2];
      Vector d2 = angle_sw*ohd_sw*(+ood_df)*ood
                  + ood_sw*ohd_sw*angle_df*angle*ood_adf;
      output.deriv[3] += d2[0];
      output.deriv[4] += d2[1];
      output.deriv[5] += d2[2];
      Vector d3 = angle_sw*ood_sw*(+ohd_df)*ohd
                  + ood_sw*ohd_sw*angle_df*angle*ohd_adf;
      output.deriv[6+i*3+0] = d3[0];
      output.deriv[6+i*3+1] = d3[1];
      output.deriv[6+i*3+2] = d3[2];
      Tensor vir = angle_sw*ohd_sw*(-ood_df)*Tensor(ood,ood)
                   + angle_sw*ood_sw*(-ohd_df)*Tensor(ohd,ohd)
                   - ood_sw*ohd_sw*angle_df*angle*(Tensor(ood,ood_adf)
                       + Tensor(ohd,ohd_adf));
      output.deriv[6 + 3*input.natoms + 0] += vir[0][0];
      output.deriv[6 + 3*input.natoms + 1] += vir[0][1];
      output.deriv[6 + 3*input.natoms + 2] += vir[0][2];
      output.deriv[6 + 3*input.natoms + 3] += vir[1][0];
      output.deriv[6 + 3*input.natoms + 4] += vir[1][1];
      output.deriv[6 + 3*input.natoms + 5] += vir[1][2];
      output.deriv[6 + 3*input.natoms + 6] += vir[2][0];
      output.deriv[6 + 3*input.natoms + 7] += vir[2][1];
      output.deriv[6 + 3*input.natoms + 8] += vir[2][2];
    }
  }
}

}
}
#endif
