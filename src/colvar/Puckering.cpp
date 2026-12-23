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
#include "Colvar.h"
#include "core/PlumedMain.h"
#include "core/ActionRegister.h"
#include "tools/Torsion.h"

#include <array>

namespace PLMD {
namespace colvar {

//+PLUMEDOC COLVAR PUCKERING
/*
Calculate sugar pseudorotation coordinates.

This command can be used to calculate pseudorotations for the rings in sugars (puckers). It works for both
5-membered and 6-membered rings. Notice that there are two different implementations depending if
one passes 5 or 6 atoms in the ATOMS keyword. This input tells plumed to print the puckering phase angle of the
 second nucleotide of a RNA molecule on file COLVAR.

```plumed
#SETTINGS MOLFILE=regtest/basic/rt65/AA.pdb
MOLINFO STRUCTURE=regtest/basic/rt65/AA.pdb MOLTYPE=rna
puck: PUCKERING ATOMS=@sugar-2
PRINT ARG=puck.phs FILE=COLVAR
```

For 5-membered rings the implementation is the one discussed in the first of the papers in the bibliography below.
This implementation is simple and can be used in RNA to distinguish C2'-endo and C3'-endo conformations.
Both the polar coordinates (phs and amp) and the Cartesian coordinates (Zx and Zy) are provided.
C2'-endo conformations have negative Zx, whereas C3'-endo conformations have positive Zy.
The notation is consistent with the notation in that first paper.
The five atoms should be provided as C4',O4',C1',C2',C3'.
Notice that this is the same order that can be obtained using the [MOLINFO](MOLINFO.md) syntax (see example below).

For 6-membered rings the implementation is the general Cremer-Pople one that is discussed in the second and third
papers in the bibliography.
This implementation provides both a triplet with Cartesian components (qx, qy, and qz)
and a triplet of polar components (amplitude, phi, and theta).
Applications of this particular implementation are yet to be published (paper in preparation).

!!! note "sign error in earlier versions"

    The 6-membered ring implementation distributed with previous versions of PLUMED lead to
    qx and qy values that had an opposite sign with respect to those originally defined in the
    thid reference in the bibliograph below.  The bug was fixed in version 2.5.

*/
//+ENDPLUMEDOC

class Puckering : public Colvar {
  Value* vzx=nullptr;
  Value* vzy=nullptr;
  Value* vph=nullptr;
  Value* vam=nullptr;
  Value* vqx=nullptr;
  Value* vqy=nullptr;
  Value* vqz=nullptr;
  Value* vphi=nullptr;
  Value* vamplitude=nullptr;
  Value* vtheta=nullptr;

public:
  explicit Puckering(const ActionOptions&);
  void calculate() override;
  static void registerKeywords(Keywords& keys);
  void calculate5m();
  void calculate6m();
};

PLUMED_REGISTER_ACTION(Puckering,"PUCKERING")

void Puckering::registerKeywords(Keywords& keys) {
  Colvar::registerKeywords( keys );
  keys.remove("NOPBC");
  keys.add("atoms","ATOMS","the five or six atoms of the sugar ring in the proper order");
  keys.addOutputComponent("phs","default","scalar","Pseudorotation phase (5 membered rings)");
  keys.addOutputComponent("amp","default","scalar","Pseudorotation amplitude (5 membered rings)");
  keys.addOutputComponent("Zx","default","scalar","Pseudorotation x Cartesian component (5 membered rings)");
  keys.addOutputComponent("Zy","default","scalar","Pseudorotation y Cartesian component (5 membered rings)");
  keys.addOutputComponent("phi","default","scalar","Pseudorotation phase (6 membered rings)");
  keys.addOutputComponent("theta","default","scalar","Theta angle (6 membered rings)");
  keys.addOutputComponent("amplitude","default","scalar","Pseudorotation amplitude (6 membered rings)");
  keys.addOutputComponent("qx","default","scalar","Cartesian component x (6 membered rings)");
  keys.addOutputComponent("qy","default","scalar","Cartesian component y (6 membered rings)");
  keys.addOutputComponent("qz","default","scalar","Cartesian component z (6 membered rings)");
  keys.addDOI("10.1021/ct401013s");
  keys.addDOI("10.1021/ja00839a011");
  keys.addDOI("10.1021/ja068411o");
}

Puckering::Puckering(const ActionOptions&ao):
  PLUMED_COLVAR_INIT(ao) {
  std::vector<AtomNumber> atoms;
  parseAtomList("ATOMS",atoms);
  if(atoms.size()!=5 && atoms.size()!=6) {
    error("only for 5 or 6-membered rings");
  }
  checkRead();

  if(atoms.size()==5) {
    log.printf("  between atoms %d %d %d %d %d\n",atoms[0].serial(),atoms[1].serial(),atoms[2].serial(),atoms[3].serial(),atoms[4].serial());
  } else if(atoms.size()==6) {
    log.printf("  between atoms %d %d %d %d %d %d\n",atoms[0].serial(),atoms[1].serial(),atoms[2].serial(),atoms[3].serial(),atoms[4].serial(),atoms[5].serial());
  } else {
    error("ATOMS should specify 5 atoms");
  }

  if(atoms.size()==5) {
    addComponentWithDerivatives("phs");
    componentIsPeriodic("phs","-pi","pi");
    vph=getPntrToComponent("phs");
    addComponentWithDerivatives("amp");
    componentIsNotPeriodic("amp");
    vam=getPntrToComponent("amp");
    addComponentWithDerivatives("Zx");
    componentIsNotPeriodic("Zx");
    vzx=getPntrToComponent("Zx");
    addComponentWithDerivatives("Zy");
    componentIsNotPeriodic("Zy");
    vzy=getPntrToComponent("Zy");
  } else if(atoms.size()==6) {
    addComponentWithDerivatives("qx");
    componentIsNotPeriodic("qx");
    vqx=getPntrToComponent("qx");
    addComponentWithDerivatives("qy");
    componentIsNotPeriodic("qy");
    vqy=getPntrToComponent("qy");
    addComponentWithDerivatives("qz");
    componentIsNotPeriodic("qz");
    vqz=getPntrToComponent("qz");
    addComponentWithDerivatives("phi");
    componentIsPeriodic("phi","0","2pi");
    vphi=getPntrToComponent("phi");
    addComponentWithDerivatives("theta");
    componentIsNotPeriodic("theta");
    vtheta=getPntrToComponent("theta");
    addComponentWithDerivatives("amplitude");
    componentIsNotPeriodic("amplitude");
    vamplitude=getPntrToComponent("amplitude");
  }

  log<<"  Bibliography ";
  if(atoms.size()==5) {
    log<<plumed.cite("Huang, Giese, Lee, York, J. Chem. Theory Comput. 10, 1538 (2014)");
  }
  if(atoms.size()==6) {
    log<<plumed.cite("Cremer and Pople, J. Am. Chem. Soc. 97, 1354 (1975)");
  }
  log<<"\n";

  requestAtoms(atoms);
}

// calculator
void Puckering::calculate() {
  makeWhole();
  if(getNumberOfAtoms()==5) {
    calculate5m();
  } else {
    calculate6m();
  }
}

void Puckering::calculate5m() {

  Vector d0,d1,d2,d3,d4,d5;

  d0=delta(getPosition(2),getPosition(1));
  d1=delta(getPosition(3),getPosition(2));
  d2=delta(getPosition(4),getPosition(3));
  d3=delta(getPosition(4),getPosition(3));
  d4=delta(getPosition(0),getPosition(4));
  d5=delta(getPosition(1),getPosition(0));

  Vector dd0,dd1,dd2,dd3,dd4,dd5;

  PLMD::Torsion t;

  double v1=t.compute(d0,d1,d2,dd0,dd1,dd2);
  double v3=t.compute(d3,d4,d5,dd3,dd4,dd5);

  double Zx=(v1+v3)/(2.0*std::cos(4.0*pi/5.0));
  double Zy=(v1-v3)/(2.0*std::sin(4.0*pi/5.0));
  double phase=std::atan2(Zy,Zx);
  double amplitude=std::sqrt(Zx*Zx+Zy*Zy);

  Vector dZx_dR[5];
  Vector dZy_dR[5];

  dZx_dR[0]=(dd5-dd4);
  dZx_dR[1]=(dd0-dd5);
  dZx_dR[2]=(dd1-dd0);
  dZx_dR[3]=(dd2+dd3-dd1);
  dZx_dR[4]=(dd4-dd3-dd2);

  dZy_dR[0]=(dd4-dd5);
  dZy_dR[1]=(dd0+dd5);
  dZy_dR[2]=(dd1-dd0);
  dZy_dR[3]=(dd2-dd3-dd1);
  dZy_dR[4]=(dd3-dd4-dd2);

  for(unsigned j=0; j<5; j++) {
    dZx_dR[j]*=(1.0/(2.0*std::cos(4.0*pi/5.0)));
  }
  for(unsigned j=0; j<5; j++) {
    dZy_dR[j]*=(1.0/(2.0*std::sin(4.0*pi/5.0)));
  }

  Vector dphase_dR[5];
  for(unsigned j=0; j<5; j++) {
    dphase_dR[j]=(1.0/(Zx*Zx+Zy*Zy))*(-Zy*dZx_dR[j] + Zx*dZy_dR[j]);
  }

  Vector damplitude_dR[5];
  for(unsigned j=0; j<5; j++) {
    damplitude_dR[j]=(1.0/amplitude)*(Zx*dZx_dR[j] + Zy*dZy_dR[j]);
  }

  vzx->set(Zx);
  setAtomsDerivatives (vzx,0, dZx_dR[0]);
  setAtomsDerivatives (vzx,1, dZx_dR[1]);
  setAtomsDerivatives (vzx,2, dZx_dR[2]);
  setAtomsDerivatives (vzx,3, dZx_dR[3]);
  setAtomsDerivatives (vzx,4, dZx_dR[4]);
  setBoxDerivativesNoPbc(vzx);

  vzy->set(Zy);
  setAtomsDerivatives (vzy,0, dZy_dR[0]);
  setAtomsDerivatives (vzy,1, dZy_dR[1]);
  setAtomsDerivatives (vzy,2, dZy_dR[2]);
  setAtomsDerivatives (vzy,3, dZy_dR[3]);
  setAtomsDerivatives (vzy,4, dZy_dR[4]);
  setBoxDerivativesNoPbc(vzy);


  vph->set(phase);
  setAtomsDerivatives (vph,0, dphase_dR[0]);
  setAtomsDerivatives (vph,1, dphase_dR[1]);
  setAtomsDerivatives (vph,2, dphase_dR[2]);
  setAtomsDerivatives (vph,3, dphase_dR[3]);
  setAtomsDerivatives (vph,4, dphase_dR[4]);
  setBoxDerivativesNoPbc(vph);

  vam->set(amplitude);
  setAtomsDerivatives (vam,0, damplitude_dR[0]);
  setAtomsDerivatives (vam,1, damplitude_dR[1]);
  setAtomsDerivatives (vam,2, damplitude_dR[2]);
  setAtomsDerivatives (vam,3, damplitude_dR[3]);
  setAtomsDerivatives (vam,4, damplitude_dR[4]);
  setBoxDerivativesNoPbc(vam);


}

void Puckering::calculate6m() {

  std::array<Vector,6> r;
  for(unsigned i=0; i<6; i++) {
    r[i]=getPosition(i);
  }

  std::array<Vector,6> R;
  Vector center;
  for(unsigned j=0; j<6; j++) {
    center+=r[j]/6.0;
  }
  for(unsigned j=0; j<6; j++) {
    R[j]=(r[j]-center);
  }

  Vector Rp,Rpp;
  for(unsigned j=0; j<6; j++) {
    Rp +=R[j]*std::sin(2.0/6.0*pi*j);
  }
  for(unsigned j=0; j<6; j++) {
    Rpp+=R[j]*std::cos(2.0/6.0*pi*j);
  }

  Vector n=crossProduct(Rp,Rpp);
  Vector nhat=n/modulo(n);

  Tensor dn_dRp=dcrossDv1(Rp,Rpp);
  Tensor dn_dRpp=dcrossDv2(Rp,Rpp);

  Tensor dnhat_dn= 1.0/modulo(n)*( Tensor::identity() - extProduct(nhat,nhat));
  Tensor dnhat_dRp=matmul(dnhat_dn,dn_dRp);
  Tensor dnhat_dRpp=matmul(dnhat_dn,dn_dRpp);

  std::array<double,6> z;
  for(unsigned j=0; j<6; j++) {
    z[j]=dotProduct(R[j],nhat);
  }

  std::array<std::array<Vector,6>,6> dz_dR;

  for(unsigned i=0; i<6; i++)
    for(unsigned j=0; j<6; j++) {
      if(i==j) {
        dz_dR[i][j]+=nhat;
      }
      dz_dR[i][j]+=matmul(R[i],dnhat_dRp)*std::sin(2.0/6.0*pi*j);
      dz_dR[i][j]+=matmul(R[i],dnhat_dRpp)*std::cos(2.0/6.0*pi*j);
    }

  double B=0.0;
  for(unsigned j=0; j<6; j++) {
    B+=z[j]*std::cos(4.0/6.0*pi*j);
  }

  std::array<Vector,6> dB_dR;
  for(unsigned i=0; i<6; i++)
    for(unsigned j=0; j<6; j++) {
      dB_dR[i]+=dz_dR[j][i]*std::cos(4.0/6.0*pi*j);
    }
  Vector Bsum;
  for(unsigned j=0; j<6; j++) {
    Bsum+=dB_dR[j];
  }
  for(unsigned j=0; j<6; j++) {
    dB_dR[j]-=Bsum/6.0;
  };

  double A=0.0;
  for(unsigned j=0; j<6; j++) {
    A+=z[j]*std::sin(4.0/6.0*pi*j);
  }

  std::array<Vector,6> dA_dR;
  for(unsigned i=0; i<6; i++)
    for(unsigned j=0; j<6; j++) {
      dA_dR[i]+=dz_dR[j][i]*std::sin(4.0/6.0*pi*j);
    }
  Vector Asum;
  for(unsigned j=0; j<6; j++) {
    Asum+=dA_dR[j];
  }
  for(unsigned j=0; j<6; j++) {
    dA_dR[j]-=Asum/6.0;
  };

  double C=0.0;
  for(unsigned j=0; j<6; j++) {
    C+=z[j]*Tools::fastpow(-1.0,(j));
  }

  std::array<Vector,6> dC_dR;
  for(unsigned i=0; i<6; i++)
    for(unsigned j=0; j<6; j++) {
      dC_dR[i]+=dz_dR[j][i]*Tools::fastpow(-1.0,(j));
    }

  Vector Csum;
  for(unsigned j=0; j<6; j++) {
    Csum+=dC_dR[j];
  }
  for(unsigned j=0; j<6; j++) {
    dC_dR[j]-=Csum/6.0;
  };


// qx
  double qx = -A/std::sqrt(3);

// qx derivaties
  std::array<Vector,6> dqx_dR;
  for(unsigned j=0; j<6; j++) {
    dqx_dR[j]=-1/std::sqrt(3) * dA_dR[j];
  }

  vqx->set(qx);
  setAtomsDerivatives (vqx,0, dqx_dR[0] );
  setAtomsDerivatives (vqx,1, dqx_dR[1] );
  setAtomsDerivatives (vqx,2, dqx_dR[2] );
  setAtomsDerivatives (vqx,3, dqx_dR[3] );
  setAtomsDerivatives (vqx,4, dqx_dR[4] );
  setAtomsDerivatives (vqx,5, dqx_dR[5] );
  setBoxDerivativesNoPbc(vqx);

// qy
  double qy = B/std::sqrt(3);

// qy derivatives
  std::array<Vector,6> dqy_dR;
  for(unsigned j=0; j<6; j++) {
    dqy_dR[j]=1/std::sqrt(3) * dB_dR[j];
  }

  vqy->set(qy);
  setAtomsDerivatives (vqy,0, dqy_dR[0] );
  setAtomsDerivatives (vqy,1, dqy_dR[1] );
  setAtomsDerivatives (vqy,2, dqy_dR[2] );
  setAtomsDerivatives (vqy,3, dqy_dR[3] );
  setAtomsDerivatives (vqy,4, dqy_dR[4] );
  setAtomsDerivatives (vqy,5, dqy_dR[5] );
  setBoxDerivativesNoPbc(vqy);

// qz
  double qz = C/std::sqrt(6);

// qz derivatives
  std::array<Vector,6> dqz_dR;
  for(unsigned j=0; j<6; j++) {
    dqz_dR[j]=1/std::sqrt(6) * dC_dR[j];
  }

  vqz->set(qz);
  setAtomsDerivatives (vqz,0, dqz_dR[0] );
  setAtomsDerivatives (vqz,1, dqz_dR[1] );
  setAtomsDerivatives (vqz,2, dqz_dR[2] );
  setAtomsDerivatives (vqz,3, dqz_dR[3] );
  setAtomsDerivatives (vqz,4, dqz_dR[4] );
  setAtomsDerivatives (vqz,5, dqz_dR[5] );
  setBoxDerivativesNoPbc(vqz);


// PHASE
  double phi=std::atan2(-A,B);

// PHASE DERIVATIVES
  std::array<Vector,6> dphi_dR;
  for(unsigned j=0; j<6; j++) {
    dphi_dR[j]=1.0/(A*A+B*B) * (-B*dA_dR[j] + A*dB_dR[j]);
  }

  vphi->set(phi);
  setAtomsDerivatives (vphi,0, dphi_dR[0] );
  setAtomsDerivatives (vphi,1, dphi_dR[1] );
  setAtomsDerivatives (vphi,2, dphi_dR[2] );
  setAtomsDerivatives (vphi,3, dphi_dR[3] );
  setAtomsDerivatives (vphi,4, dphi_dR[4] );
  setAtomsDerivatives (vphi,5, dphi_dR[5] );
  setBoxDerivativesNoPbc(vphi);

//  AMPLITUDE
  double amplitude=std::sqrt((2*(A*A+B*B)+C*C)/6);

//  AMPLITUDE DERIVATIES
  std::array<Vector,6> damplitude_dR;
  for (unsigned j=0; j<6; j++) {
    damplitude_dR[j]=0.5*std::sqrt(2.0/6.0)/(std::sqrt(A*A+B*B+0.5*C*C)) * (2*A*dA_dR[j] + 2*B*dB_dR[j] + C*dC_dR[j]);
  }

  vamplitude->set(amplitude);
  setAtomsDerivatives (vamplitude,0, damplitude_dR[0] );
  setAtomsDerivatives (vamplitude,1, damplitude_dR[1] );
  setAtomsDerivatives (vamplitude,2, damplitude_dR[2] );
  setAtomsDerivatives (vamplitude,3, damplitude_dR[3] );
  setAtomsDerivatives (vamplitude,4, damplitude_dR[4] );
  setAtomsDerivatives (vamplitude,5, damplitude_dR[5] );
  setBoxDerivativesNoPbc(vamplitude);

//  THETA
  double theta=std::acos( C / std::sqrt(2.*(A*A+B*B) +C*C ) );

//  THETA DERIVATIVES
  std::array<Vector,6> dtheta_dR;
  for(unsigned j=0; j<6; j++) {
    dtheta_dR[j]=1.0/(3.0*std::sqrt(2)*amplitude*amplitude) * (C/(std::sqrt(A*A+B*B)) * (A*dA_dR[j] + B*dB_dR[j]) - std::sqrt(A*A+B*B)*dC_dR[j]);
  }
  vtheta->set(theta);
  setAtomsDerivatives (vtheta,0, dtheta_dR[0] );
  setAtomsDerivatives (vtheta,1, dtheta_dR[1] );
  setAtomsDerivatives (vtheta,2, dtheta_dR[2] );
  setAtomsDerivatives (vtheta,3, dtheta_dR[3] );
  setAtomsDerivatives (vtheta,4, dtheta_dR[4] );
  setAtomsDerivatives (vtheta,5, dtheta_dR[5] );
  setBoxDerivativesNoPbc(vtheta);
}


}
}



