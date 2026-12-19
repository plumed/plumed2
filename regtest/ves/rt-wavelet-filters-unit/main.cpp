// Unit test of the filter coefficients of the Daubechies and Symlets wavelets (WaveletGrid).
// For every implemented order the scaling function phi and the wavelet psi are built with the
// cascade algorithm, and the properties that follow from correct filter coefficients are checked:
// partition of unity, reproduction of linear functions, orthonormality of the integer shifts of phi,
// zero integral of psi and orthogonality of psi to phi. A wrong digit in a coefficient table breaks them.
#include "plumed/ves/WaveletGrid.h"
#include "plumed/tools/Grid.h"
#include "plumed/tools/Exception.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <string>
#include <vector>

using namespace PLMD;
using namespace PLMD::ves;

static std::ofstream ofs;

static void check(bool ok,const std::string& what,double err) {
  ofs<<(ok?"OK   ":"FAIL ")<<what;
  if(!ok) {
    ofs<<" (error "<<err<<")";
  }
  ofs<<std::endl;
}

int main() {
  ofs.open("logfile");
  const unsigned B=256; // grid points per unit length
  for(const auto type : {WaveletGrid::Type::db,WaveletGrid::Type::sym}) {
    for(unsigned order=4; order<=20; order++) {
      const std::string name=WaveletGrid::typeToString(type,true)+std::to_string(order);
      const unsigned M=2*order-1; // support of phi is [0,M]
      auto phi=WaveletGrid::setupGrid(order,M*B,false,type);
      auto psi=WaveletGrid::setupGrid(order,M*B,true,type);
      if(phi->getNbin()[0]!=M*B+1) { // number of points of the non-periodic grid
        check(false,name+" grid size",phi->getNbin()[0]);
        continue;
      }
      auto f=[&](const std::unique_ptr<Grid>& g,unsigned j) {
        return j<=M*B ? g->getValue(j) : 0.0;
      };
      auto df=[&](const std::unique_ptr<Grid>& g,unsigned j) {
        std::vector<double> der(1,0.0);
        return j<=M*B ? g->getValueAndDerivatives(j,der), der[0] : 0.0;
      };
      // sum_k phi(x+k) = 1, sum_k phi'(x+k) = 0, sum_k (x+k) phi(x+k) = mu (does not depend on x)
      double err_unity=0.0, err_deriv=0.0, err_linear=0.0, mu0=0.0;
      for(unsigned j=0; j<B; j++) {
        double s=0.0, ds=0.0, s1=0.0;
        for(unsigned k=0; k<M; k++) {
          s+=f(phi,j+k*B);
          ds+=df(phi,j+k*B);
          s1+=(double(j)/B+k)*f(phi,j+k*B);
        }
        if(j==0) {
          mu0=s1;
        }
        err_unity=std::max(err_unity,std::abs(s-1.0));
        err_deriv=std::max(err_deriv,std::abs(ds));
        err_linear=std::max(err_linear,std::abs(s1-mu0));
      }
      check(err_unity<1e-10,name+": partition of unity",err_unity);
      check(err_deriv<1e-7,name+": derivative of the partition of unity",err_deriv);
      check(err_linear<1e-9,name+": linear functions reproduced",err_linear);
      // integrals by the rectangle rule on the grid (largest errors: 1.2e-8 for Sym4): int phi(x) phi(x+m) = delta_m0,
      // int psi = 0, int psi(x) phi(x+m) = 0
      double err_orth=0.0, err_psi=0.0, err_cross=0.0, ipsi=0.0;
      for(unsigned j=0; j<=M*B; j++) {
        ipsi+=f(psi,j)/B;
      }
      err_psi=std::abs(ipsi);
      for(unsigned m=0; m<M; m++) {
        double s=0.0, c=0.0;
        for(unsigned j=0; j<=M*B; j++) {
          s+=f(phi,j)*f(phi,j+m*B)/B;
          c+=f(psi,j)*f(phi,j+m*B)/B+f(phi,j)*f(psi,j+m*B)/B;
        }
        err_orth=std::max(err_orth,std::abs(s-(m==0?1.0:0.0)));
        err_cross=std::max(err_cross,std::abs(c));
      }
      check(err_orth<1e-7,name+": integer shifts of phi orthonormal",err_orth);
      check(err_psi<1e-7,name+": integral of psi is zero",err_psi);
      check(err_cross<1e-7,name+": psi orthogonal to the shifts of phi",err_cross);
    }
  }
  // orders without filter coefficients
  for(const unsigned order : {3u,21u}) {
    try {
      WaveletGrid::setupGrid(order,100,false,WaveletGrid::Type::db);
      check(false,"order "+std::to_string(order)+" gives an error",0.0);
    } catch(const Exception& e) {
      check(std::string(e.what()).find("not implemented")!=std::string::npos,"order "+std::to_string(order)+" is not implemented",0.0);
    }
  }
  return 0;
}
