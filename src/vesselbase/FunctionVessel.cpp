/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2013-2026 The plumed team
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
#include "FunctionVessel.h"
#include "tools/LogWeights.h"
#include "core/ActionWithValue.h"

namespace PLMD {
namespace vesselbase {

void FunctionVessel::registerKeywords( Keywords& keys ) {
  ValueVessel::registerKeywords( keys );
}

FunctionVessel::FunctionVessel( const VesselOptions& da ):
  ValueVessel(da),
  norm(false),
  usetol(false) {
  diffweight=getAction()->weightHasDerivatives;
}

void FunctionVessel::resize() {
  if(logReduction && usetol) {
    logTolerance=getTolerance()>0.0 ? std::log(getTolerance()) : logZeroWeight();
  }
  if( getAction()->derivativesAreRequired() ) {
    unsigned nderivatives=getAction()->getNumberOfDerivatives();
    getFinalValue()->resizeDerivatives( nderivatives );
    resizeBuffer( (1+nderivatives)*2 );
    diffweight=getAction()->weightHasDerivatives;
  } else {
    resizeBuffer(2);
    diffweight=false;  // Don't need to worry about differentiable weights if no derivatives
  }
}

void FunctionVessel::getLogSumBuffers(std::vector<LogSumBuffer>& buffers) const {
  if(logReduction) {
    buffers.push_back({bufstart,bufstart+getSizeOfBuffer()-1});
  }
}

void FunctionVessel::calculate( const unsigned& current, MultiValue& myvals, std::vector<double>& buffer, std::vector<unsigned>& der_list ) const {
  const double weight=myvals.get(0);
  plumed_dbg_assert(weight>=getTolerance());

  double dval, f=calcTransform(myvals.get(mycomp),dval);
  if(logReduction) {
    if(weight==0.0) {
      return;
    }
    constexpr double limit=100.0;
    const unsigned scale=bufstart+getSizeOfBuffer()-1;
    double shift=buffer[scale];
    // Ordinary exponents can share the unshifted scale. Changing the scale
    // sparsely avoids repeatedly sweeping through the derivative buffer.
    // Give large positive exponents more room when the exponent derivative
    // leaves headroom for accumulating forces too.
    const bool ordinary=f>=-limit && (f<=limit || (f<=300.0 && std::abs(dval)<=1e100));
    if(shift!=0.0 || !ordinary) {
      if(f==logZeroWeight()) {
        return;
      }
      if(shift==logZeroWeight()) {
        shift=ordinary ? 0.0 : f;
        buffer[scale]=shift;
      } else if(f-shift>limit) {
        const double factor=logWeightRescaleFactor(shift,f);
        for(unsigned i=bufstart; i<scale; ++i) {
          buffer[i]*=factor;
        }
        buffer[scale]=shift=f;
      }
      f=f==shift ? 0.0 : f-shift;
      // A nonzero shift comes from an actual contribution. Zero is also
      // used as the neutral scale and is not a bound for neglecting terms.
      if(usetol && !diffweight && weight<=1.0 && shift!=0.0 && f<logTolerance) {
        return;
      }
    }
    const double factor=std::exp(f);
    buffer[bufstart]+=weight*factor;
    if(diffweight) {
      myvals.chainRule(0,0,1,0,factor,bufstart,buffer);
    }
    if(getAction()->derivativesAreRequired() && factor!=0.0 && std::abs(dval)>0.0) {
      myvals.chainRule(mycomp,0,1,0,weight*dval*factor,bufstart,buffer);
    }
    return;
  }

  if( norm ) {
    if( usetol && weight<getTolerance() ) {
      return;
    }
    const unsigned nderivatives=getFinalValue()->getNumberOfDerivatives();
    buffer[bufstart+1+nderivatives] += weight;
    if( getAction()->derivativesAreRequired() && diffweight ) {
      myvals.chainRule( 0, 1, 1, 0, 1.0, bufstart, buffer );
    }
  }

  double contr=weight*f;
  if( usetol && contr<getTolerance() ) {
    return;
  }
  buffer[bufstart] += contr;

  if( diffweight ) {
    myvals.chainRule( 0, 0, 1, 0, f, bufstart, buffer );
  }
  if( getAction()->derivativesAreRequired() && std::fabs(dval)>0.0 ) {
    myvals.chainRule( mycomp, 0, 1, 0, weight*dval, bufstart, buffer );
  }

  return;
}

double FunctionVessel::calcTransform( const double&, double& ) const {
  plumed_error();
}

void FunctionVessel::finish( const std::vector<double>& buffer ) {
  unsigned nderivatives=getFinalValue()->getNumberOfDerivatives();
  if(logReduction) {
    const double sum=buffer[bufstart];
    const double shift=buffer[bufstart+getSizeOfBuffer()-1];
    double derivative;
    getFinalValue()->set(finalTransform(shift+std::log(sum),derivative));
    if(sum>0.0) {
      for(unsigned i=0; i<nderivatives; ++i) {
        getFinalValue()->addDerivative(i,derivative*(buffer[bufstart+1+i]/sum));
      }
    }
  } else if( norm && diffweight ) {
    double dv, val=finalTransform( buffer[bufstart], dv), weight=buffer[bufstart+1+nderivatives];
    getFinalValue()->set( val / weight );
    for(unsigned i=0; i<nderivatives; ++i) {
      getFinalValue()->addDerivative( i, buffer[bufstart+1+i]/weight - val*buffer[bufstart+1+nderivatives+1+i]/(weight*weight) );
    }
  } else if( norm ) {
    double dv, val=finalTransform( buffer[bufstart], dv), weight=buffer[bufstart+1+nderivatives];
    getFinalValue()->set( val / weight );
    for(unsigned i=0; i<nderivatives; ++i) {
      getFinalValue()->addDerivative( i, buffer[bufstart+1+i]/weight );
    }
  } else {
    double dv, val=finalTransform( buffer[bufstart], dv);
    getFinalValue()->set( val );
    for(unsigned i=0; i<nderivatives; ++i) {
      getFinalValue()->addDerivative( i, dv*buffer[bufstart+1+i] );
    }
  }
}

double FunctionVessel::finalTransform( const double& val, double& dv ) {
  dv=1.0;
  return val;
}

}
}

