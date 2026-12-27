/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2012-2026 The plumed team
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
#include "HistogramBead.h"
#include <cassert>
#include <vector>
#include "Tools.h"

#pragma GCC diagnostic error "-Wswitch"

/*
IMPORTANT NOTE FOR DEVELOPERS:

If you add a new type of function in this file please add documentation for your new switching function type in function/Between.cpp

*/
namespace PLMD {

//periodic constructor
HistogramBead::HistogramBead(KernelType kt,
                             double mlow,
                             double mhigh,const  double l,
                             const double h,
                             const double w):
  type(kt) {
  isPeriodic(mlow,mhigh);
  set(l,h,w);
}

HistogramBead::HistogramBead(const HistogramBead&)=default;
HistogramBead::HistogramBead(HistogramBead&&)=default;
HistogramBead& HistogramBead::operator=(const HistogramBead&)=default;
HistogramBead& HistogramBead::operator=(HistogramBead&&)=default;

std::string HistogramBead::description() const {
  std::ostringstream ostr;
  switch (type) {
  case KernelType::gaussian:
    ostr<<"between "<<lowb<<" and "
        <<highb<<" width of gaussian window equals "<<width;
    break;
  case KernelType::triangular:
    ostr<<"between "<<lowb<<" and "
        <<highb<<" width of triangular window equals "<<width;
    break;
  }
  return ostr.str();
}

void HistogramBead::set( const std::string& params, std::string& errormsg ) {
  std::vector<std::string> data=Tools::getWords(params);
  if(data.size()<1) {
    errormsg="No input has been specified";
    return;
  }

  std::string name=data[0];

  if(name=="GAUSSIAN") {
    type=KernelType::gaussian;
    cutoff=std::sqrt(2.0*dp2cutoff);
  } else if(name=="TRIANGULAR") {
    type=KernelType::triangular;
    cutoff=1.0;
  } else {
    plumed_merror("cannot understand kernel type " + name );
  }

  double smear;
  bool found_r=Tools::parse(data,"LOWER",lowb);
  if( !found_r ) {
    errormsg="Lower bound has not been specified use LOWER";
  }
  found_r=Tools::parse(data,"UPPER",highb);
  if( !found_r ) {
    errormsg="Upper bound has not been specified use UPPER";
  }
  if( lowb>=highb ) {
    errormsg="Lower bound is higher than upper bound";
  }

  smear=0.5;
  Tools::parse(data,"SMEAR",smear);
  width=smear*(highb-lowb);
}

HistogramBead::KernelType HistogramBead::getKernelType( const std::string& ktype ) {
  if(ktype=="gaussian") {
    return KernelType::gaussian;
  } else if(ktype=="triangular") {
    return KernelType::triangular;
  } else {
    plumed_merror("cannot understand kernel type " + ktype );
  }
}

double HistogramBead::lboundDerivative( const double x ) const {
  switch (type) {
  case KernelType::gaussian : {
    double lowB = difference( x, lowb ) / ( std::sqrt(2.0) * width );
    return exp( -lowB*lowB ) / ( std::sqrt(2*pi)*width );
  }
  break;
  case  KernelType::triangular : {
    assert(false);
    //TODO: something about this:
    // double lowB = fabs( difference( x, lowb ) / width );
    // if( lowB<1 ) {
    //   return ( 1 - (lowB) ) / 2*width;
    // } else {
    //   return 0;
    // }
  }
  }
  //warning::unreachable
  return 0.0;
}

double HistogramBead::uboundDerivative( const double x ) const {
  switch (type) {
  case KernelType::gaussian : {
    double upperB = difference( x, highb ) / ( std::sqrt(2.0) * width );
    return exp( -upperB*upperB ) / ( std::sqrt(2*pi)*width );
  }
  break;
  case KernelType::triangular : {
    assert(false);
    //TODO: something about this:
    // double upperB = fabs( difference( x, highb ) / width );
    // if( upperB<1 ) {
    //   return ( 1 - (upperB) ) / 2*width;
    // } else {
    //   return 0;
    // }
  }
  }
  //warning::unreachable
  return 0.0;
}

}
