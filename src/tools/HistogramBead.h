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
#ifndef __PLUMED_tools_HistogramBead_h
#define __PLUMED_tools_HistogramBead_h

#include <cmath>
#include <limits>
#include <string>
#include <vector>
#include "Exception.h"
#include "Tools.h"
#include "HostDevice.h"

namespace PLMD {

class Log;

/**
\ingroup TOOLBOX
A class for calculating whether or not values are within a given range using : \f$ \sum_i \int_a^b G( s_i, \sigma*(b-a) ) \f$
*/

class HistogramBead {
public:
  enum class KernelType {gaussian,triangular};
private:
  double lowb{0.0};
  double highb{0.0};
  double width{0.0};
  double cutoff{std::numeric_limits<double>::max()};

  KernelType type{KernelType::gaussian};
  enum class Periodicity {periodic,notperiodic};
  Periodicity periodicity{Periodicity::notperiodic};
  double min{0.0};
  double max{0.0};
  double max_minus_min{0.0};
  double inv_max_minus_min{0.0};

  static constexpr double dp2cutoff=6.25;

  PLUMED_HOST_DEVICE double difference(double d1, double d2 ) const ;
public:
  std::string description() const ;
  //Non periodic constructor
#pragma acc routine seq
  PLUMED_HOST_DEVICE explicit HistogramBead(KernelType, double l, double h, double w);
  //with period constructor
  HistogramBead(KernelType, double mlow, double mhigh, double l, double h, double w);
  HistogramBead(const HistogramBead&);
  HistogramBead(HistogramBead&&);
  HistogramBead& operator=(const HistogramBead&);
  HistogramBead& operator=(HistogramBead&&);

#pragma acc routine seq
  PLUMED_HOST_DEVICE void isNotPeriodic();
#pragma acc routine seq
  PLUMED_HOST_DEVICE void isPeriodic( double mlow, double mhigh );
  static KernelType getKernelType( const std::string& ktype );
  void set(const std::string& params, std::string& errormsg);
#pragma acc routine seq
  PLUMED_HOST_DEVICE void set(double l, double h, double w);
#pragma acc routine seq
  PLUMED_HOST_DEVICE double calculate(double x, double&df) const;
#pragma acc routine seq
  PLUMED_HOST_DEVICE double calculateWithCutoff( double x, double l, double u, double s, double& df ) const ;
#pragma acc routine seq
  double calculateWithCutoff( double x, double& df ) const;
  double lboundDerivative( double x ) const;
  double uboundDerivative( double x ) const;
  double getlowb() const ;
  double getbigb() const ;
  double getCutoff() const ;
  //openacc support functions
  void toACCDevice() const {
#pragma acc enter data copyin(this[0:1], lowb, highb, width, cutoff, type, \
                              periodicity, min, max, max_minus_min, \
                              inv_max_minus_min)
  }
  void removeFromACCDevice() const {
#pragma acc exit data delete(inv_max_minus_min, max_minus_min, max, min,\
                             periodicity, type, cutoff, width, highb, lowb,\
                             this[0:1])
  }
};

inline
PLUMED_HOST_DEVICE void HistogramBead::isNotPeriodic() {
  periodicity=Periodicity::notperiodic;
}

inline
PLUMED_HOST_DEVICE void HistogramBead::isPeriodic( const double mlow, const double mhigh ) {
  periodicity=Periodicity::periodic;
  min=mlow;
  max=mhigh;
  max_minus_min=max-min;
  inv_max_minus_min=1.0/max_minus_min;
}

inline
double HistogramBead::getlowb() const {
  return lowb;
}

inline
double HistogramBead::getbigb() const {
  return highb;
}

inline
double HistogramBead::getCutoff() const {
  return cutoff*width;
}

inline
PLUMED_HOST_DEVICE
HistogramBead::HistogramBead(KernelType kt,const  double l,
                             const double h,
                             const double w):
  type(kt),
  periodicity(Periodicity::notperiodic) {
  set(l,h,w);
}

inline
PLUMED_HOST_DEVICE void HistogramBead::set(const  double l, const double h, const double w) {
  lowb=l;
  highb=h;
  width=w;
  switch (type) {
  case KernelType::gaussian : {
    cutoff=std::sqrt(2.0*dp2cutoff);
  }
  break;
  case KernelType::triangular : {
    cutoff=1.0;
  }
  }
}

inline
PLUMED_HOST_DEVICE double HistogramBead::calculate(const double x, double& df ) const {
  double res=0.0;
  switch (type) {
  case KernelType::gaussian : {
    const double lowB = difference( x, lowb ) / ( std::sqrt(2.0) * width );
    const double upperB = difference( x, highb ) / ( std::sqrt(2.0) * width );
    df = ( exp( -lowB*lowB ) - exp( -upperB*upperB ) ) / ( std::sqrt(PLMD::twopi)*width );
    res = 0.5*( erf( upperB ) - erf( lowB ) );
  }
  break;
  case KernelType::triangular : {
    const double lowB = ( difference( x, lowb ) / width );
    const double upperB = ( difference( x, highb ) / width );
    df=0.0;
    if( std::fabs(lowB)<1. ) {
      df = (1 - std::fabs(lowB)) / width;
    }
    if( std::fabs(upperB)<1. ) {
      df -= (1 - std::fabs(upperB)) / width;
    }
    if (upperB<=-1. || lowB >=1.) {
      break;
    }
    const double ia = (lowB>-1.0) ? lowB : -1.0;
    const double ib = (upperB<1.0) ? upperB : 1.0;
    res = (ib*(2.-std::fabs(ib))-ia*(2.-std::fabs(ia)))*0.5;
  }
  }
  return res;
}

inline
double HistogramBead::calculateWithCutoff( double x, double& df ) const {
  return calculateWithCutoff( x, lowb, highb, width, df );
}

inline
PLUMED_HOST_DEVICE
double HistogramBead::calculateWithCutoff(double x,
    double l,
    double u,
    double s,
    double& df ) const {
  double lowB = difference( x, l ) / s;
  double upperB = difference( x, u ) / s;
  if( upperB<=-cutoff || lowB>=cutoff ) {
    df=0.0;
    return 0.0;
  }
  double f=0.0;
  switch (type) {
  case KernelType::gaussian : {
    lowB /= std::sqrt(2.0);
    upperB /= std::sqrt(2.0);
    df = ( exp( -lowB*lowB ) - exp( -upperB*upperB ) ) / ( std::sqrt(2*pi)*s );
    f = 0.5*( erf( upperB ) - erf( lowB ) );
  }
  break;
  case KernelType::triangular : {
    df=0;
    if( std::fabs(lowB)<1. ) {
      df = (1.0 - std::fabs(lowB)) / s;
    }
    if( std::fabs(upperB)<1. ) {
      df -= (1.0 - std::fabs(upperB)) / s;
    }
    if (upperB<=-1. || lowB >=1.) {
      f=0.0;
    } else {
      double ia, ib;
      if( lowB>-1.0 ) {
        ia=lowB;
      } else {
        ia=-1.0;
      }
      if( upperB<1.0 ) {
        ib=upperB;
      } else {
        ib=1.0;
      }
      f = (ib*(2.-std::fabs(ib))-ia*(2.-std::fabs(ia)))*0.5;
    }
  }
  }
  return f;
}

inline
PLUMED_HOST_DEVICE double HistogramBead::difference( double d1, const double d2 ) const {
  switch (periodicity) {
  case Periodicity::notperiodic :
    break;
  case Periodicity::periodic: {
    // Make sure the point is in the target range
    d1*=inv_max_minus_min;
    d1=Tools::pbc(d1);
    d1*=max_minus_min;
  }
  }
  return d2-d1;
}

}

#endif
