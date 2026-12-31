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
#ifndef __PLUMED_gridtools_SumOfKernels_h
#define __PLUMED_gridtools_SumOfKernels_h

#include "function/FunctionSetup.h"
#include "tools/SwitchingFunction.h"
#include "tools/HistogramBead.h"
#include "tools/Matrix.h"
#include "tools/HostDevice.h"

namespace PLMD {
namespace gridtools {

class DiagonalKernelParams {
public:
  View<const double> at;
  View<const double> sigma;
  View<const double,1> height;
  PLUMED_HOST_DEVICE DiagonalKernelParams( const View<const double>& params, const std::size_t ndim ):
    at(params.data(),ndim),
    sigma(params.data()+ndim,ndim),
    height(params.data()+2*ndim) {
  }
  static bool bandwidthIsConstant( std::size_t ndim, const std::vector<Value*>& args );
  static bool bandwidthsAllSame( std::size_t ndim, const std::vector<Value*>& args );
  static bool setKernelAndCheckHeight( View<double>& params, std::size_t ndim, const std::vector<double>& args );
  PLUMED_HOST_DEVICE static std::size_t getNumberOfParameters( const std::size_t& nargs );
  static std::size_t getNumberOfShapeParameters( const std::size_t& nargs );
  static void getSigmaProjections( const View<const double>& shape, std::vector<double>& support );
/// P is the RegularKernel
  template <class P>
  PLUMED_HOST_DEVICE static double evaluateR2( const P& p, const DiagonalKernelParams& kp, View<const double> x, View<double> paramderivs );
};

template <class P>
PLUMED_HOST_DEVICE double DiagonalKernelParams::evaluateR2( const P& p, const DiagonalKernelParams& kp, View<const double> x, View<double> paramderivs ) {
  double r2 = 0;
  for(unsigned i=0; i<x.size(); ++i) {
    double tmp = P::difference( p, i, x[i], kp.at[i] );
    if( fabs(tmp)<epsilon ) {
      paramderivs[i]=0;
    } else {
      paramderivs[i] = tmp/(kp.sigma[i]*kp.sigma[i]);
    }
    r2 += tmp*paramderivs[i];
  }
  return r2;
}

inline
PLUMED_HOST_DEVICE std::size_t DiagonalKernelParams::getNumberOfParameters( const std::size_t& nargs ) {
  return 2*nargs + 1;
}

class NonDiagonalKernelParams {
public:
  View<const double> at;
  View2D<const double> metric;
  View<const double,1> height;
  PLUMED_HOST_DEVICE NonDiagonalKernelParams( const View<const double>& params, const std::size_t ndim ):
    at(params.data(),ndim),
    metric(params.data()+ndim,ndim,ndim),
    height(params.data()+ndim*(1+ndim)) {
  }
  static bool bandwidthIsConstant( std::size_t ndim, const std::vector<Value*>& args );
  static bool bandwidthsAllSame( std::size_t ndim, const std::vector<Value*>& args );
  static bool setKernelAndCheckHeight( View<double>& params, std::size_t ndim, const std::vector<double>& args );
  PLUMED_HOST_DEVICE static std::size_t getNumberOfParameters( const std::size_t& nargs );
  static std::size_t getNumberOfShapeParameters( const std::size_t& nargs );
  static void getSigmaProjections( const View<const double>& shape, std::vector<double>& support );
/// P is the RegularKernel
  template <class P>
  PLUMED_HOST_DEVICE static double evaluateR2( const P& p, const NonDiagonalKernelParams& kp, View<const double> x, View<double> paramderivs );
};

template <class P>
PLUMED_HOST_DEVICE double NonDiagonalKernelParams::evaluateR2( const P& p, const NonDiagonalKernelParams& kp, View<const double> x, View<double> paramderivs ) {
  double r2 = 0;
  double dp_j, dp_k;
  for(unsigned j=0; j<x.size(); ++j) {
    dp_j = P::difference( p, j, x[j], kp.at[j] );
    for(unsigned k=0; k<x.size(); ++k) {
      if( j==k ) {
        dp_k = dp_j;
      } else {
        dp_k = P::difference( p, k, x[k], kp.at[k] );
      }
      paramderivs[j] += kp.metric[j][k]*dp_k;
      r2 += dp_j*dp_k*kp.metric[j][k];
    }
  }
  return r2;
}

inline
PLUMED_HOST_DEVICE std::size_t NonDiagonalKernelParams::getNumberOfParameters( const std::size_t& nargs ) {
  return nargs + nargs*nargs + 1;
}

class DiscreteKernel {
public:
  static void registerKeywords( Keywords& keys ) {}
  static void read( DiscreteKernel& p, ActionWithArguments* action, const std::vector<Value*>& args ) {}
  static void setArgumentDomain( const unsigned& i, DiscreteKernel& params, const double& spacing, const bool isp, const std::string& min1, const std::string& max1 ) {}
  static void getSupport( DiscreteKernel& params, const View<const double>& shape, std::vector<double>& support ) {}
#pragma acc routine seq
  PLUMED_HOST_DEVICE static double calc( const DiscreteKernel& params, const DiagonalKernelParams& kp, View<const double> x, View<double> der, View<double> paramderivs );
  void update() {}
  void toACCDevice() const {
#pragma acc enter data copyin(this[0:1])
  }
  void removeFromACCDevice() const  {
#pragma acc exit data delete(this[0:1])
  }
};

inline
PLUMED_HOST_DEVICE double DiscreteKernel::calc( const DiscreteKernel& params, const DiagonalKernelParams& kp, View<const double> x, View<double> der, View<double> paramderivs ) {
  return kp.height[0];
}

class HistogramBeadKernel {
public:
  HistogramBead::KernelType kerneltype{HistogramBead::KernelType::gaussian};
  std::vector<std::size_t> periodic_v;
  std::size_t* periodic{nullptr};
  std::vector<double> domainmin_v;
  double* domainmin{nullptr};
  std::vector<double> domainmax_v;
  double* domainmax{nullptr};
  std::vector<double> gridspacing_v;
  double* gridspacing{nullptr};
  static void registerKeywords( Keywords& keys );
  static void read( HistogramBeadKernel& p, ActionWithArguments* action, const std::vector<Value*>& args );
  static void setArgumentDomain( const unsigned& i, HistogramBeadKernel& params, const double& spacing, const bool isp, const std::string& min1, const std::string& max1 );
  static void getSupport( HistogramBeadKernel& params, const View<const double>& shape, std::vector<double>& support );
#pragma acc routine seq
  PLUMED_HOST_DEVICE static double calc( const HistogramBeadKernel& params, const DiagonalKernelParams& kp, View<const double> x, View<double> der, View<double> paramderivs );
  void update() {
    periodic = periodic_v.data();
    domainmin = domainmin_v.data();
    domainmax = domainmax_v.data();
    gridspacing = gridspacing_v.data();
  }
/// The arrays that are copied to the GPU with the object (see tools/DeviceArrays.h)
  template <class V>
  void forEachArray( V&& visit ) const {
    visit( periodic, periodic_v.size() );
    visit( domainmin, domainmin_v.size() );
    visit( domainmax, domainmax_v.size() );
    visit( gridspacing, gridspacing_v.size() );
  }
  void toACCDevice() const {
#pragma acc enter data copyin(this[0:1],kerneltype,periodic[0:periodic_v.size()],domainmin[0:domainmin_v.size()],domainmax[0:domainmax_v.size()],gridspacing[0:gridspacing_v.size()])
  }
  void removeFromACCDevice() const  {
#pragma acc exit data delete(gridspacing[0:gridspacing_v.size()],domainmax[0:domainmax_v.size()],domainmin[0:domainmin_v.size()],periodic[0:periodic_v.size()],kerneltype,this[0:1])
  }
};

inline
PLUMED_HOST_DEVICE double HistogramBeadKernel::calc( const HistogramBeadKernel& params, const DiagonalKernelParams& kp, View<const double> x, View<double> der, View<double> paramderivs ) {
  // The derivatives with respect to the bandwidths are not set below: the derivative buffers
  // of the task managers are reused between tasks (and are not initialised on the GPU)
  for(unsigned i=0; i<paramderivs.size(); ++i) {
    paramderivs[i] = 0;
  }
  double val = kp.height[0];
  HistogramBead mybead( params.kerneltype, 0, 1, 0.5 );
  for(unsigned i=0; i<x.size(); ++i) {
    if( params.periodic[i] ) {
      mybead.isPeriodic( params.domainmin[i], params.domainmax[i] );
    } else {
      mybead.isNotPeriodic();
    }
    paramderivs[i] = mybead.calculateWithCutoff( kp.at[i], x[i], x[i]+params.gridspacing[i], kp.sigma[i], der[i] );
    val = val*paramderivs[i];
  }
  for(unsigned i=0; i<x.size(); ++i) {
    if( fabs(paramderivs[i])>epsilon ) {
      paramderivs[i] = der[i]*val / paramderivs[i];
      der[i] = 0.0;   // This derivative is set equal to zero because I am not sure what its proper value should be.
    }
  }
  paramderivs[2*kp.at.size()] = val / kp.height[0];
  return val;
}

/// SF is the type of the switching function: SwitchingFunction on the CPU, SwitchingFunctionAccelerable (no CUSTOM) on the GPU
template <class K, class SF=SwitchingFunction>
class RegularKernel {
public:
  bool canusevol{false};
  double cutoff{0.0};
  SF switchingFunction;
  std::vector<int> periodic_v;
  int* periodic{nullptr};
  std::vector<double> max_minus_min_v;
  double* max_minus_min{nullptr};
  std::vector<double> inv_max_minus_min_v;
  double* inv_max_minus_min{nullptr};
  static void registerKeywords( Keywords& keys );
  static void read( RegularKernel& p, ActionWithArguments* action, const std::vector<Value*>& args );
  static void setArgumentDomain( const unsigned& i, RegularKernel& params, const double& spacing, const bool isp, const std::string& min1, const std::string& max1 );
  PLUMED_HOST_DEVICE static double difference( const RegularKernel& params, unsigned i, const double& val1, const double& val2 );
  static void getSupport( const RegularKernel& params, const View<const double>& shape, std::vector<double>& support );
  PLUMED_HOST_DEVICE static double calc( const RegularKernel& params, const K& kp, View<const double> x, View<double> der, View<double> paramderivs );
  void update() {
    periodic = periodic_v.data();
    max_minus_min = max_minus_min_v.data();
    inv_max_minus_min = inv_max_minus_min_v.data();
  }
/// The arrays that are copied to the GPU with the object (see tools/DeviceArrays.h)
  template <class V>
  void forEachArray( V&& visit ) const {
    visit( periodic, periodic_v.size() );
    visit( max_minus_min, max_minus_min_v.size() );
    visit( inv_max_minus_min, inv_max_minus_min_v.size() );
  }
#ifdef _OPENACC
  void toACCDevice() const {
#pragma acc enter data copyin(this[0:1],periodic[0:periodic_v.size()],max_minus_min[0:max_minus_min_v.size()],inv_max_minus_min[0:inv_max_minus_min_v.size()])
    switchingFunction.toACCDevice();
  }
  void removeFromACCDevice() const  {
    switchingFunction.removeFromACCDevice();
#pragma acc exit data delete(inv_max_minus_min[0:inv_max_minus_min_v.size()],max_minus_min[0:max_minus_min_v.size()],periodic[0:periodic_v.size()],this[0:1])
  }
#endif //_OPENACC
};

template <class K, class SF>
void RegularKernel<K,SF>::registerKeywords( Keywords& keys ) {
  std::string strcut;
  Tools::convert( sqrt(2*dp2cutoff), strcut );
  keys.add("compulsory","KERNEL","GAUSSIAN D_MAX=" + strcut,"the kernel function you are using.");
}

template <class K, class SF>
void RegularKernel<K,SF>::read( RegularKernel& p, ActionWithArguments* action, const std::vector<Value*>& args ) {
  std::string kerneltype;
  action->parse("KERNEL",kerneltype);
  std::string errors;
  for(auto & c: kerneltype) {
    c = std::toupper(c);
  }
  p.canusevol = (kerneltype.find("GAUSSIAN")!=std::string::npos );
  p.switchingFunction.set( kerneltype + " R_0=1.0", errors );
  if( errors.length()!=0 ) {
    action->error("problem reading switching function description " + errors);
  }
  if( p.switchingFunction.get_dmax()<std::numeric_limits<double>::max() ) {
    p.cutoff = p.switchingFunction.get_dmax();
    action->log<<"  using switching function for kernel with r0="<<p.switchingFunction.description()<<" and cutoff "<<p.cutoff<<"\n";
  } else {
    p.cutoff = sqrt(2*dp2cutoff);
    action->warning("using a switching function without a D_MAX parameter for the kernel is not recommended. As discussed in the manual, "
                    "when D_MAX is unset the cutoff is set equal to sqrt(2*6.25). However, density from any given kernel "
                    "will be accumulated at points that are more than this D_MAX from the center of the kernel. The reason why "
                    "is explained on the manual pages for KDE in the section on selecting kernels.");
  }
  p.periodic_v.resize( args.size(), 0 );
  p.max_minus_min_v.resize( args.size() );
  p.inv_max_minus_min_v.resize( args.size() );
}

template <class K, class SF>
void RegularKernel<K,SF>::setArgumentDomain( const unsigned& i, RegularKernel& params, const double& spacing, const bool isp, const std::string& min1, const std::string& max1 ) {
  if( isp ) {
    double min, max;
    Tools::convert( min1, min );
    Tools::convert( max1, max );
    params.periodic_v[i] = 1;
    params.max_minus_min_v[i]=max-min;
    params.inv_max_minus_min_v[i]=1.0/params.max_minus_min_v[i];
  }
}

template <class K, class SF>
PLUMED_HOST_DEVICE double RegularKernel<K,SF>::difference( const RegularKernel& params, unsigned i, const double& val1, const double& val2 ) {
  if( params.periodic[i]==0 ) {
    return val1 - val2;
  }
  return params.max_minus_min[i]*Tools::pbc( params.inv_max_minus_min[i]*( val1 - val2 ) );
}

template <class K, class SF>
void RegularKernel<K,SF>::getSupport( const RegularKernel& params, const View<const double>& shape, std::vector<double>& support ) {
  K::getSigmaProjections( shape, support );
  for(unsigned i=0; i<support.size(); ++i) {
    support[i] = params.cutoff*support[i];
  }
}

template <class K, class SF>
PLUMED_HOST_DEVICE double RegularKernel<K,SF>::calc( const RegularKernel& params, const K& kp, View<const double> x, View<double> der, View<double> paramderivs ) {
  // Not all the parameter derivatives are set below (e.g. those with respect to the bandwidths)
  // and evaluateR2 for non-diagonal kernels accumulates into them, so they must start from zero:
  // the derivative buffers of the task managers are reused between tasks (and are not initialised on the GPU)
  for(unsigned i=0; i<paramderivs.size(); ++i) {
    paramderivs[i] = 0;
  }
  double r2 = K::evaluateR2( params, kp, x, paramderivs );
  double dval, val = kp.height[0]*params.switchingFunction.calculateSqr( r2, dval );
  dval *= kp.height[0];
  for(unsigned i=0; i<der.size(); ++i) {
    der[i] += dval*paramderivs[i];
    paramderivs[i] = -dval*paramderivs[i];
  }
  // The height is always the last parameter of the kernel (DiagonalKernelParams: 2*ndim, NonDiagonalKernelParams: ndim*(1+ndim))
  paramderivs[paramderivs.size()-1] = val / kp.height[0];
  return val;
}

class VonMissesKernelParams {
public:
  View<const double,3> at;
  View<const double,1> concentration;
  View<const double,1> height;
  PLUMED_HOST_DEVICE VonMissesKernelParams( const View<const double>& params, const std::size_t ndim ):
    at(params.data()),
    concentration(params.data()+3),
    height(params.data()+4) {
  }
  static bool bandwidthIsConstant( std::size_t ndim, const std::vector<Value*>& args );
  static bool bandwidthsAllSame( std::size_t ndim, const std::vector<Value*>& args );
  static bool setKernelAndCheckHeight( View<double>& params, std::size_t ndim, const std::vector<double>& argval );
  PLUMED_HOST_DEVICE static std::size_t getNumberOfParameters( const std::size_t& nargs );
  static std::size_t getNumberOfShapeParameters( const std::size_t& nargs );
};

inline
PLUMED_HOST_DEVICE std::size_t VonMissesKernelParams::getNumberOfParameters( const std::size_t& nargs ) {
  return 5;
}

class UniversalVonMisses {
public:
  static void registerKeywords( Keywords& keys ) {}
  static void read( UniversalVonMisses& p, ActionWithArguments* action, const std::vector<Value*>& args ) {}
  static void setArgumentDomain( const unsigned& i, UniversalVonMisses& params, const double& spacing, const bool isp, const std::string& min1, const std::string& max1 ) {}
#pragma acc routine seq
  PLUMED_HOST_DEVICE static double calc( const UniversalVonMisses& params, const VonMissesKernelParams& kp, View<const double> x, View<double> der, View<double> paramderivs );
  void update() {}
  void toACCDevice() const {}
  void removeFromACCDevice() const  {}
};

inline
PLUMED_HOST_DEVICE double UniversalVonMisses::calc( const UniversalVonMisses& params, const VonMissesKernelParams& kp, View<const double> x, View<double> der, View<double> paramderivs ) {
  // The derivatives with respect to the concentration (and to the height if it is zero) are not set below:
  // the derivative buffers of the task managers are reused between tasks (and are not initialised on the GPU)
  for(unsigned i=0; i<paramderivs.size(); ++i) {
    paramderivs[i] = 0;
  }
  double dot=x[0]*kp.at[0] + x[1]*kp.at[1] + x[2]*kp.at[2];
  double newval = kp.height[0]*exp( kp.concentration[0]*dot );
  der[0] += newval*kp.concentration[0]*kp.at[0];
  der[1] += newval*kp.concentration[0]*kp.at[1];
  der[2] += newval*kp.concentration[0]*kp.at[2];
  paramderivs[0] = newval*kp.concentration[0]*x[0];
  paramderivs[1] = newval*kp.concentration[0]*x[1];
  paramderivs[2] = newval*kp.concentration[0]*x[2];
  if( fabs(kp.height[0])>epsilon ) {
    paramderivs[4] = newval / kp.height[0];
  }
  return newval;
}

template <class K, class P>
class SumOfKernels {
public:
  P params{};
  std::vector<double> kernelParams_v;
  double* kernelParams{nullptr};
/// This is used to setup the input gridobject's bounds with the grid data from values
  static void registerKeywords( Keywords& keys );
  static void read( SumOfKernels<K,P>& func, ActionWithArguments* action, const std::vector<Value*>& args, function::FunctionOptions& options );
  PLUMED_HOST_DEVICE static void calc( View<const std::size_t> klist, const SumOfKernels<K,P>& func, View<const double> args, View<double> values, View<double> der, View<double> paramderivs );
  void update() {
    kernelParams=kernelParams_v.data();
  }
  void toACCDevice() const {
#pragma acc enter data copyin(this[0:1],kernelParams[0:kernelParams_v.size()])
    params.toACCDevice();
  }
  void removeFromACCDevice() const  {
    params.removeFromACCDevice();
#pragma acc exit data delete(kernelParams[0:kernelParams_v.size()],this[0:1])
  }
};

template <class K, class P>
void SumOfKernels<K,P>::registerKeywords( Keywords& keys ) {
  P::registerKeywords( keys );
}

template <class K, class P>
void SumOfKernels<K,P>::read( SumOfKernels<K,P>& func, ActionWithArguments* action, const std::vector<Value*>& args, function::FunctionOptions& options ) {
// Read the universal parameters for the kernel
  P::read( func.params, action, args );
}

template <class K, class P>
PLUMED_HOST_DEVICE void SumOfKernels<K,P>::calc( View<const std::size_t> klist, const SumOfKernels<K,P>& func, View<const double> args, View<double> values, View<double> der, View<double> paramderivs ) {
  values[0] = 0;
  for(unsigned i=0; i<der.size(); ++i) {
    der[i] = 0;
  }
  std::size_t ndim = args.size();
  std::size_t nparams = K::getNumberOfParameters( ndim );
  for(unsigned i=0; i<klist.size(); ++i) {
    values[0] += P::calc( func.params, K(View<const double>(func.kernelParams + nparams*klist[i],nparams),ndim), args, der, View<double>( paramderivs.data() + i*nparams, nparams ) );
  }
}

}
}
#endif
