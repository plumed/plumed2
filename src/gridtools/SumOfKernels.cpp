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
#include "SumOfKernels.h"

namespace PLMD {
namespace gridtools {

void HistogramBeadKernel::registerKeywords( Keywords& keys ) {
  keys.add("compulsory","KERNEL","GAUSSIAN","the kernel function you are using.");
}

void HistogramBeadKernel::read( HistogramBeadKernel& p, ActionWithArguments* action, const std::vector<Value*>& args ) {
  std::string mykerneltype;
  action->parse("KERNEL",mykerneltype);
  p.kerneltype=HistogramBead::getKernelType(mykerneltype);
  p.periodic_v.resize( args.size(), 0 );
  p.domainmin_v.resize( args.size(), 0 );
  p.domainmax_v.resize( args.size(), 0 );
  p.gridspacing_v.resize( args.size() );
}

void HistogramBeadKernel::setArgumentDomain( const unsigned& i, HistogramBeadKernel& params, const double& spacing, const bool isp, const std::string& min1, const std::string& max1 ) {
  params.gridspacing_v[i] = spacing;
  if( isp ) {
    params.periodic_v[i] = 1;
    Tools::convert( min1, params.domainmin_v[i] );
    Tools::convert( max1, params.domainmax_v[i] );
  }
}

void HistogramBeadKernel::getSupport( HistogramBeadKernel& params, const View<const double>& shape, std::vector<double>& support ) {
  HistogramBead mybead( params.kerneltype, 0, 1, 0.5 );
  for(unsigned i=0; i<support.size(); ++i) {
    if( params.periodic[i] ) {
      mybead.isPeriodic( params.domainmin[i], params.domainmax[i] );
    } else {
      mybead.isNotPeriodic();
    }
    mybead.set( 0, params.gridspacing[i], shape[i] );
    support[i] = mybead.getCutoff();
  }
}

bool DiagonalKernelParams::setKernelAndCheckHeight( View<double>& params, std::size_t ndim, const std::vector<double>& argval ) {
  View<double> loc( params.data(), ndim );
  if( argval.size()==ndim+1 ) {
    for(unsigned i=0; i<ndim; ++i) {
      loc[i] = argval[i];
    }
  } else {
    plumed_assert( argval.size()==2*ndim+1 );
    View<double> sig( params.data()+ndim, ndim );
    for(unsigned i=0; i<ndim; ++i) {
      loc[i] = argval[i];
      sig[i] = argval[ndim+i];
    }
  }
  View<double,1> h( params.data()+2*ndim );
  h[0] = argval[argval.size()-1];
  return fabs( argval[argval.size()-1]  )>epsilon;
}

bool DiagonalKernelParams::bandwidthIsConstant( std::size_t ndim, const std::vector<Value*>& args ) {
  for(unsigned i=ndim; i<args.size()-1; ++i) {
    if( !args[i]->isConstant() ) {
      return false;
    }
  }
  return true;
}

bool DiagonalKernelParams::bandwidthsAllSame( std::size_t ndim, const std::vector<Value*>& args ) {
  for(unsigned i=ndim; i<args.size()-1; ++i) {
    if( !args[i]->allElementsEqual() ) {
      return false;
    }
  }
  return true;
}

std::size_t DiagonalKernelParams::getNumberOfShapeParameters( const std::size_t& nargs ) {
  return nargs;
}

void DiagonalKernelParams::getSigmaProjections( const View<const double>& shape, std::vector<double>& support ) {
  for(unsigned i=0; i<support.size(); ++i) {
    support[i] = shape[i];
  }
}

bool NonDiagonalKernelParams::setKernelAndCheckHeight( View<double>& params, std::size_t ndim, const std::vector<double>& argval ) {
  // centers (ndim), covariance matrix (ndim*ndim) and height
  plumed_assert( argval.size()==ndim*(ndim+1)+1 );
  View<double> loc( params.data(), ndim );
  Matrix<double> sigma( ndim, ndim ), metric( ndim, ndim );
  for(unsigned i=0; i<ndim; ++i) {
    loc[i] = argval[i];
    for(unsigned j=0; j<ndim; ++j) {
      sigma[i][j] = argval[ndim + i*ndim + j];
    }
  }
  Invert( sigma, metric );
  View2D<double> met( params.data() + ndim, ndim, ndim );
  for(unsigned i=0; i<ndim; ++i) {
    for(unsigned j=0; j<ndim; ++j) {
      met[i][j] = metric[i][j];
    }
  }
  View<double,1> h( params.data() + ndim*(1+ndim) );
  h[0] = argval[argval.size()-1];
  return fabs( argval[argval.size()-1] )>epsilon;
}

bool NonDiagonalKernelParams::bandwidthIsConstant( std::size_t ndim, const std::vector<Value*>& args ) {
  return DiagonalKernelParams::bandwidthIsConstant( ndim, args );
}

bool NonDiagonalKernelParams::bandwidthsAllSame( std::size_t ndim, const std::vector<Value*>& args ) {
  return DiagonalKernelParams::bandwidthsAllSame( ndim, args );
}

std::size_t NonDiagonalKernelParams::getNumberOfShapeParameters( const std::size_t& nargs ) {
  return nargs*nargs;
}

void NonDiagonalKernelParams::getSigmaProjections( const View<const double>& shape, std::vector<double>& support ) {
  // shape holds the metric M, i.e. the inverse of the covariance matrix C. The kernel is cut
  // where (x-a)^T M (x-a) reaches the cutoff, and the smallest box containing that ellipsoid
  // has half-widths proportional to sqrt(C_ii) (the same as sigma_i for a diagonal kernel).
  std::size_t n = support.size();
  Matrix<double> metric(n,n), covar(n,n);
  for(unsigned i=0; i<n; ++i) {
    for(unsigned j=0; j<n; ++j) {
      metric[i][j] = shape[i*n + j];
    }
  }
  Invert( metric, covar );
  for(unsigned i=0; i<n; i++) {
    support[i] = sqrt( covar[i][i] );
  }
}

bool VonMissesKernelParams::bandwidthIsConstant( std::size_t ndim, const std::vector<Value*>& args ) {
  return args[3]->isConstant();
}

bool VonMissesKernelParams::bandwidthsAllSame( std::size_t ndim, const std::vector<Value*>& args ) {
  return args[3]->allElementsEqual();
}

bool VonMissesKernelParams::setKernelAndCheckHeight( View<double>& params, std::size_t ndim, const std::vector<double>& argval ) {
  plumed_dbg_assert( argval.size()==5 );
  View<double,3> loc( params.data() );
  loc[0] = argval[0];
  loc[1] = argval[1];
  loc[2] = argval[2];
  View<double,1> conc( params.data()+3 );
  conc[0] = argval[3];
  View<double,1> h( params.data()+4 );
  h[0] = argval[4];
  return true;
}

std::size_t VonMissesKernelParams::getNumberOfShapeParameters( const std::size_t& nargs ) {
  return 1;
}

}
}
