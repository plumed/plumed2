/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2026 The plumed team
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
#include "GridLattice.h"
#include "Checkpoint.h"
#include "Tools.h"
#include <cmath>
#include <limits>

namespace PLMD {

constexpr std::size_t GridLattice::maxdim;

template<unsigned dimension_>
class GridLatticeAccelerator final:
  public GridLattice::AcceleratorBase {

  template<typename T>
  std::size_t neighbors(const GridLattice& grid,const long long* center,const unsigned* nneigh,T* neighbors) const {
    std::array<unsigned,dimension_> small_bin;
    std::array<unsigned,dimension_> small_indices;
    std::array<unsigned,dimension_> tmp_indices;

    unsigned small_nbin=1;
    for(unsigned j=0; j<dimension_; ++j) {
      small_bin[j]=(2*nneigh[j]+1);
      // along a periodic direction a neighborhood larger than the grid would visit
      // some points more than once: visit each point of the grid exactly once instead
      if(grid.pbc_[j] && small_bin[j]>grid.nbin_[j]) {
        small_bin[j]=grid.nbin_[j];
      }
      small_nbin*=small_bin[j];
      small_indices[j]=0;
    }

    std::size_t n=0;
    for(unsigned index=0; index<small_nbin; ++index) {
      unsigned ll=0;
      for(unsigned i=0; i<dimension_; ++i) {
        long long i0=static_cast<long long>(small_indices[i])-static_cast<long long>(nneigh[i])+center[i];
        const long long nb=grid.nbin_[i];
        if(grid.pbc_[i]) {
          i0=((i0%nb)+nb)%nb;
        } else if(i0<0 || i0>=nb) {
          break;
        }
        tmp_indices[ll]=static_cast<unsigned>(i0);
        ll++;
      }
      if(ll==dimension_) {
        neighbors[n++]=static_cast<T>(grid.flatten(tmp_indices.data()));
      }

      small_indices[0]++;
      for(unsigned j=0; j<dimension_-1; j++)
        if(small_indices[j]==small_bin[j]) {
          small_indices[j]=0;
          small_indices[j+1]++;
        }
    }
    return n;
  }

public:

  unsigned getDimension() const override {
    return dimension_;
  }

  std::size_t getNeighbors(const GridLattice& grid,const long long* center,const unsigned* nneigh,GridLattice::index_t* out) const override {
    return neighbors(grid,center,nneigh,out);
  }

  std::size_t getNeighbors(const GridLattice& grid,const long long* center,const unsigned* nneigh,unsigned* out) const override {
    return neighbors(grid,center,nneigh,out);
  }

  // we are flattening arrays using a column-major order
  GridLattice::index_t getIndex(const GridLattice& grid,const unsigned* indices,std::size_t indices_size) const override {
    for(unsigned int i=0; i<dimension_; i++)
      if(indices[i]>=grid.nbin_[i]) {
        plumed_error() << "Looking for a value outside the grid along the " << i << " dimension"
                       << (i<grid.argnames.size() ? " (arg name: "+grid.argnames[i]+")" : std::string());
      }
    auto index=indices[dimension_-1];
    for(unsigned int i=dimension_-1; i>0; --i) {
      index=index*grid.nbin_[i-1]+indices[i-1];
    }
    return index;
  }

  // The points are computed as min+i*dx with two roundings, also when the compiler
  // would contract the expression into a fused multiply-add (clang does by default on arm64,
  // gcc on any architecture with FMA). With a single rounding the last point of a grid
  // from -4 to 4 with 300 bins is 4.000000000000001, i.e. outside the grid boundary.
#if defined(__GNUC__) && !defined(__clang__)
  __attribute__((optimize("fp-contract=off")))
#endif
  void getPoint(const GridLattice& grid,const unsigned* indices,std::size_t indices_size,double* point,std::size_t point_size) const override {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
    for(unsigned int i=0; i<dimension_; ++i) {
      point[i]=grid.min_[i]+(double)(indices[i])*grid.dx_[i];
    }
  }

  void getIndices(const GridLattice& grid,const double* x,unsigned* rindex_data,std::size_t rindex_size) const override {
    plumed_dbg_assert(rindex_size==dimension_);
    for(unsigned int i=0; i<dimension_; ++i) {
      double f=std::floor((x[i]-grid.min_[i])/grid.dx_[i]);
      // converting a negative (or too large) double to unsigned is undefined behavior:
      // on x86 it gave a huge index (and getIndex raised an error), on arm64 it gives 0
      // (i.e. the value of the first bin). Map it explicitly to an invalid index.
      rindex_data[i] = (f>=0.0 && f<double(std::numeric_limits<unsigned>::max())) ?
                       static_cast<unsigned>(f) : std::numeric_limits<unsigned>::max();
      if(rindex_data[i]>=grid.nbin_[i] && grid.pbc_[i] && std::isfinite(f)) {
        // periodic direction: back into the grid
        const double n=grid.nbin_[i];
        f-=n*std::floor(f/n);
        rindex_data[i]=(f>=0.0 && f<n) ? static_cast<unsigned>(f) : 0;
      }
    }
  }

  // we are flattening arrays using a column-major order
  void getIndices(const GridLattice& grid,GridLattice::index_t index,unsigned* indices,std::size_t indices_size) const override {
    plumed_assert(indices_size==dimension_)<<indices_size;
    for(unsigned int i=0; i<dimension_-1; ++i) {
      indices[i]=index%grid.nbin_[i];
      index/=grid.nbin_[i];
    }
    indices[dimension_-1]=index;
  }

};

std::unique_ptr<GridLattice::AcceleratorBase> GridLattice::AcceleratorBase::create(unsigned dim) {
// I do this by enumeration.
// Maybe can be simplified using the preprocessor, but I am not sure it's worth it
  switch(dim) {
  case 1:
    return std::make_unique<GridLatticeAccelerator<1>>();
  case 2:
    return std::make_unique<GridLatticeAccelerator<2>>();
  case 3:
    return std::make_unique<GridLatticeAccelerator<3>>();
  case 4:
    return std::make_unique<GridLatticeAccelerator<4>>();
  case 5:
    return std::make_unique<GridLatticeAccelerator<5>>();
  case 6:
    return std::make_unique<GridLatticeAccelerator<6>>();
  case 7:
    return std::make_unique<GridLatticeAccelerator<7>>();
  case 8:
    return std::make_unique<GridLatticeAccelerator<8>>();
  case 9:
    return std::make_unique<GridLatticeAccelerator<9>>();
  case 10:
    return std::make_unique<GridLatticeAccelerator<10>>();
  case 11:
    return std::make_unique<GridLatticeAccelerator<11>>();
  case 12:
    return std::make_unique<GridLatticeAccelerator<12>>();
  case 13:
    return std::make_unique<GridLatticeAccelerator<13>>();
  case 14:
    return std::make_unique<GridLatticeAccelerator<14>>();
  case 15:
    return std::make_unique<GridLatticeAccelerator<15>>();
  case 16:
    return std::make_unique<GridLatticeAccelerator<16>>();
  default:
    // no need to go beyond this
    plumed_error() << "grids can have from 1 to " << maxdim << " dimensions";
  }
}

GridLattice::GridLattice(const std::vector<bool> & pbc):
  accelerator(pbc.size()),
  str_min_(pbc.size()),
  str_max_(pbc.size()),
  min_(pbc.size(),0.0),
  max_(pbc.size(),0.0),
  dx_(pbc.size(),0.0),
  nbin_(pbc.size(),0),
  pbc_(pbc),
  dimension_(pbc.size()),
  lattice_start_(pbc.size(),0.0),
  lattice_origin_(pbc.size(),0) {
}

void GridLattice::setNumberOfPoints() {
  double size=1.0;
  index_t n=1;
  for(unsigned i=0; i<dimension_; ++i) {
    size*=nbin_[i];
    n*=nbin_[i];
  }
  plumed_massert(size<static_cast<double>(std::numeric_limits<index_t>::max()),"too many grid points");
  maxsize_=n;
}

void GridLattice::set(const std::vector<double> & gmin, const std::vector<double> & gmax, const std::vector<double> & spacing,
                      const std::vector<unsigned> & nbins, const std::vector<std::string> & smin, const std::vector<std::string> & smax) {
  plumed_assert(gmin.size()==dimension_ && gmax.size()==dimension_ && spacing.size()==dimension_ && nbins.size()==dimension_
                && smin.size()==dimension_ && smax.size()==dimension_);
  str_min_=smin;
  str_max_=smax;
  min_=gmin;
  max_=gmax;
  dx_=spacing;
  nbin_=nbins;
  for(unsigned i=0; i<dimension_; ++i) {
    plumed_massert(nbin_[i]>0,"number of grid points must be greater than zero");
    if( !pbc_[i] ) {
      max_[i] += dx_[i];
      nbin_[i] += 1;
    }
  }
  setNumberOfPoints();
  lattice_start_=min_;
  lattice_origin_.assign(dimension_,0);
}

void GridLattice::setFromBounds(const std::vector<std::string> & smin, const std::vector<std::string> & smax, const std::vector<unsigned> & nbins) {
  plumed_assert(smin.size()==dimension_ && smax.size()==dimension_ && nbins.size()==dimension_);
  std::vector<double> gmin(dimension_), gmax(dimension_), spacing(dimension_);
  for(unsigned i=0; i<dimension_; ++i) {
    Tools::convert(smin[i],gmin[i]);
    Tools::convert(smax[i],gmax[i]);
    plumed_massert(gmax[i]>gmin[i],"maximum in grid must be larger than minimum");
    plumed_massert(nbins[i]>0,"number of grid points must be greater than zero");
    spacing[i]=(gmax[i]-gmin[i])/static_cast<double>( nbins[i] );
  }
  set(gmin,gmax,spacing,nbins,smin,smax);
}

void GridLattice::setUnbounded(const std::vector<std::string> & smin, const std::vector<std::string> & smax, const std::vector<unsigned> & nbins) {
  plumed_assert(smin.size()==dimension_ && smax.size()==dimension_ && (nbins.empty() || nbins.size()==dimension_));
  str_min_=smin;
  str_max_=smax;
  min_.assign(dimension_,0.0);
  max_.assign(dimension_,0.0);
  dx_.assign(dimension_,0.0);
  nbin_.assign(dimension_,0);
  for(unsigned i=0; i<dimension_; ++i) {
    if(!nbins.empty()) {
      nbin_[i]=nbins[i];
    }
    if( !pbc_[i] ) {
      nbin_[i] += 1;
    }
  }
  setNumberOfPoints();
  lattice_start_=min_;
  lattice_origin_.assign(dimension_,0);
}

void GridLattice::setArgNames(const std::vector<std::string> & names) {
  plumed_assert(names.size()==dimension_);
  argnames=names;
}

void GridLattice::extend(const std::vector<long long> & lower, const std::vector<long long> & upper) {
  plumed_assert(lower.size()==dimension_ && upper.size()==dimension_);
  std::vector<unsigned> newnbin(nbin_);
  double newsize=1.0;
  for(unsigned i=0; i<dimension_; ++i) {
    if(lower[i]!=0 || upper[i]!=0) {
      plumed_massert(!pbc_[i],"periodic directions of a grid cannot be resized");
      const long long n=static_cast<long long>(nbin_[i])+lower[i]+upper[i];
      plumed_massert(n>=2 && n<=static_cast<long long>(std::numeric_limits<unsigned>::max()),"invalid number of grid points after resizing");
      newnbin[i]=static_cast<unsigned>(n);
    }
    newsize*=newnbin[i];
  }
  plumed_massert(newsize<static_cast<double>(std::numeric_limits<index_t>::max()),"too many grid points after resizing");
  for(unsigned i=0; i<dimension_; ++i) {
    if(lower[i]!=0 || upper[i]!=0) {
      min_[i]-=static_cast<double>(lower[i])*dx_[i];
      max_[i]+=static_cast<double>(upper[i])*dx_[i];
      nbin_[i]=newnbin[i];
      lattice_origin_[i]-=lower[i];
      // as in the input of a non-periodic grid, the maximum is the last point
      str_min_[i]=Tools::boundString(min_[i]);
      str_max_[i]=Tools::boundString(max_[i]-dx_[i]);
    }
  }
  setNumberOfPoints();
}

bool GridLattice::onSameLattice(const GridLattice & other) const {
  if( dimension_!=other.dimension_ || dimension_==0 ) {
    return false;
  }
  for(unsigned i=0; i<dimension_; ++i) {
    // (bitwise: grids on the same lattice have been copied from one another)
    if( pbc_[i]!=other.pbc_[i] || dx_[i]!=other.dx_[i] || lattice_start_[i]!=other.lattice_start_[i] ) {
      return false;
    }
    if( pbc_[i] && nbin_[i]!=other.nbin_[i] ) {
      return false;
    }
  }
  return true;
}

std::vector<long long> GridLattice::getShiftFrom(const GridLattice & other) const {
  plumed_assert( onSameLattice( other ) );
  std::vector<long long> shift( dimension_ );
  for(unsigned i=0; i<dimension_; ++i) {
    shift[i]=other.lattice_origin_[i]-lattice_origin_[i];
  }
  return shift;
}

void GridLattice::writeLatticeCheckpoint(CheckpointWriter & w, const std::string & prefix) const {
  w.write( prefix+"nbin", nbin_ );
  w.write( prefix+"min", min_ );
  w.write( prefix+"max", max_ );
  w.write( prefix+"dx", dx_ );
  w.write( prefix+"lattice_start", lattice_start_ );
  w.write( prefix+"lattice_origin", lattice_origin_ );
  for(unsigned i=0; i<dimension_; ++i) {
    w.write( prefix+"strmin"+std::to_string(i), str_min_[i] );
    w.write( prefix+"strmax"+std::to_string(i), str_max_[i] );
  }
}

void GridLattice::readLatticeCheckpoint(const CheckpointReader & r, const std::string & prefix) {
  r.read( prefix+"nbin", nbin_ );
  r.read( prefix+"min", min_ );
  r.read( prefix+"max", max_ );
  r.read( prefix+"dx", dx_ );
  r.read( prefix+"lattice_start", lattice_start_ );
  r.read( prefix+"lattice_origin", lattice_origin_ );
  plumed_massert( nbin_.size()==dimension_ && min_.size()==dimension_ && max_.size()==dimension_ && dx_.size()==dimension_
                  && lattice_start_.size()==dimension_ && lattice_origin_.size()==dimension_,
                  "checkpoint: the grid was stored with a different number of dimensions" );
  str_min_.resize( dimension_ );
  str_max_.resize( dimension_ );
  for(unsigned i=0; i<dimension_; ++i) {
    r.read( prefix+"strmin"+std::to_string(i), str_min_[i] );
    r.read( prefix+"strmax"+std::to_string(i), str_max_[i] );
  }
  setNumberOfPoints();
}

std::vector<std::string> GridLattice::getMin() const {
  return str_min_;
}

std::vector<std::string> GridLattice::getMax() const {
  return str_max_;
}

std::vector<double> GridLattice::getDx() const {
  return dx_;
}

double GridLattice::getDx(index_t j) const {
  return dx_[j];
}

double GridLattice::getBinVolume() const {
  double vol=1.;
  for(unsigned i=0; i<dx_.size(); ++i) {
    vol*=dx_[i];
  }
  return vol;
}

std::vector<bool> GridLattice::getIsPeriodic() const {
  return pbc_;
}

std::vector<unsigned> GridLattice::getNbin() const {
  return nbin_;
}

std::vector<std::string> GridLattice::getArgNames() const {
  return argnames;
}

unsigned GridLattice::getDimension() const {
  return dimension_;
}

bool GridLattice::isInside(const std::vector<double> & x) const {
  plumed_dbg_assert(x.size()==dimension_);
  return isInside(x.data());
}

bool GridLattice::isInside(const double* x) const {
  for(unsigned i=0; i<dimension_; ++i) {
    if(!pbc_[i]) {
      // same arithmetic as getIndices (false also for a NaN)
      const double k=std::floor((x[i]-min_[i])/dx_[i]);
      if(!(k>=0.0 && k<static_cast<double>(nbin_[i]))) {
        return false;
      }
    }
  }
  return true;
}

bool GridLattice::inRange(const double* x) const {
  for(unsigned i=0; i<dimension_; ++i) {
    if( !pbc_[i] && (x[i]<min_[i] || x[i]>(max_[i]-dx_[i])) ) {
      return false;
    }
  }
  return true;
}

void GridLattice::getSignedIndices(const double* x, long long* center) const {
  for(unsigned i=0; i<dimension_; ++i) {
    const double f=std::floor((x[i]-min_[i])/dx_[i]);
    if(!(std::fabs(f)<1e18)) {
      plumed_error() << "cannot find the points of the grid around a point that is not finite or too far from the grid"
                     << (i<argnames.size() ? " (arg name: "+argnames[i]+")" : std::string());
    }
    center[i]=static_cast<long long>(f);
  }
}

std::size_t GridLattice::getMaxNeighbors(const unsigned* neigh) const {
  std::size_t n=1;
  for(unsigned i=0; i<dimension_; ++i) {
    unsigned nb=2*neigh[i]+1;
    if(pbc_[i] && nb>nbin_[i]) {
      nb=nbin_[i];
    }
    n*=nb;
  }
  return n;
}

std::vector<GridLattice::index_t> GridLattice::getNeighbors(const std::vector<unsigned> &indices,const std::vector<unsigned> &nneigh) const {
  plumed_dbg_assert(indices.size()==dimension_ && nneigh.size()==dimension_);
  std::array<long long,maxdim> center;
  for(unsigned i=0; i<dimension_; ++i) {
    center[i]=indices[i];
  }
  std::vector<index_t> neighbors(getMaxNeighbors(nneigh.data()));
  neighbors.resize(getNeighbors(center.data(),nneigh.data(),neighbors.data()));
  return neighbors;
}

std::vector<GridLattice::index_t> GridLattice::getNeighbors(const std::vector<double> & x,const std::vector<unsigned> & nneigh) const {
  plumed_dbg_assert(x.size()==dimension_ && nneigh.size()==dimension_);
  std::array<long long,maxdim> center;
  getSignedIndices(x.data(),center.data());
  std::vector<index_t> neighbors(getMaxNeighbors(nneigh.data()));
  neighbors.resize(getNeighbors(center.data(),nneigh.data(),neighbors.data()));
  return neighbors;
}

std::vector<GridLattice::index_t> GridLattice::getNeighbors(index_t index,const std::vector<unsigned> & nneigh) const {
  plumed_dbg_assert(index<maxsize_ && nneigh.size()==dimension_);
  std::array<unsigned,maxdim> indices;
  getIndices(index,indices.data(),dimension_);
  std::array<long long,maxdim> center;
  for(unsigned i=0; i<dimension_; ++i) {
    center[i]=indices[i];
  }
  std::vector<index_t> neighbors(getMaxNeighbors(nneigh.data()));
  neighbors.resize(getNeighbors(center.data(),nneigh.data(),neighbors.data()));
  return neighbors;
}

std::vector<GridLattice::index_t> GridLattice::getNearestNeighbors(const index_t index) const {
  std::vector<index_t> nearest_neighs = std::vector<index_t>();
  for (unsigned i = 0; i < dimension_; i++) {
    std::vector<unsigned> neighsneeded = std::vector<unsigned>(dimension_, 0);
    neighsneeded[i] = 1;
    std::vector<index_t> singledim_nearest_neighs = getNeighbors(index, neighsneeded);
    for (unsigned j = 0; j < singledim_nearest_neighs.size(); j++) {
      index_t neigh = singledim_nearest_neighs[j];
      if (neigh != index) {
        nearest_neighs.push_back(neigh);
      }
    }
  }
  return nearest_neighs;
}

std::vector<GridLattice::index_t> GridLattice::getNearestNeighbors(const std::vector<unsigned> &indices) const {
  plumed_dbg_assert(indices.size() == dimension_);
  return getNearestNeighbors(getIndex(indices));
}

template<typename T>
unsigned GridLattice::splineNeighbors(const unsigned* indices, std::size_t indices_size, T* neighbors, std::size_t neighbors_size) const {
  plumed_assert(indices_size==dimension_);
  unsigned nneigh=1<<dimension_; // same as unsigned(pow(2.0,dimension_));
  plumed_assert(neighbors_size>=nneigh);

  unsigned nneighbors = 0;

  std::array<unsigned,maxdim> nindices;
  unsigned inind;
  for(unsigned int i=0; i<nneigh; ++i) {
    unsigned tmp=i;
    inind=0;
    for(unsigned int j=0; j<dimension_; ++j) {
      unsigned i0=tmp%2+indices[j];
      tmp/=2;
      if(!pbc_[j] && i0==nbin_[j]) {
        continue;
      }
      if( pbc_[j] && i0==nbin_[j]) {
        i0=0;
      }
      nindices[inind++]=i0;
    }
    if(inind==dimension_) {
      neighbors[nneighbors++]=static_cast<T>(getIndex(nindices.data(),dimension_));
    }
  }
  return nneighbors;
}

unsigned GridLattice::getSplineNeighbors(const unsigned* indices, std::size_t indices_size, index_t* neighbors, std::size_t neighbors_size) const {
  return splineNeighbors(indices,indices_size,neighbors,neighbors_size);
}

unsigned GridLattice::getSplineNeighbors(const unsigned* indices, std::size_t indices_size, unsigned* neighbors, std::size_t neighbors_size) const {
  return splineNeighbors(indices,indices_size,neighbors,neighbors_size);
}

}
