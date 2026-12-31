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
#ifndef __PLUMED_tools_GridLattice_h
#define __PLUMED_tools_GridLattice_h

#include "Exception.h"
#include "View.h"
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace PLMD {

class CheckpointReader;
class CheckpointWriter;

/**
The geometry of a grid on a lattice, without data: range, spacing and periodicity of each direction, the flattening
of the indices of a point (column-major), the coordinates of the points and their neighbours.

It is used by GridBase (the grids of METAD, PBMETAD, EXTERNAL, ves...), which derives from it, and by the flat
grids of GridCoordinatesObject (KDE and the rest of gridtools), which contain one.

Along a non-periodic direction with n bins the grid has n+1 points, from the minimum to the maximum given in input;
along a periodic direction it has n points, the maximum being the same point as the minimum. Internally the maximum
of a non-periodic direction is one spacing beyond the last point.
*/
class GridLattice {
public:
/// the index of a point: size_t, 8 bytes on all 64-bit machines
  typedef std::size_t index_t;
/// Maximum dimension (exaggerated value).
/// Can be used to replace local std::vectors with std::arrays (allocated on stack).
  static constexpr std::size_t maxdim=16;

  /**
  Auxiliary class for accelerating grid calculations.

  Many functions of the lattice have loops running over the dimensions.
  These loops are always with a little number of iterations, so would likely
  benefit unrolling. Even better, if the compiler knew the dimension a priori
  it could remove the loops in most common cases (e.g. dimension=1 or 2).

  To obtain this, any method that is a bottleneck in performance and has a loop
  over the dimensions is declared here as a pure virtual function and implemented
  in a class (in GridLattice.cpp) that depends on the dimension as a template variable;
  AcceleratorBase::create constructs the one with the right dimension.
  By restricting the dimension to <=16, we can have a limited number of compiled instances.

  \warning
  Interface might change at any time.
  Do not use this outside of class GridLattice and children.
  */
  class AcceleratorBase {
  public:
    /// Creates an accelerator with proper dimension
    static std::unique_ptr<AcceleratorBase> create(unsigned dim);
    virtual ~AcceleratorBase() = default;
    /// Can be used to check which value of dimension was used
    virtual unsigned getDimension() const=0;
    virtual std::size_t getNeighbors(const GridLattice& grid,const long long* center,const unsigned* nneigh,index_t* neighbors) const=0;
    virtual std::size_t getNeighbors(const GridLattice& grid,const long long* center,const unsigned* nneigh,unsigned* neighbors) const=0;
    virtual index_t getIndex(const GridLattice& grid,const unsigned* indices,std::size_t indices_size) const=0;
    virtual void getPoint(const GridLattice& grid,const unsigned* indices,std::size_t indices_size,double* point,std::size_t point_size) const=0;
    virtual void getIndices(const GridLattice& grid,index_t index,unsigned* indices,std::size_t indices_size) const=0;
    virtual void getIndices(const GridLattice& grid,const double* x,unsigned* rindex_data,std::size_t rindex_size) const=0;
  };

  /**
  Auxiliary class for managing AcceleratorBase.

  It manages the lifetime of the underlying Accelerator object, so that GridLattice (and
  the classes that contain or derive from it) can be copied with the default copy constructor
  and assignment. The underlying object is made accessible through the -> operator.

  \warning
  Interface might change at any time.
  Do not use this outside of class GridLattice and children.
  */
  class AcceleratorHandler {
    /// This is the underlying pointer.
    std::unique_ptr<AcceleratorBase> ptr;
  public:
    /// Enable access to methods of AcceleratorBase
    const AcceleratorBase* operator->() const {
      return ptr.get();
    }
    /// Enable access to methods of AcceleratorBase
    AcceleratorBase* operator->() {
      return ptr.get();
    }
    /// Conversion to bool allows to check if the ptr has been set
    explicit operator bool() const noexcept {
      return bool(ptr);
    }
    /// Copy constructor
    AcceleratorHandler(const AcceleratorHandler& other):
      ptr((other.ptr?AcceleratorBase::create(other->getDimension()):nullptr))
    {}
    /// Copy assignment
    AcceleratorHandler & operator=(const AcceleratorHandler & other) {
      if(this!=&other) {
        ptr.reset();
        if(other.ptr) {
          ptr=AcceleratorBase::create(other->getDimension());
        }
      }
      return *this;
    }
    /// Constructor without arguments result in a non-usable accelerator (dimension is unspecified)
    AcceleratorHandler() = default;
    /// Constructor with an argument creates an accelerator with a fixed dimensionality
    explicit AcceleratorHandler(unsigned dimension):
      ptr(AcceleratorBase::create(dimension))
    {}
  };

protected:
  AcceleratorHandler accelerator;
/// names of the directions (only for error messages, can be empty)
  std::vector<std::string> argnames;
  std::vector<std::string> str_min_, str_max_;
  std::vector<double> min_,max_,dx_;
/// number of points along each direction
  std::vector<unsigned> nbin_;
  std::vector<bool> pbc_;
/// total number of points
  index_t maxsize_=0;
  unsigned dimension_=0;
/// the minimum when the lattice was set: extend does not change it
  std::vector<double> lattice_start_;
/// index on the lattice of the first point of the grid (zero when the lattice is set, changed by extend)
  std::vector<long long> lattice_origin_;
/// compute maxsize_ from nbin_ (error if the number of points does not fit in index_t)
  void setNumberOfPoints();
/// index of indices, no check (indices of points of the grid)
  index_t flatten(const unsigned* indices) const {
    index_t index=indices[dimension_-1];
    for(unsigned i=dimension_-1; i>0; --i) {
      index=index*nbin_[i-1]+indices[i-1];
    }
    return index;
  }

public:
/// index of the point below x along each direction, as a signed number (it can be outside the grid);
/// error if x is not finite
  void getSignedIndices(const double* x, long long* center) const;
  GridLattice()=default;
/// a lattice with the dimension and the periodicity of pbc (at most maxdim directions); set it with set or setFromBounds
  explicit GridLattice(const std::vector<bool> & pbc);
/// Set the lattice: minimum, maximum as in input (the last point of a non-periodic direction), spacing, number of
/// bins and the bounds as strings (for output and getMin/getMax); a non-periodic direction gets one more point.
  void set(const std::vector<double> & gmin, const std::vector<double> & gmax, const std::vector<double> & spacing,
           const std::vector<unsigned> & nbins, const std::vector<std::string> & smin, const std::vector<std::string> & smax);
/// Set the lattice from the bounds as strings and the number of bins: spacing=(max-min)/nbins
  void setFromBounds(const std::vector<std::string> & smin, const std::vector<std::string> & smax, const std::vector<unsigned> & nbins);
/// Set the names of the directions (used in error messages)
  void setArgNames(const std::vector<std::string> & names);
/// Change the range along non-periodic directions: lower[i] (upper[i]) points are added at the lower (upper) end of
/// direction i if positive, removed if negative. The spacing does not change and the points stay on the same lattice.
/// The new bounds (getMin, getMax) have 12 significant digits.
  void extend(const std::vector<long long> & lower, const std::vector<long long> & upper);
/// Are this lattice and other the same lattice (same spacing and periodicity, set at the same minimum, then possibly
/// extended)? Bitwise comparison: lattices that are the same have been copied from one another.
  bool onSameLattice(const GridLattice & other) const;
/// For two grids on the same lattice: point k of other along direction i is point k+shift[i] of this grid
  std::vector<long long> getShiftFrom(const GridLattice & other) const;
/// Store the lattice in a checkpoint (names starting with prefix)
  void writeLatticeCheckpoint(CheckpointWriter & w, const std::string & prefix) const;
/// Restore a lattice stored by writeLatticeCheckpoint (same dimension and periodicity)
  void readLatticeCheckpoint(const CheckpointReader & r, const std::string & prefix);

/// get lower boundary
  const std::vector<std::string>& getMin() const;
/// get upper boundary
  const std::vector<std::string>& getMax() const;
/// the minimum and the internal maximum (one spacing beyond the last point of a non-periodic direction) as doubles
  const std::vector<double> & getMinValues() const {
    return min_;
  }
  const std::vector<double> & getMaxValues() const {
    return max_;
  }
/// get bin size
  const std::vector<double>& getDx() const;
  double getDx(index_t j) const ;
  const std::vector<double> & getSpacing() const {
    return dx_;
  }
/// get bin volume
  double getBinVolume() const;
/// get number of points along each direction
  const std::vector<unsigned>& getNbin() const;
  const std::vector<unsigned> & getNumberOfPointsAlong() const {
    return nbin_;
  }
/// get if periodic
  const std::vector<bool>& getIsPeriodic() const;
  bool isPeriodic(unsigned i) const {
    return pbc_[i];
  }
/// get grid dimension
  unsigned getDimension() const;
/// total number of points of the lattice (also for a sparse grid)
  index_t getNumberOfPoints() const {
    return maxsize_;
  }
/// get argument names of this grid
  const std::vector<std::string>& getArgNames() const;
/// true if x is within the range of the grid along all the non-periodic directions,
/// i.e. if getIndices(x) gives a point of the grid
  bool isInside(const std::vector<double> & x) const;
  bool isInside(View<const double> x) const;
  bool isInside(const double* x) const;
/// true if x is between the first and the last point along all the non-periodic directions
  bool inRange(const double* x) const;
/// position of x along direction i, in units of the grid spacing, from the first point of the grid:
/// its floor is the index of the point below x (also outside the grid, where it can be negative or too large)
  double getLatticeCoordinate(unsigned i, double x) const {
    return (x-min_[i])/dx_[i];
  }

/// methods to handle grid indices
/// (the indices of a point x: those of the point below x; along a periodic direction a point outside the range is
/// brought back into it, along a non-periodic one the index of a point outside the grid is the largest unsigned)
  void getIndices(index_t index, std::vector<unsigned>& rindex) const;
  void getIndices(index_t index, unsigned* rindex_data, std::size_t rindex_size) const;
  void getIndices(const std::vector<double> & x, std::vector<unsigned>& rindex) const;
  void getIndices(const std::vector<double> & x, unsigned* rindex_data,std::size_t rindex_size) const;
  void getIndices(const double* x, unsigned* rindex_data,std::size_t rindex_size) const;
  std::vector<unsigned> getIndices(index_t index) const;
  std::vector<unsigned> getIndices(const std::vector<double> & x) const;
  index_t getIndex(const unsigned* indices,std::size_t indices_size) const;
  index_t getIndex(const std::vector<unsigned> & indices) const;
  index_t getIndex(const std::vector<double> & x) const;
  index_t getIndex(View<const double> x) const;
  std::vector<double> getPoint(index_t index) const;
  std::vector<double> getPoint(const std::vector<unsigned> & indices) const;
  std::vector<double> getPoint(const std::vector<double> & x) const;
/// faster versions relying on preallocated vectors
  void getPoint(index_t index,std::vector<double> & point) const;
  void getPoint(const std::vector<unsigned> & indices,std::vector<double> & point) const;
  void getPoint(const std::vector<double> & x,std::vector<double> & point) const;
  void getPoint(const unsigned* indices_data,std::size_t indices_size,std::vector<double> & point) const;
  void getPoint(const unsigned* indices_data,std::size_t indices_size,double* point,std::size_t point_size) const;

/// get neighbors: the points within neigh[i] points along each direction i (clipped at the ends of non-periodic
/// directions, visited once along periodic ones), in column-major order
  std::vector<index_t> getNeighbors(index_t index,const std::vector<unsigned> & neigh) const;
  std::vector<index_t> getNeighbors(const std::vector<unsigned> & indices,const std::vector<unsigned> & neigh) const;
  std::vector<index_t> getNeighbors(const std::vector<double> & x,const std::vector<unsigned> & neigh) const;
/// the same in preallocated arrays of at least getMaxNeighbors(neigh) elements, around center (the indices of a point
/// on the lattice, possibly outside the grid); returns the number of neighbours
  std::size_t getNeighbors(const long long* center,const unsigned* neigh,index_t* neighbors) const;
  std::size_t getNeighbors(const long long* center,const unsigned* neigh,unsigned* neighbors) const;
  std::size_t getMaxNeighbors(const unsigned* neigh) const;
/// the same points, as a range for each direction i: range[2*i] is the index of the first one and range[2*i+1] their number (zero
/// if there are none). Along a periodic direction they go on from index 0 after the last point of the grid
  void getNeighborRanges(const long long* center,const unsigned* neigh,unsigned* range) const;
/// get nearest neighbors (those separated by exactly one lattice unit)
  std::vector<index_t> getNearestNeighbors(const index_t index) const;
  std::vector<index_t> getNearestNeighbors(const std::vector<unsigned> &indices) const;
/// get "neighbors" for spline: the 2^dimension corners of the cell above indices that are on the grid
  unsigned getSplineNeighbors(const unsigned* indices, std::size_t indices_size, index_t* neighbors, std::size_t neighbors_size) const;
/// Spline interpolation at x: along each direction a cubic Hermite polynomial between the two points of the cell
/// that contains x, from the values and derivatives at the corners of the cell. valueAndDerivatives(index,der)
/// returns the value at the point index of the grid and writes its derivatives in der (dimension elements).
/// The derivatives of the interpolated function are written in der; error if x is outside the grid.
  template<class F>
  double splineInterpolation(const double* x, double* der, F&& valueAndDerivatives) const;

  template<unsigned d> friend class GridLatticeAccelerator;
};

inline
GridLattice::index_t GridLattice::getIndex(const unsigned* indices,std::size_t indices_size) const {
  plumed_dbg_assert(accelerator);
  return accelerator->getIndex(*this,indices,indices_size);
}

inline
GridLattice::index_t GridLattice::getIndex(const std::vector<unsigned> & indices) const {
  plumed_dbg_assert(indices.size()==dimension_);
  return getIndex(indices.data(),indices.size());
}

inline
GridLattice::index_t GridLattice::getIndex(const std::vector<double> & x) const {
  return getIndex(make_const_view(x));
}

inline
GridLattice::index_t GridLattice::getIndex(View<const double> x) const {
  plumed_dbg_assert(x.size()==dimension_);
  std::array<unsigned,maxdim> indices;
  getIndices(x.data(),indices.data(),dimension_);
  return getIndex(indices.data(),dimension_);
}

inline
std::vector<unsigned> GridLattice::getIndices(index_t index) const {
  std::vector<unsigned> indices(dimension_);
  getIndices(index,indices.data(),indices.size());
  return indices;
}

inline
void GridLattice::getIndices(index_t index, unsigned* indices, std::size_t indices_size) const {
  plumed_assert(indices_size==dimension_);
  plumed_assert(accelerator);
  accelerator->getIndices(*this,index,indices,dimension_);
}

inline
void GridLattice::getIndices(index_t index, std::vector<unsigned>& indices) const {
  if (indices.size()!=dimension_) {
    indices.resize(dimension_);
  }
  getIndices(index,indices.data(),indices.size());
}

inline
std::vector<unsigned> GridLattice::getIndices(const std::vector<double> & x) const {
  plumed_dbg_assert(x.size()==dimension_);
  std::vector<unsigned> indices(dimension_);
  getIndices(x,indices);
  return indices;
}

inline
void GridLattice::getIndices(const std::vector<double> & x, std::vector<unsigned>& indices) const {
  indices.resize(dimension_);
  getIndices(x,indices.data(),indices.size());
}

inline
void GridLattice::getIndices(const std::vector<double> & x, unsigned* rindex_data,std::size_t rindex_size) const {
  plumed_dbg_assert(x.size()==dimension_);
  getIndices(x.data(),rindex_data,rindex_size);
}

inline
void GridLattice::getIndices(const double* x, unsigned* rindex_data,std::size_t rindex_size) const {
  plumed_dbg_assert(rindex_size==dimension_);
  plumed_dbg_assert(accelerator);
  accelerator->getIndices(*this,x,rindex_data,rindex_size);
}

inline
void GridLattice::getPoint(const unsigned* indices,std::size_t indices_size,double* point,std::size_t point_size) const {
  plumed_dbg_assert(indices_size==dimension_);
  plumed_dbg_assert(point_size==dimension_);
  plumed_dbg_assert(accelerator);
  accelerator->getPoint(*this,indices,indices_size,point,point_size);
}

inline
std::vector<double> GridLattice::getPoint(const std::vector<unsigned> & indices) const {
  plumed_dbg_assert(indices.size()==dimension_);
  std::vector<double> x(dimension_);
  getPoint(indices,x);
  return x;
}

inline
std::vector<double> GridLattice::getPoint(index_t index) const {
  plumed_dbg_assert(index<maxsize_);
  std::vector<double> x(dimension_);
  getPoint(index,x);
  return x;
}

inline
std::vector<double> GridLattice::getPoint(const std::vector<double> & x) const {
  plumed_dbg_assert(x.size()==dimension_);
  std::vector<double> r(dimension_);
  getPoint(x,r);
  return r;
}

inline
void GridLattice::getPoint(index_t index,std::vector<double> & point) const {
  plumed_dbg_assert(index<maxsize_);
  std::array<unsigned,maxdim> indices;
  getIndices(index,indices.data(),dimension_);
  getPoint(indices.data(),dimension_,point);
}

inline
void GridLattice::getPoint(const std::vector<unsigned> & indices,std::vector<double> & point) const {
  plumed_dbg_assert(indices.size()==dimension_);
  plumed_dbg_assert(point.size()==dimension_);
  getPoint(indices.data(),indices.size(),point.data(),point.size());
}

inline
void GridLattice::getPoint(const unsigned* indices_data,std::size_t indices_size,std::vector<double> & point) const {
  plumed_dbg_assert(indices_size==dimension_);
  plumed_dbg_assert(point.size()==dimension_);
  getPoint(indices_data,indices_size,point.data(),point.size());
}

inline
void GridLattice::getPoint(const std::vector<double> & x,std::vector<double> & point) const {
  plumed_dbg_assert(x.size()==dimension_);
  std::array<unsigned,maxdim> indices;
  getIndices(x,indices.data(),dimension_);
  getPoint(indices.data(),dimension_,point.data(),point.size());
}

template<class F>
double GridLattice::splineInterpolation(const double* x, double* der, F&& valueAndDerivatives) const {
  double X,X2,X3,value=0.0;
  std::array<double,maxdim> fd, C, D, dder;
  for(unsigned i=0; i<dimension_; ++i) {
    der[i]=0.0;
  }
  std::array<unsigned,maxdim> indices;
  getIndices(x,indices.data(),dimension_);
  for(unsigned j=0; j<dimension_; ++j) {
    if(indices[j]>=nbin_[j]) {
      plumed_error() << "Looking for a value outside the grid along the " << j << " dimension"
                     << (j<argnames.size() ? " (arg name: "+argnames[j]+")" : std::string());
    }
  }
  std::array<double,maxdim> xfloor;
  getPoint(indices.data(),dimension_,xfloor.data(),dimension_);
  for(unsigned j=0; j<dimension_; ++j) {
    if(pbc_[j] && !(x[j]>=min_[j] && x[j]<max_[j])) {
      // a point outside the range of a periodic direction (e.g. at its upper end) has been brought back into the grid:
      // the cell is the same, but xfloor must be next to x
      // (the shift is an integer number of cells, zero when the point was in the range)
      xfloor[j]+=(std::floor((x[j]-min_[j])/dx_[j])-static_cast<double>(indices[j]))*dx_[j];
    }
  }
  // the corners of the cell (up to 2^dimension, on the stack up to dimension 4)
  std::array<index_t,16> local;
  std::vector<index_t> heap;
  index_t* neigh=local.data();
  const std::size_t nmax=std::size_t(1)<<dimension_;
  if(nmax>local.size()) {
    heap.resize(nmax);
    neigh=heap.data();
  }
  const unsigned nneigh=getSplineNeighbors(indices.data(),dimension_,neigh,nmax);

// loop over neighbors
  std::array<unsigned,maxdim> nindices;
  for(unsigned int ipoint=0; ipoint<nneigh; ++ipoint) {
    double grid=valueAndDerivatives(neigh[ipoint],dder.data());
    getIndices(neigh[ipoint],nindices.data(),dimension_);
    double ff=1.0;

    for(unsigned j=0; j<dimension_; ++j) {
      int x0=1;
      if(nindices[j]==indices[j]) {
        x0=0;
      }
      double dx=dx_[j];
      X=std::abs((x[j]-xfloor[j])/dx-(double)x0);
      X2=X*X;
      X3=X2*X;
      double yy;
      if(std::abs(grid)<0.0000001) {
        yy=0.0;
      } else {
        yy=-dder[j]/grid;
      }
      C[j]=(1.0-3.0*X2+2.0*X3) - (x0?-1.0:1.0)*yy*(X-2.0*X2+X3)*dx;
      D[j]=( -6.0*X +6.0*X2) - (x0?-1.0:1.0)*yy*(1.0-4.0*X +3.0*X2)*dx;
      D[j]*=(x0?-1.0:1.0)/dx;
      ff*=C[j];
    }
    for(unsigned j=0; j<dimension_; ++j) {
      fd[j]=D[j];
      for(unsigned i=0; i<dimension_; ++i)
        if(i!=j) {
          fd[j]*=C[i];
        }
    }
    value+=grid*ff;
    for(unsigned j=0; j<dimension_; ++j) {
      der[j]+=grid*fd[j];
    }
  }
  return value;
}

inline
std::size_t GridLattice::getNeighbors(const long long* center,const unsigned* neigh,index_t* neighbors) const {
  plumed_dbg_assert(accelerator);
  return accelerator->getNeighbors(*this,center,neigh,neighbors);
}

inline
std::size_t GridLattice::getNeighbors(const long long* center,const unsigned* neigh,unsigned* neighbors) const {
  plumed_dbg_assert(accelerator);
  return accelerator->getNeighbors(*this,center,neigh,neighbors);
}

}

#endif
