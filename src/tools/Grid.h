/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2011-2026 The plumed team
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
#ifndef __PLUMED_tools_Grid_h
#define __PLUMED_tools_Grid_h

#include <vector>
#include <functional>
#include <array>
#include <string>
#include <map>
#include <cmath>
#include <memory>
#include <cstddef>

#include "Exception.h"
#include "GridLattice.h"

namespace PLMD {


// simple function to enable various weighting

class WeightBase {
public:
  virtual double projectInnerLoop(double &input, double &v)=0;
  virtual double projectOuterLoop(double &v)=0;
  virtual ~WeightBase() {}
};

class BiasWeight:public WeightBase {
public:
  double beta,invbeta;
  double shift=0.0;
  explicit BiasWeight(double v) {
    beta=v;
    invbeta=1./beta;
  }
  double projectInnerLoop(double &input, double &v) override {
    auto betav=beta*v;
    if(input==0.0 && std::isfinite(betav)) {
      shift=betav;
      return 1.0;
    }
    auto x=betav-shift;
    if(x>0) {
      shift=betav;
      return input*std::exp(-x)+1;
    } else {
      return input+std::exp(x);
    }
  }
  double projectOuterLoop(double &v) override {
    auto res=-invbeta*(std::log(v)+shift);
    shift=0.0;
    return res;
  }
};

class ProbWeight:public WeightBase {
public:
  double beta,invbeta;
  explicit ProbWeight(double v) {
    beta=v;
    invbeta=1./beta;
  }
  double projectInnerLoop(double &input, double &v) override {
    return  input+v;
  }
  double projectOuterLoop(double &v) override {
    return -invbeta*std::log(v);
  }
};






class Value;
class IFile;
class OFile;
class CheckpointWriter;
class CheckpointReader;

/// \ingroup TOOLBOX
/// A grid with data (values and possibly derivatives): Grid (dense) or SparseGrid. The geometry (range, spacing,
/// indices, points, neighbours) is that of GridLattice.
class GridBase : public GridLattice {
protected:
  std::string funcname;
  bool dospline_, usederiv_;
  std::string fmt_; // format for output
/// move the values after resize(): oldnbin are the numbers of points before resizing; the point with index k
/// along direction i before resizing has index k+shift[i] after (it was removed if this is out of range)
  virtual void resizeData(const std::vector<unsigned> & oldnbin, const std::vector<long long> & shift);
/// the values (and derivatives) for writeCheckpoint/readCheckpoint
  virtual void writeCheckpointData(CheckpointWriter& w) const;
  virtual void readCheckpointData(CheckpointReader& r);


public:
/// this constructor here is Value-aware
  GridBase(const std::string& funcl, const std::vector<Value*> & args, const std::vector<std::string> & gmin,
           const std::vector<std::string> & gmax, const std::vector<unsigned> & nbin, bool dospline,
           bool usederiv);
/// this constructor here is not Value-aware
  GridBase(const std::string& funcl, const std::vector<std::string> &names, const std::vector<std::string> & gmin,
           const std::vector<std::string> & gmax, const std::vector<unsigned> & nbin, bool dospline,
           bool usederiv, const std::vector<bool> &isperiodic, const std::vector<std::string> &pmin,
           const std::vector<std::string> &pmax );
/// this is the real initializator
  void Init(const std::string & funcl, const std::vector<std::string> &names, const std::vector<std::string> & gmin,
            const std::vector<std::string> & gmax, const std::vector<unsigned> & nbin, bool dospline, bool usederiv,
            const std::vector<bool> &isperiodic, const std::vector<std::string> &pmin, const std::vector<std::string> &pmax);
/// Change the range of the grid along non-periodic directions: lower[i] (upper[i]) points are added at the lower (upper)
/// end of direction i if positive, removed if negative. The spacing does not change, and the values (and derivatives)
/// at the points that are kept do not change; new points are set to zero, the values at removed points are lost.
/// The new bounds (getMin, getMax, written in the grid files) have 12 significant digits.
  void resize(const std::vector<long long> & lower, const std::vector<long long> & upper);
/// Store the range, the spacing and the data of the grid in a checkpoint section (see CHECKPOINT)
  void writeCheckpoint(CheckpointWriter& w) const;
/// Restore a grid stored by writeCheckpoint: the range, spacing and data are replaced (bitwise), the dimension,
/// periodicity and the presence of derivatives must be the same
  void readCheckpoint(CheckpointReader& r);
/// get if the grid has derivatives
  bool hasDerivatives() const {
    return usederiv_;
  }


/// read grid from file
  static std::unique_ptr<GridBase> create(const std::string&,const std::vector<Value*>&,IFile&,bool,bool,bool);
/// read grid from file and check boundaries are what is expected from input
  static std::unique_ptr<GridBase> create(const std::string&,const std::vector<Value*>&, IFile&,
                                          const std::vector<std::string>&,const std::vector<std::string>&,
                                          const std::vector<unsigned>&,bool,bool,bool);
/// get grid size
  virtual index_t getSize() const=0;
/// get grid value
  virtual double getValue(index_t index) const=0;
  double getValue(const std::vector<unsigned> & indices) const;
  double getValue(const std::vector<double> & x) const;
  double getValue(View<const double> x) const;
/// get grid value and derivatives
  virtual double getValueAndDerivatives(index_t index, double* der, std::size_t der_size) const=0;
  double getValueAndDerivatives(index_t index, std::vector<double>& der) const;
  double getValueAndDerivatives(const std::vector<unsigned> & indices, std::vector<double>& der) const;
  double getValueAndDerivatives(const std::vector<double> & x, std::vector<double>& der) const;
  double getValueAndDerivatives(View<const double> x, View<double> der) const;

/// set grid value
  virtual void setValue(index_t index, double value)=0;
  void setValue(const std::vector<unsigned> & indices, double value);
/// set grid value and derivatives
  virtual void setValueAndDerivatives(index_t index, double value, std::vector<double>& der)=0;
  void setValueAndDerivatives(const std::vector<unsigned> & indices, double value, std::vector<double>& der);
/// add to grid value
  virtual void addValue(index_t index, double value)=0;
  void addValue(const std::vector<unsigned> & indices, double value);
/// add to grid value and derivatives
  virtual void addValueAndDerivatives(index_t index, double value, std::vector<double>& der)=0;
  void addValueAndDerivatives(const std::vector<unsigned> & indices, double value, std::vector<double>& der);
/// add to grid value and derivatives (der_size must be the dimension of the grid)
  virtual void addValueAndDerivatives(index_t index, double value, const double* der, std::size_t der_size);

/// call f(index,value) for each point that is stored, in increasing order of index: all the points of a dense grid,
/// the points that have been set in a sparse grid (the others are zero)
  virtual void forEachStoredPoint(const std::function<void(index_t,double)> & f) const;
/// get minimum value
  virtual double getMinValue() const = 0;
/// get maximum value
  virtual double getMaxValue() const = 0;

/// dump grid on file
  virtual void writeToFile(OFile&)=0;

  virtual ~GridBase() = default;

/// set output format
  void setOutputFmt(const std::string & ss) {
    fmt_=ss;
  }
/// reset output format to the default %14.9f format
  void resetToDefaultOutputFmt() {
    fmt_="%14.9f";
  }
///
/// Find the maximum over paths of the minimum value of the gridded function along the paths
/// for all paths of neighboring grid lattice points from a source point to a sink point.
/// The search stops at a zero value, so the function should be non-negative (as a metadynamics bias).
  double findMaximalPathMinimum(const std::vector<double> &source, const std::vector<double> &sink);
};

class Grid : public GridBase {
  std::vector<double> grid_;
  std::vector<double> der_;
protected:
  void writeCheckpointData(CheckpointWriter& w) const override;
  void readCheckpointData(CheckpointReader& r) override;
public:
  Grid(const std::string& funcl, const std::vector<Value*> & args, const std::vector<std::string> & gmin,
       const std::vector<std::string> & gmax,
       const std::vector<unsigned> & nbin, bool dospline, bool usederiv):
    GridBase(funcl,args,gmin,gmax,nbin,dospline,usederiv) {
    grid_.assign(maxsize_,0.0);
    if(usederiv_) {
      der_.assign(maxsize_*dimension_,0.0);
    }
  }
/// this constructor here is not Value-aware
  Grid(const std::string& funcl, const std::vector<std::string> &names, const std::vector<std::string> & gmin,
       const std::vector<std::string> & gmax, const std::vector<unsigned> & nbin, bool dospline,
       bool usederiv, const std::vector<bool> &isperiodic, const std::vector<std::string> &pmin,
       const std::vector<std::string> &pmax ):
    GridBase(funcl,names,gmin,gmax,nbin,dospline,usederiv,isperiodic,pmin,pmax) {
    grid_.assign(maxsize_,0.0);
    if(usederiv_) {
      der_.assign(maxsize_*dimension_,0.0);
    }
  }
  index_t getSize() const override;
/// this is to access to Grid:: version of these methods (allowing overloading of virtual methods)
  using GridBase::getValue;
  using GridBase::getValueAndDerivatives;
  using GridBase::setValue;
  using GridBase::setValueAndDerivatives;
  using GridBase::addValue;
  using GridBase::addValueAndDerivatives;
/// get grid value
  double getValue(index_t index) const override;
/// get grid value and derivatives
  double getValueAndDerivatives(index_t index, double* der, std::size_t der_size) const override;
/// set grid value
  void setValue(index_t index, double value) override;
/// set grid value and derivatives
  void setValueAndDerivatives(index_t index, double value, std::vector<double>& der) override;
/// add to grid value
  void addValue(index_t index, double value) override;
/// add to grid value and derivatives
  void addValueAndDerivatives(index_t index, double value, std::vector<double>& der) override;
  void addValueAndDerivatives(index_t index, double value, const double* der, std::size_t der_size) override;
protected:
  void resizeData(const std::vector<unsigned> & oldnbin, const std::vector<long long> & shift) override;
public:

/// get minimum value
  double getMinValue() const override;
/// get maximum value
  double getMaxValue() const override;
/// Scale all grid values and derivatives by a constant factor
  void scaleAllValuesAndDerivatives( const double& scalef );
/// dump grid on file
  void writeToFile(OFile&) override;

/// Set the minimum value of the grid to zero and translates accordingly
  void setMinToZero();
/// Apply a function to all the values. funcder is the derivative of func: it is evaluated on
/// the original values and multiplies the derivatives (chain rule)
  void applyFunctionAllValuesAndDerivatives( double (*func)(double val), double (*funcder)(double val) );
/// Since this method returns a concrete Grid, it should be here and not in GridBase - GB
/// project a high dimensional grid onto a low dimensional one: this should be changed at some time
/// to enable many types of weighting
  Grid project( const std::vector<std::string> & proj, WeightBase *ptr2obj  );
  void projectOnLowDimension(double &val, std::vector<int> &varHigh, WeightBase* ptr2obj );
  void clear();
};


class SparseGrid : public GridBase {

  std::map<index_t,double> map_;
  std::map< index_t,std::vector<double> > der_;
protected:
  void writeCheckpointData(CheckpointWriter& w) const override;
  void readCheckpointData(CheckpointReader& r) override;

public:
  SparseGrid(const std::string& funcl, const std::vector<Value*> & args, const std::vector<std::string> & gmin,
             const std::vector<std::string> & gmax,
             const std::vector<unsigned> & nbin, bool dospline, bool usederiv):
    GridBase(funcl,args,gmin,gmax,nbin,dospline,usederiv) {}

  index_t getSize() const override;

/// this is to access to Grid:: version of these methods (allowing overloading of virtual methods)
  using GridBase::getValue;
  using GridBase::getValueAndDerivatives;
  using GridBase::setValue;
  using GridBase::setValueAndDerivatives;
  using GridBase::addValue;
  using GridBase::addValueAndDerivatives;

/// get grid value
  double getValue(index_t index) const override;
/// get grid value and derivatives
  double getValueAndDerivatives(index_t index, double* der, std::size_t der_size) const override;

/// set grid value
  void setValue(index_t index, double value) override;
/// set grid value and derivatives
  void setValueAndDerivatives(index_t index, double value, std::vector<double>& der) override;
/// add to grid value
  void addValue(index_t index, double value) override;
/// add to grid value and derivatives
  void addValueAndDerivatives(index_t index, double value, std::vector<double>& der) override;
  void addValueAndDerivatives(index_t index, double value, const double* der, std::size_t der_size) override;
protected:
  void resizeData(const std::vector<unsigned> & oldnbin, const std::vector<long long> & shift) override;
public:
  void forEachStoredPoint(const std::function<void(index_t,double)> & f) const override;

/// get minimum value
  double getMinValue() const override;
/// get maximum value
  double getMaxValue() const override;
/// dump grid on file
  void writeToFile(OFile&) override;

  virtual ~SparseGrid() = default;
};


}

#endif
