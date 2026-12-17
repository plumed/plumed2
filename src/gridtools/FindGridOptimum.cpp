/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2016-2026 The plumed team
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
#include "core/ActionRegister.h"
#include "tools/ConjugateGradient.h"
#include "ActionWithGrid.h"
#include "EvaluateGridFunction.h"
#include "Interpolator.h"

//+PLUMEDOC GRIDCALC FIND_GRID_MINIMUM
/*
Find the point with the lowest value of the function on the grid

If continuous refinement cannot be evaluated within the grid, the best sampled grid point is returned.

\par Examples

*/
//+ENDPLUMEDOC

//+PLUMEDOC GRIDCALC FIND_GRID_MAXIMUM
/*
Find the point with the highest value of the function on the grid

If continuous refinement cannot be evaluated within the grid, the best sampled grid point is returned.

\par Examples

*/
//+ENDPLUMEDOC

namespace PLMD {
namespace gridtools {

class FindGridOptimum : public ActionWithGrid {
private:
  struct InterpolationFailure {};
  const GridCoordinatesObject* bounds = nullptr;
  bool domin;
  double cgtol;
  std::unique_ptr<Interpolator> function;
public:
  static void registerKeywords( Keywords& keys );
  explicit FindGridOptimum(const ActionOptions&ao);
  void setupOnFirstStep( const bool incalc ) override {
    plumed_error();
  }
  unsigned getNumberOfDerivatives() override ;
  void calculate() override ;
  std::vector<std::string> getGridCoordinateNames() const override ;
  const GridCoordinatesObject& getGridCoordinatesObject() const override ;
  double calculateValueAndDerivatives( const std::vector<double>& pp, std::vector<double>& der );
  void performTask( const unsigned& current, MultiValue& myvals ) const override {
    plumed_error();
  }
};

PLUMED_REGISTER_ACTION(FindGridOptimum,"FIND_GRID_MAXIMUM")
PLUMED_REGISTER_ACTION(FindGridOptimum,"FIND_GRID_MINIMUM")

void FindGridOptimum::registerKeywords( Keywords& keys ) {
  ActionWithGrid::registerKeywords( keys );
  keys.use("ARG");
  keys.addFlag("NOINTERPOL",false,"do not interpolate the function when finding the optimum");
  keys.add("compulsory","CGTOL","1E-4","the tolerance for the conjugate gradient optimization");
  keys.addOutputComponent("optval","default","the value of the function at the optimum");
  keys.addOutputComponent("_opt","default","the values of the arguments of the function at the optimum can be referenced elsewhere in the input file "
                          "by using the names of the arguments followed by the string _opt");
}

FindGridOptimum::FindGridOptimum(const ActionOptions&ao):
  Action(ao),
  ActionWithGrid(ao),
  cgtol(0) {
  if( getName()=="FIND_GRID_MAXIMUM" ) {
    domin=false;
  } else if( getName()=="FIND_GRID_MINIMUM" ) {
    domin=true;
  } else {
    plumed_error();
  }
  if( getNumberOfArguments()!=1 || getPntrToArgument(0)->getRank()==0 || !getPntrToArgument(0)->hasDerivatives() ) {
    error("input action should be a grid");
  }
  // Create value for this function
  std::vector<std::string> argn( getGridCoordinateNames() );
  std::vector<unsigned> shape(0);
  for(unsigned i=0; i<argn.size(); ++i) {
    addComponent( argn[i] + "_opt", shape );
    componentIsNotPeriodic( argn[i] + "_opt" );
  }
  addComponent( "optval", shape );
  componentIsNotPeriodic( "optval" );
  bool nointerpol=false;
  parseFlag("NOINTERPOL",nointerpol);
  if( !nointerpol ) {
    parse("CGTOL",cgtol);
    function=Tools::make_unique<Interpolator>( getPntrToArgument(0), getGridCoordinatesObject() );
  }
}

unsigned FindGridOptimum::getNumberOfDerivatives() {
  return 0;
}

const GridCoordinatesObject& FindGridOptimum::getGridCoordinatesObject() const {
  ActionWithGrid* ag=ActionWithGrid::getInputActionWithGrid( getPntrToArgument(0)->getPntrToAction() );
  plumed_assert( ag );
  return ag->getGridCoordinatesObject();
}

std::vector<std::string> FindGridOptimum::getGridCoordinateNames() const {
  ActionWithGrid* ag=ActionWithGrid::getInputActionWithGrid( getPntrToArgument(0)->getPntrToAction() );
  plumed_assert( ag );
  return ag->getGridCoordinateNames();
}

double FindGridOptimum::calculateValueAndDerivatives( const std::vector<double>& pp, std::vector<double>& der ) {
  // A line search can leave the nonperiodic grid or enter an empty histogram
  // bin. These are failed refinements, not errors in the input grid.
  for(double coordinate : pp) {
    if( !std::isfinite(coordinate) ) {
      throw InterpolationFailure{};
    }
  }
  if( !bounds->inbounds(pp) ) {
    throw InterpolationFailure{};
  }
  double val = function->splineInterpolation( pp, der );
  if( !std::isfinite(val) ) {
    throw InterpolationFailure{};
  }
  // We normalise the derivatives here and set them so that the linesearch is done over the cell that we know
  // in the grid that we know the minimum is inside
  std::vector<double> spacing( getGridCoordinatesObject().getGridSpacing() );
  double norm = 0;
  for(unsigned i=0; i<der.size(); ++i) {
    norm += der[i]*der[i];
  }
  norm = sqrt(norm);
  if( !std::isfinite(norm) ) {
    throw InterpolationFailure{};
  }
  // A stationary point has a zero gradient; do not turn it into NaNs.
  if( norm>0 ) {
    for(unsigned i=0; i<der.size(); ++i) {
      der[i] = spacing[i]*der[i] / norm;
    }
  }
  if( domin ) {
    return val;
  }
  // If we are looking for a maximum
  for(unsigned i=0; i<der.size(); ++i) {
    der[i] = -der[i];
  }
  return -val;
}

void FindGridOptimum::calculate() {
  const GridCoordinatesObject& ingrid = getGridCoordinatesObject();
  bounds = &ingrid;
  Value* gval = getPntrToArgument(0);
  std::vector<double> optargs( gval->getRank() );
  std::vector<unsigned> gridind( gval->getRank() );
  const double firstval=gval->get( 0 );
  double optval=firstval;
  ingrid.getGridPointCoordinates( 0, gridind, optargs );
  unsigned nval = gval->getNumberOfValues();
  bool constant=true;
  for(unsigned i=0; i<nval; ++i) {
    double tval = gval->get( i );
    if( tval!=firstval ) {
      constant=false;
    }
    if( domin && (tval<optval || std::isnan(optval)) ) {
      optval=tval;
      ingrid.getGridPointCoordinates( i, gridind, optargs );
    }
    if( !domin && (tval>optval || std::isnan(optval)) ) {
      optval=tval;
      ingrid.getGridPointCoordinates( i, gridind, optargs );
    }
  }
  if( std::isinf(optval) ) {
    return;
  }

  if( std::isnan(optval) ) {
    error("all values on grid are nans");
  }
  // Set the value of the arguments at the optimum before we optimise just in case the optimisation fails
  for(unsigned j=0; j<optargs.size(); ++j) {
    getPntrToComponent(j)->set( optargs[j] );
  }

  getPntrToComponent(optargs.size())->set( optval );
  if( constant || cgtol<=0 ) {
    return;
  }

  // Keep the grid optimum if interpolation or its line search is undefined.
  // Successful refinements still use the same conjugate-gradient algorithm.
  std::vector<double> optder( gval->getRank() );
  try {
    ConjugateGradient<FindGridOptimum> myminimiser( this );
    int code = myminimiser.minimise( cgtol, optargs, &FindGridOptimum::calculateValueAndDerivatives );
    if( code>0 ) {
      throw InterpolationFailure{};
    }
    double refined = calculateValueAndDerivatives( optargs, optder );
    for(unsigned j=0; j<optargs.size(); ++j) {
      getPntrToComponent(j)->set( optargs[j] );
    }
    getPntrToComponent(optargs.size())->set( domin ? refined : -refined );
  } catch( const InterpolationFailure& ) {
    warning("could not refine optimum for function on input grid; returning the best grid point");
  }
}

}
}
