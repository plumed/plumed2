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
#include "GridFile.h"
#include "IFile.h"
#include "OFile.h"
#include "Exception.h"

namespace PLMD {

GridFileWriter::GridFileWriter(OFile& file, const GridLattice& grid, const std::vector<std::string>& variables, const std::string& function,
                               Style filestyle, bool writeDerivatives, const std::string& format):
  ofile(file),
  lattice(grid),
  names(variables),
  funcname(function),
  style(filestyle),
  derivatives(writeDerivatives),
  fmt(format),
  gmin(grid.getMin()),
  gmax(grid.getMax()),
  indices(grid.getDimension()),
  x(grid.getDimension()) {
  const unsigned dim=lattice.getDimension();
  plumed_assert( names.size()==dim );
  for(unsigned i=0; i<dim; ++i) {
    minnames.push_back("min_" + names[i]);
    maxnames.push_back("max_" + names[i]);
    nbinsnames.push_back("nbins_" + names[i]);
    periodicnames.push_back("periodic_" + names[i]);
    dernames.push_back( style==Style::points ? "der_" + names[i] : "d" + funcname + "_" + names[i] );
    const unsigned npoints=lattice.getNumberOfPointsAlong()[i];
    nbins.push_back( static_cast<int>( style==Style::bins && !lattice.isPeriodic(i) ? npoints-1 : npoints ) );
    ofile.addConstantField(minnames[i]);
    ofile.addConstantField(maxnames[i]);
    ofile.addConstantField(nbinsnames[i]);
    ofile.addConstantField(periodicnames[i]);
  }
}

void GridFileWriter::write(GridLattice::index_t index, double value, const double* der) {
  const unsigned dim=lattice.getDimension();
  lattice.getIndices(index,indices.data(),dim);
  lattice.getPoint(indices.data(),dim,x.data(),dim);
  // an empty line between blocks (for gnuplot): as GridBase and DUMPGRID always did
  const bool newblock = style==Style::points ? (dim>1 && indices[dim-2]==0) : (dim==2 && indices[0]==0);
  if(index>0 && newblock) {
    ofile.printf("\n");
  }
  for(unsigned j=0; j<dim; ++j) {
    ofile.printField(minnames[j], gmin[j]);
    ofile.printField(maxnames[j], gmax[j]);
    ofile.printField(nbinsnames[j], nbins[j]);
    ofile.printField(periodicnames[j], lattice.isPeriodic(j) ? "true" : "false");
  }
  ofile.fmtField(fmt);
  for(unsigned j=0; j<dim; ++j) {
    ofile.printField(names[j],x[j]);
  }
  ofile.printField(funcname,value);
  if(derivatives) {
    for(unsigned j=0; j<dim; ++j) {
      ofile.printField(dernames[j],der[j]);
    }
  }
  ofile.printField();
}

GridFileReader::GridFileReader(IFile& file, const std::string& function, const std::vector<std::string>& variables):
  ifile(file),
  funcname(function),
  names(variables) {
  std::vector<std::string> fieldnames;
  ifile.scanFieldList( fieldnames );
  if( !ifile.FieldExist( funcname ) ) {
    std::string fields;
    for(const auto & f : fieldnames) {
      fields += " " + f;
    }
    plumed_merror("there is no column labelled " + funcname + " in the grid file " + ifile.getPath() + " (its columns are:" + fields + "). "
                  "The column is named after the label of the action that wrote the grid: check that the action has the same label");
  }
  if( names.empty() ) {
    // the variables of the header, in its order
    for(const auto & f : fieldnames) {
      if( f.compare(0,4,"min_")==0 && f.size()>4 ) {
        names.push_back( f.substr(4) );
      }
    }
    if( names.empty() ) {
      plumed_merror("the grid file " + ifile.getPath() + " has no min_ field in its header: it is not a grid file on a lattice");
    }
  }
  const unsigned dim=names.size();
  // the style, from the names of the derivatives
  unsigned nder=0, ndfunc=0;
  for(unsigned i=0; i<dim; ++i) {
    if( ifile.FieldExist( "der_" + names[i] ) ) {
      nder++;
    }
    if( ifile.FieldExist( "d" + funcname + "_" + names[i] ) ) {
      ndfunc++;
    }
  }
  if( nder==dim ) {
    style=GridFileWriter::Style::points;
    derivatives=true;
  } else if( ndfunc==dim ) {
    style=GridFileWriter::Style::bins;
    derivatives=true;
  } else if( nder==0 && ndfunc==0 ) {
    style=GridFileWriter::Style::points;
    derivatives=false;
  } else {
    plumed_merror("the grid file " + ifile.getPath() + " has the derivatives of only some of its variables "
                  "(columns der_x or d" + funcname + "_x are needed for all the variables x)");
  }
  for(unsigned i=0; i<dim; ++i) {
    dernames.push_back( style==GridFileWriter::Style::points ? "der_" + names[i] : "d" + funcname + "_" + names[i] );
  }
  gmin.resize(dim);
  gmax.resize(dim);
  bins.resize(dim);
  pbc.resize(dim);
  for(unsigned i=0; i<dim; ++i) {
    std::string pstring;
    int nb=0;
    ifile.scanField( "min_" + names[i], gmin[i] );
    ifile.scanField( "max_" + names[i], gmax[i] );
    ifile.scanField( "periodic_" + names[i], pstring );
    ifile.scanField( "nbins_" + names[i], nb );
    if( pstring=="true" ) {
      pbc[i]=true;
    } else if( pstring=="false" ) {
      pbc[i]=false;
    } else {
      plumed_merror("do not understand periodicity of " + names[i] + " in the grid file " + ifile.getPath() + ": " + pstring);
    }
    // the points style gives the number of points: one more than the bins for a variable that is not periodic
    const int nbinsfile = (style==GridFileWriter::Style::points && !pbc[i]) ? nb-1 : nb;
    if( nbinsfile<1 ) {
      plumed_merror("invalid number of bins of " + names[i] + " in the grid file " + ifile.getPath());
    }
    bins[i]=nbinsfile;
  }
}

bool GridFileReader::next(std::vector<double>& x, double& value, std::vector<double>& der) {
  if( !ifile.scanField(funcname,value) ) {
    return false;
  }
  const unsigned dim=names.size();
  x.resize(dim);
  for(unsigned i=0; i<dim; ++i) {
    ifile.scanField(names[i],x[i]);
    ifile.scanField( "min_" + names[i], sdummy );
    ifile.scanField( "max_" + names[i], sdummy );
    ifile.scanField( "nbins_" + names[i], idummy );
    ifile.scanField( "periodic_" + names[i], sdummy );
  }
  if( derivatives ) {
    der.resize(dim);
    for(unsigned i=0; i<dim; ++i) {
      ifile.scanField( dernames[i], der[i] );
    }
  }
  ifile.scanField();
  return true;
}

}
