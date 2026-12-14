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
#ifndef __PLUMED_tools_GridFile_h
#define __PLUMED_tools_GridFile_h

#include "GridLattice.h"
#include <string>
#include <vector>

namespace PLMD {

class IFile;
class OFile;

/**
Grid files.

A grid file has a column for each variable, one for the function and, possibly, one for each derivative of the
function, and its header gives the range of each variable x: `#! SET min_x`, `max_x`, `nbins_x` and `periodic_x`.
There are two styles, which differ in the meaning of `nbins_x` and in the names of the derivatives:
- points: written by the grids of METAD, PBMETAD, sum_hills, ves... (GridBase): `nbins_x` is the number of points
  (one more than the number of bins for a variable that is not periodic) and the derivatives are `der_x`;
- bins: written by DUMPGRID: `nbins_x` is the number of bins and the derivatives are `d<function>_x`.
GridFileWriter writes either; GridFileReader reads both, and recognises the style from the derivatives (a file
without derivatives is of the points style, as only GridBase writes them).
*/
class GridFileWriter {
public:
  enum class Style {points, bins};
private:
  OFile& ofile;
  const GridLattice& lattice;
  std::vector<std::string> names;
  std::string funcname;
  Style style;
  bool derivatives;
  std::string fmt;
  std::vector<std::string> minnames, maxnames, nbinsnames, periodicnames, dernames;
  std::vector<std::string> gmin, gmax;
  std::vector<int> nbins;
  std::vector<unsigned> indices;
  std::vector<double> x;
public:
/// names: the names of the variables (columns); funcname: the name of the function; derivatives: write the
/// derivatives; fmt: the format of the numbers. Writes the header fields.
  GridFileWriter(OFile& ofile, const GridLattice& lattice, const std::vector<std::string>& names, const std::string& funcname,
                 Style style, bool derivatives, const std::string& fmt);
/// Write the point with this index of the lattice, with its value and derivatives (ignored if not written).
/// The points are written in increasing order of index, with an empty line between blocks for gnuplot.
  void write(GridLattice::index_t index, double value, const double* der);
};

class GridFileReader {
  IFile& ifile;
  std::string funcname;
  std::vector<std::string> names, dernames;
  std::vector<std::string> gmin, gmax;
  std::vector<unsigned> bins;
  std::vector<bool> pbc;
  GridFileWriter::Style style=GridFileWriter::Style::points;
  bool derivatives=false;
/// for the fields of the header on every line
  std::string sdummy;
  int idummy=0;
public:
/// Read the header of a grid file with the function funcname. names: the columns of the variables; if empty, the
/// variables of the header, in its order (one min_x for each variable x).
  GridFileReader(IFile& ifile, const std::string& funcname, const std::vector<std::string>& names= {});
  const std::vector<std::string>& getNames() const {
    return names;
  }
/// minimum and maximum of each variable, as in the file
  const std::vector<std::string>& getMin() const {
    return gmin;
  }
  const std::vector<std::string>& getMax() const {
    return gmax;
  }
/// number of bins of each variable (whatever the style of the file)
  const std::vector<unsigned>& getBins() const {
    return bins;
  }
  const std::vector<bool>& getIsPeriodic() const {
    return pbc;
  }
  bool hasDerivatives() const {
    return derivatives;
  }
  GridFileWriter::Style getStyle() const {
    return style;
  }
/// Read the next point: its coordinates, value and derivatives (unchanged if the file has none). False at the end.
  bool next(std::vector<double>& x, double& value, std::vector<double>& der);
};

}

#endif
