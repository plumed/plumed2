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
#ifndef __PLUMED_tools_GromacsTopology_h
#define __PLUMED_tools_GromacsTopology_h

#include <exception>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace PLMD {

/// \ingroup TOOLBOX
/// The non-bonded parameters and the atom types of a GROMACS topology.
///
/// The topology must be the one written by `gmx grompp -pp processed.top`, where the
/// #include and the other preprocessor directives have been expanded. Read:
/// - [ defaults ]: the function type (only 1, Lennard-Jones) and the combination rule (1, 2 or 3);
/// - [ atomtypes ]: the parameters of each atom type (c6 and c12 with the combination rule 1, sigma and epsilon with 2 and 3);
/// - [ nonbond_params ]: the parameters of the pairs of types that do not follow the combination rule;
/// - [ moleculetype ] and [ atoms ]: the atoms of each molecule;
/// - [ molecules ]: the molecules of the system, in order.
/// The other sections are ignored. The parameters are in GROMACS units (nm and kJ/mol).
class GromacsTopology {
public:
/// An error in the topology file, with a message for the user (the file name and the line)
  class Error : public std::exception {
    std::string msg;
  public:
    template<typename T>
    Error& operator<<(const T& t) {
      std::ostringstream o;
      o<<t;
      msg+=o.str();
      return *this;
    }
    const char* what() const noexcept override {
      return msg.c_str();
    }
  };
  struct Atom {
    std::string type;
    std::string name;
    std::string residueName;
    int residueNumber=0;
    double charge=0.0;
  };
private:
  struct AtomType {
    double v=0.0; ///< c6 (combination rule 1) or sigma (2 and 3)
    double w=0.0; ///< c12 (combination rule 1) or epsilon (2 and 3)
  };
  std::string filename;
  int nbfunc=0;
  int combinationRule=0;
  std::map<std::string,AtomType> atomTypes;
/// the pairs of types with their own parameters, with the names in alphabetical order
  std::map<std::pair<std::string,std::string>,AtomType> pairTypes;
  std::map<std::string,std::vector<Atom>> moleculeTypes;
  std::vector<Atom> atoms;
/// c6 and c12 from the two parameters of the file (c6 and c12, or sigma and epsilon)
  void toC6C12(const AtomType& p,double& c6,double& c12) const;
public:
/// Read a processed topology: it throws a GromacsTopology::Error (with the file name and the line) if something is wrong
  void read(const std::string& filename);
  const std::string& getFileName() const {
    return filename;
  }
  int getCombinationRule() const {
    return combinationRule;
  }
/// The atoms of the system, in order
  const std::vector<Atom>& getAtoms() const {
    return atoms;
  }
/// The number of atom types defined in [ atomtypes ]
  unsigned getNumberOfAtomTypes() const {
    return atomTypes.size();
  }
/// c6 and c12 of a pair of atom types (kJ/mol nm^6 and kJ/mol nm^12), with [ nonbond_params ] or the combination rule
  void getLennardJones(const std::string& typeA,const std::string& typeB,double& c6,double& c12) const;
};

}

#endif
