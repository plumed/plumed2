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
#ifndef __PLUMED_core_GenericMolInfo_h
#define __PLUMED_core_GenericMolInfo_h

#include "ActionSetup.h"
#include "ActionPilot.h"
#include "ActionAtomistic.h"
#include "ActionAnyorder.h"
#include "tools/Exception.h"
#include "tools/ForwardDecl.h"
#include "tools/Subprocess.h"
#include <memory>
#include <map>

namespace PLMD {

class PDB;
class GromacsTopology;

class GenericMolInfo :
  public ActionAnyorder,
  public ActionPilot,
  public ActionAtomistic {
private:
  ForwardDecl<PDB> pdb_fwd;
/// A pdb file containing the topology
  PDB& pdb=*pdb_fwd;
/// The type of molecule in the pdb
  std::string mytype;
/// The name of the reference pdb file
  std::string reference;
/// The backbone that was read in from the pdb file
  std::vector< std::vector<AtomNumber> > read_backbone;
/// Python interpreter is enabled
  bool enablePythonInterpreter=false;
/// Python command
  std::string pythonCmd;
/// Selector subprocess
  std::unique_ptr<Subprocess> selector;
/// Track is selector is running
/// Needed on Get_rank()>0
  bool selector_running=false;
/// Structure in pdb file is whole
  bool iswhole_;
/// The force-field topology (TOPOLOGY), if any
  std::unique_ptr<GromacsTopology> topology;
public:
  ~GenericMolInfo();
  void calculate() override {}
  void apply() override {}
  static void registerKeywords( Keywords& keys );
  static std::map<std::string,std::string> getSpecialKeywords();
  explicit GenericMolInfo(const ActionOptions&ao);
  void getBackbone( std::vector<std::string>& resstrings, const std::string& fortype, std::vector< std::vector<AtomNumber> >& backbone );
  std::string getAtomName(AtomNumber a)const;
  bool checkForAtom(AtomNumber a)const;
  int getResidueNumber(AtomNumber a)const;
  std::string getChainID(AtomNumber a)const;
  Vector getPosition(AtomNumber a)const;
  bool isWhole() const;
/// Read-only structure metadata, including insertion codes and TER boundaries.
  const PDB& getPDB() const {
    return pdb;
  }
  unsigned getPDBsize()const ;
/// The force-field topology given with TOPOLOGY, or nullptr
  const GromacsTopology* getTopology() const {
    return topology.get();
  }
  std::string getResidueName(AtomNumber a)const;
  void interpretSymbol( const std::string& symbol, std::vector<AtomNumber>& atoms );
/// Calculate is used to kill the python interpreter.
/// We do this in order to avoid possible interference or slowing down of the simulation
/// due to the extra subprocess.
  void prepare() override;
};

}

#endif
