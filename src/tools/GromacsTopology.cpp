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
#include "GromacsTopology.h"
#include "Exception.h"
#include "FileTools.h"
#include "Tools.h"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <memory>

namespace PLMD {

namespace {

/// The words of a line, without the comment after ';'
std::vector<std::string> topologyWords(std::string line) {
  const auto comment=line.find(';');
  if(comment!=std::string::npos) {
    line.erase(comment);
  }
  return Tools::getWords(line," \t\r\n");
}

/// The name of a section from a line "[ name ]", or an empty string
std::string sectionName(const std::string& line) {
  const auto open=line.find('[');
  const auto close=line.find(']');
  if(open==std::string::npos || close==std::string::npos || close<open) {
    return "";
  }
  auto words=Tools::getWords(line.substr(open+1,close-open-1)," \t");
  if(words.size()!=1) {
    return "";
  }
  return words[0];
}

}

void GromacsTopology::read(const std::string& name) {
  filename=name;
  FILE* fp=fopenUTF8(filename,"r");
  if(!fp) {
    throw Error() << "cannot open the topology file " << filename;
  }
  auto deleter=[](FILE* f) {
    std::fclose(f);
  };
  std::unique_ptr<FILE,decltype(deleter)> fpDeleter(fp,deleter);

  std::string section;
  std::string molecule; // the current [ moleculetype ]
  bool moleculeName=false; // true when the next line of [ moleculetype ] has its name
  std::vector<std::pair<std::string,int>> molecules;
  unsigned lineNumber=0;
  std::string line;
  std::string buffer(1024,'\0');
  auto where=[&]() {
    return "in the topology file "+filename+", line "+std::to_string(lineNumber)+": ";
  };
  auto toDouble=[&](const std::string& s) {
    double d;
    if(!(Tools::convertNoexcept(s,d))) {
      throw Error() << where() << "cannot read the number " << s;
    }
    return d;
  };
  auto toInt=[&](const std::string& s) {
    int i;
    if(!(Tools::convertNoexcept(s,i))) {
      throw Error() << where() << "cannot read the integer " << s;
    }
    return i;
  };
  bool more=true;
  while(more) {
    // read a full line, joining the lines ending with a backslash
    line.clear();
    bool complete=false;
    while(!complete) {
      if(!std::fgets(&buffer[0],buffer.size(),fp)) {
        more=false;
        break;
      }
      line+=buffer.c_str();
      if(!line.empty() && line.back()=='\n') {
        lineNumber++;
        line.pop_back();
        if(!line.empty() && line.back()=='\r') {
          line.pop_back();
        }
        if(!line.empty() && line.back()=='\\') {
          line.pop_back();
        } else {
          complete=true;
        }
      }
    }
    if(!more && line.empty()) {
      break;
    }
    if(!complete) {
      lineNumber++; // a last line without newline
    }
    const auto first=line.find_first_not_of(" \t");
    if(first==std::string::npos) {
      continue;
    }
    if(line[first]=='#') {
      throw Error() << where() << "preprocessor directive " << line.substr(first)
                    << ": use the topology processed by gmx grompp -pp, where the #include files are expanded";
    }
    if(line[first]=='[') {
      section=sectionName(line);
      if(!(!section.empty())) {
        throw Error() << where() << "cannot read the name of the section in " << line;
      }
      if(section=="moleculetype") {
        moleculeName=true;
      }
      if(section=="atoms") {
        if(!(!molecule.empty())) {
          throw Error() << where() << "[ atoms ] outside a [ moleculetype ]";
        }
      }
      continue;
    }
    const auto w=topologyWords(line);
    if(w.empty()) {
      continue;
    }
    if(section=="defaults") {
      if(!(w.size()>=2)) {
        throw Error() << where() << "[ defaults ] should have at least the function type and the combination rule";
      }
      nbfunc=toInt(w[0]);
      combinationRule=toInt(w[1]);
      if(!(nbfunc==1)) {
        throw Error() << where() << "only the Lennard-Jones function type (1) is supported, not " << nbfunc;
      }
      if(!(combinationRule>=1 && combinationRule<=3)) {
        throw Error() << where() << "the combination rule should be 1, 2 or 3, not " << combinationRule;
      }
    } else if(section=="atomtypes") {
      // name [bonded type] [atomic number] mass charge ptype V W: the particle type is the third field from the end
      const auto n=w.size();
      if(!(n>=6 && w[n-3].size()==1 && std::isalpha(static_cast<unsigned char>(w[n-3][0]))))
        throw Error()
            << where() << "cannot read the atom type in " << line;
      AtomType t;
      t.v=toDouble(w[n-2]);
      t.w=toDouble(w[n-1]);
      atomTypes[w[0]]=t;
    } else if(section=="nonbond_params") {
      if(!(w.size()>=5)) {
        throw Error() << where() << "[ nonbond_params ] should have two atom types, the function type and two parameters";
      }
      if(!(toInt(w[2])==1)) {
        throw Error() << where() << "only the Lennard-Jones function type (1) is supported in [ nonbond_params ]";
      }
      AtomType t;
      t.v=toDouble(w[3]);
      t.w=toDouble(w[4]);
      pairTypes[std::minmax(w[0],w[1])]=t;
    } else if(section=="moleculetype") {
      if(moleculeName) {
        molecule=w[0];
        if(!(moleculeTypes.count(molecule)==0)) {
          throw Error() << where() << "the molecule type " << molecule << " is defined twice";
        }
        moleculeTypes[molecule];
        moleculeName=false;
      }
    } else if(section=="atoms") {
      if(!(w.size()>=5)) {
        throw Error() << where() << "an atom should have at least the number, the type, the residue number, the residue name and the atom name";
      }
      auto & mol=moleculeTypes[molecule];
      if(!(toInt(w[0])==static_cast<int>(mol.size())+1)) {
        throw Error() << where() << "the atoms of the molecule type " << molecule << " should be numbered 1, 2, 3...";
      }
      Atom a;
      a.type=w[1];
      a.residueNumber=toInt(w[2]);
      a.residueName=w[3];
      a.name=w[4];
      if(w.size()>=7) {
        a.charge=toDouble(w[6]);
      }
      mol.push_back(a);
    } else if(section=="molecules") {
      if(!(w.size()>=2)) {
        throw Error() << where() << "[ molecules ] should have the name of the molecule type and the number of molecules";
      }
      const int count=toInt(w[1]);
      if(!(count>=0)) {
        throw Error() << where() << "the number of molecules should not be negative";
      }
      if(!(moleculeTypes.count(w[0])>0)) {
        throw Error() << where() << "the molecule type " << w[0] << " is not defined";
      }
      molecules.emplace_back(w[0],count);
    }
  }

  if(!(nbfunc!=0)) {
    throw Error() << "the topology file " << filename << " has no [ defaults ] section";
  }
  if(!(!molecules.empty())) {
    throw Error() << "the topology file " << filename << " has no [ molecules ] section";
  }
  atoms.clear();
  for(const auto & m : molecules) {
    const auto & mol=moleculeTypes[m.first];
    for(int i=0; i<m.second; i++) {
      atoms.insert(atoms.end(),mol.begin(),mol.end());
    }
  }
  for(const auto & a : atoms) {
    if(!(atomTypes.count(a.type)>0)) {
      throw Error() << "in the topology file " << filename << ": the atom type " << a.type << " (atom " << a.name << " of residue " << a.residueName << ") is not defined in [ atomtypes ]";
    }
  }
}

void GromacsTopology::toC6C12(const AtomType& p,double& c6,double& c12) const {
  if(combinationRule==1) {
    c6=p.v;
    c12=p.w;
  } else {
    const double s6=p.v*p.v*p.v*p.v*p.v*p.v;
    // GROMACS uses negative sigma to select a purely repulsive interaction.
    c6=p.v<0.0 ? 0.0 : 4.0*p.w*s6;
    c12=4.0*p.w*s6*s6;
  }
}

void GromacsTopology::getLennardJones(const std::string& typeA,const std::string& typeB,double& c6,double& c12) const {
  const auto pair=pairTypes.find(std::minmax(typeA,typeB));
  if(pair!=pairTypes.end()) {
    toC6C12(pair->second,c6,c12);
    return;
  }
  const auto a=atomTypes.find(typeA);
  const auto b=atomTypes.find(typeB);
  if(!(a!=atomTypes.end() && b!=atomTypes.end())) {
    throw Error() << "unknown atom type " << typeA << " or " << typeB;
  }
  AtomType mixed;
  mixed.w=std::sqrt(a->second.w*b->second.w);
  if(combinationRule==1) {
    // Geometric mean of C6 and C12.
    mixed.v=std::sqrt(a->second.v*b->second.v);
  } else {
    // Mix the magnitudes, then propagate the repulsion-only flag from either type.
    const double sigmaA=std::abs(a->second.v);
    const double sigmaB=std::abs(b->second.v);
    mixed.v=combinationRule==2 ? 0.5*(sigmaA+sigmaB) : std::sqrt(sigmaA*sigmaB);
    if(a->second.v<0.0 || b->second.v<0.0) {
      mixed.v=-mixed.v;
    }
  }
  toC6C12(mixed,c6,c12);
}

}
