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
#ifndef __PLUMED_colvar_ColvarShortcut_h
#define __PLUMED_colvar_ColvarShortcut_h

#include "core/ActionShortcut.h"

namespace PLMD {
namespace colvar {

template <class T>
class ColvarShortcut : public ActionShortcut {
public:
  static void registerKeywords(Keywords&);
  explicit ColvarShortcut(const ActionOptions&);
};

template <class T>
void ColvarShortcut<T>::registerKeywords(Keywords& keys ) {
  T::registerKeywords( keys );
  keys.remove("NO_ACTION_LOG");
  for (auto& key : keys.getKeys()) {
    if( keys.style( key, "atoms" ) ) {
      keys.reset_style( key, "numbered" );
    }
  }
  keys.addActionNameSuffix("_SCALAR");
  keys.addActionNameSuffix("_VECTOR");
  //GPU related settings
  keys.addFlag("USEGPU",false,"run this calculation on the GPU");
  keys.addLinkInDocForFlag("USEGPU","module_gpu_openacc.md");
  keys.addActionNameSuffix("_VECTORACC");
}

template <class T>
ColvarShortcut<T>::ColvarShortcut(const ActionOptions&ao):
  Action(ao),
  ActionShortcut(ao) {
  bool scalar=true;
  // with USEGPU the vector is computed by the GPU version (provided by the gpu_openacc module)
  bool usegpuFLAG=false;
  parseFlag("USEGPU",usegpuFLAG);
  const std::string vector=getName() + "_VECTOR" + (usegpuFLAG ? "ACC " : " ");
  if( getName()=="MASS" || getName()=="CHARGE" || getName()=="POSITION" ) {
    std::string inpt;
    parse("ATOMS",inpt);
    if( inpt.length()>0 ) {
      readInputLine( getShortcutLabel() + ": " + vector + "ATOMS=" + inpt + " " + convertInputLineToString() );
      scalar=false;
    }
  }
  if( scalar ) {
    for (auto& key : keywords.getKeys()) {
      if( keywords.style( key, "atoms" ) ) {
        std::string inpt;
        parseNumbered( key, 1, inpt );
        if( inpt.length()>0 ) {
          readInputLine( getShortcutLabel() + ": " + vector + key + "1=" + inpt + " " + convertInputLineToString() );
          scalar=false;
          break;
        }
      }
    }
  }
  if( scalar ) {
    if( usegpuFLAG ) {
      log.printf("  USEGPU is ignored: a single %s is computed on the CPU\n",getName().c_str());
    }
    readInputLine( getShortcutLabel() + ": " + getName() + "_SCALAR " + convertInputLineToString() );
  }
}

}
}
#endif
