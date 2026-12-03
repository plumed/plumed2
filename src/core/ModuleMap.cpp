/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2024-2024 The plumed team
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
#include "ModuleMap.h"

namespace PLMD {
const std::multimap<std::string,std::string> & getModuleMap() {
  static const std::multimap<std::string,std::string> actionToModule= {
#define MODULE_ACTION(name,module) {name,module},
#define MODULE_COMMAND(name,module)
#include "ModuleMap.inc"
#undef MODULE_COMMAND
#undef MODULE_ACTION
  };
  return actionToModule;
}
const std::multimap<std::string,std::string> & getCommandModuleMap() {
  static const std::multimap<std::string,std::string> commandToModule= {
#define MODULE_ACTION(name,module)
#define MODULE_COMMAND(name,module) {name,module},
#include "ModuleMap.inc"
#undef MODULE_COMMAND
#undef MODULE_ACTION
  };
  return commandToModule;
}
} // namespace PLMD
