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
#ifndef __PLUMED_core_CommandWords_h
#define __PLUMED_core_CommandWords_h
// PLUMED_HEADER_ONLY

#include <string>
#include <string_view>

namespace PLMD {
namespace commandWords {

// MD commands use literal spaces. Tabs, braces and other characters are part of words.
inline std::string_view next(std::string_view& command) {
  const auto start=command.find_first_not_of(' ');
  if(start==std::string_view::npos) {
    command= {};
    return {};
  }
  command.remove_prefix(start);
  const auto end=command.find(' ');
  const auto word=command.substr(0,end);
  command.remove_prefix(word.size());
  return word;
}

// Forwarded commands historically contain one space between words.
inline std::string normalize(std::string_view command) {
  std::string result(next(command));
  for(auto word=next(command); !word.empty(); word=next(command)) {
    result+=' ';
    result+=word;
  }
  return result;
}

}
}
#endif
