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
#ifndef __PLUMED_tools_H5TableBackend_h
#define __PLUMED_tools_H5TableBackend_h
// PLUMED_HEADER_ONLY

#include "H5Table.h"
#include "core/RegisterBase.h"

namespace PLMD {
namespace h5table {

constexpr unsigned long long tarRecord=512;
unsigned tarChecksum(const char* header);
bool validTarHeader(const char* header,unsigned long long& size);

struct WriterBackend {
  virtual ~WriterBackend() = default;
  virtual void addRow(const std::vector<Field>& fields,const std::vector<Field>& constants) = 0;
  virtual void flush() = 0;
};

struct ReaderBackend {
  virtual ~ReaderBackend() = default;
  virtual bool getline(std::string& line) = 0;
};

struct BackendOperations {
  std::unique_ptr<WriterBackend> (*writer)(const std::string&,bool,std::size_t);
  std::unique_ptr<ReaderBackend> (*reader)(const std::string&);
  void (*copy)(const std::string&,const std::string&,std::size_t);
  unsigned long long (*trimArchive)(const std::string&,double,const std::string&,bool&,bool&);
};

class BackendRegistration {
  RegisterBase<BackendOperations>::ID id;
public:
  explicit BackendRegistration(const BackendOperations& operations);
  ~BackendRegistration();
  BackendRegistration(const BackendRegistration&)=delete;
  BackendRegistration& operator=(const BackendRegistration&)=delete;
};
}

}

#endif
