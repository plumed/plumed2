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
#ifndef __PLUMED_tools_HostDevice_h
#define __PLUMED_tools_HostDevice_h

/// Marks a function that is also compiled for the GPU by nvcc and hipcc.
/// Other compilers see nothing: nvc++ (OpenACC) generates by itself the device version
/// of the inline functions and of the templates that are called from a compute region.
/// These functions should only use plain data: no exceptions, virtual functions or containers.
#if defined(__CUDACC__) || defined(__HIPCC__)
#define PLUMED_HOST_DEVICE __host__ __device__
#else
#define PLUMED_HOST_DEVICE
#endif

#endif
