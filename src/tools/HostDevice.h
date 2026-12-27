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
/// Their definition must be in a header: there is no link step for the device code of the modules.
/// The constexpr functions do not need it: hipcc and nvcc (with the flags of PLUMED) compile them for the GPU too.
/// .ci/device-code.cu checks that the compilers accept the functions of the actions.
#if defined(__CUDACC__) || defined(__HIPCC__)
#define PLUMED_HOST_DEVICE __host__ __device__
#else
#define PLUMED_HOST_DEVICE
#endif

/// Defined if the compiler can generate code for a GPU: the definitions of the functions of the kernels must be visible
#if defined(_OPENACC) || defined(__CUDACC__) || defined(__HIPCC__)
#define PLUMED_DEVICE_COMPILER
#endif

/// Defined only while the code for the GPU is compiled: nvcc and hipcc compile each file twice, also for the host
/// (nvc++ compiles it once, and all its code counts as device code)
#if defined(_OPENACC) || defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
#define PLUMED_DEVICE_CODE
#endif

#endif
