/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Copyright (c) 2024 The METATOMIC-PLUMED team
(see the PEOPLE-METATOMIC file at the root of this folder for a list of names)

See https://docs.metatensor.org/metatomic/ for more information about the
metatomic package that this module allows you to call from PLUMED.

This file is part of METATOMIC-PLUMED module.

The METATOMIC-PLUMED module is free software: you can redistribute it and/or modify
it under the terms of the GNU Lesser General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

The METATOMIC-PLUMED module is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU Lesser General Public License for more details.

You should have received a copy of the GNU Lesser General Public License
along with the METATOMIC-PLUMED module. If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#ifndef __PLUMED_metatomic_vesin_h
#define __PLUMED_metatomic_vesin_h
/*INDENT-OFF*/


#include <cstddef>
#include <cstdint>
#include <string>

// clang-format off
#if defined(VESIN_SHARED)
    #if defined(VESIN_EXPORTS)
        #if defined(__clang__) || defined(__GNUC__) || defined(__GNUG__)
            #define VESIN_API __attribute__((visibility("default")))
        #elif defined(_MSC_VER)
            #define VESIN_API __declspec(dllexport)
        #else
            #define VESIN_API
        #endif
    #else
        #if defined(__clang__) || defined(__GNUC__) || defined(__GNUG__)
            #define VESIN_API __attribute__((visibility("default")))
        #elif defined(_MSC_VER)
            #define VESIN_API __declspec(dllimport)
        #else
            #define VESIN_API
        #endif
    #endif
#else
    #define VESIN_API
#endif
// clang-format on

#ifdef __cplusplus
namespace PLMD {
namespace metatomic {
namespace vesin {
extern "C" {
#endif

/// Algorithm to use for neighbor list construction
enum VesinAlgorithm {
    /// Automatically select algorithm based on system characteristics (number
    /// of points, size of the box, …), this is the default and recommended
    /// option.
    VesinAutoAlgorithm = 0,
    /// Brute-force O(n^2) algorithm, this requires minimum image convention in
    /// CUDA, and is not available on CPU.
    VesinBruteForce = 1,
    /// Cell list algorithm with O(n) scaling
    VesinCellList = 2,
};

/// Options for a neighbor list calculation
struct VesinOptions {
    /// Spherical cutoff, only pairs below this cutoff will be included
    double cutoff;
    /// Should the returned neighbor list be a full list (include both `i -> j`
    /// and `j -> i` pairs) or a half list (include only `i -> j`)?
    bool full;
    /// Should the neighbor list be sorted? If `true`, the returned pairs will
    /// be sorted by the first point index (`i`). The order of the second point
    /// index (`j`) and shifts in the list of pairs is unspecified.
    bool sorted;
    /// Which algorithm to use for the calculation
    VesinAlgorithm algorithm;

    /// Should the returned `VesinNeighborList` contain `shifts`?
    bool return_shifts;
    /// Should the returned `VesinNeighborList` contain `distances`?
    bool return_distances;
    /// Should the returned `VesinNeighborList` contain `vector`?
    bool return_vectors;
};

/// Device on which the data can be
enum VesinDeviceKind {
    /// Unknown device, used for default initialization and to indicate no
    /// allocated data.
    VesinUnknownDevice = 0,
    /// CPU device
    VesinCPU = 1,
    // CUDA device
    VesinCUDA = 2,
};

/// Represents a device on which data can be allocated.
///
/// This structure combines the device type (CPU or CUDA) with an optional
/// device index. For CPU allocations, `device_id` is always 0. For CUDA
/// allocations, `device_id` specifies which GPU to use (e.g., 0, 1, 2).
///
/// Example usage:
/// ```c
/// VesinDevice cpu { VesinCPU, 0 };
/// VesinDevice gpu0 { VesinCUDA, 0 };
/// VesinDevice gpu1 { VesinCUDA, 1 };
/// ```
struct VesinDevice {
    /// Type of the device
    // Callers initialize this aggregate; neighbor-list defaults use VesinUnknownDevice.
    // cppcheck-suppress uninitMemberVarNoCtor
    VesinDeviceKind type;
    /// Device index (0 for CPU, GPU index for CUDA)
    int device_id = 0;
};

/// The actual neighbor list
///
/// This is organized as a list of pairs, where each pair can contain the
/// following data:
///
/// - indices of the points in the pair;
/// - distance between points in the pair, accounting for periodic boundary
///   conditions;
/// - vector between points in the pair, accounting for periodic boundary
///   conditions;
/// - periodic shift that created the pair. This is only relevant when using
///   periodic boundary conditions, and contains the number of bounding box we
///   need to cross to create the pair. If the positions of the points are `r_i`
///   and `r_j`, the bounding box is described by a matrix of three vectors `H`,
///   and the periodic shift is `S`, the distance vector for a given pair will
///   be given by `r_ij = r_j - r_i + S @ H`.
///
/// Under periodic boundary conditions, two atoms can be part of multiple pairs,
/// each pair having a different periodic shift.
struct VESIN_API VesinNeighborList {
#ifdef __cplusplus
    VesinNeighborList():
        length(0),
        device({VesinUnknownDevice, 0}),
        pairs(nullptr),
        shifts(nullptr),
        distances(nullptr),
        vectors(nullptr) {}
#endif

    /// Number of pairs in this neighbor list
    size_t length;
    /// Device used for the data allocations
    VesinDevice device;
    /// Array of pairs (storing the indices of the first and second point in the
    /// pair), containing `length` elements.
    size_t (*pairs)[2];
    /// Array of box shifts, one for each `pair`. This is only set if
    /// `options.return_pairs` was `true` during the calculation.
    int32_t (*shifts)[3];
    /// Array of pair distance (i.e. distance between the two points), one for
    /// each pair. This is only set if `options.return_distances` was `true`
    /// during the calculation.
    double* distances;
    /// Array of pair vector (i.e. vector between the two points), one for
    /// each pair. This is only set if `options.return_vector` was `true`
    /// during the calculation.
    double (*vectors)[3];

    /// Private pointer used to hold additional internal data
    void* opaque = nullptr;

    // TODO: custom memory allocators?
};

/// Free all allocated memory inside a `VesinNeighborList`, according the it's
/// `device`.
void VESIN_API vesin_free(struct VesinNeighborList* neighbors);

#ifdef __cplusplus
} // extern "C"
#endif

/// Compute a neighbor list.
///
/// The data is returned in a `VesinNeighborList`. For an initial call, the
/// `VesinNeighborList` should be zero-initialized (or default-initalized in
/// C++). The `VesinNeighborList` can be re-used across calls to this functions
/// to re-use memory allocations, and once it is no longer needed, users should
/// call `vesin_free` to release the corresponding memory.
///
/// @param points positions of all points in the system;
/// @param n_points number of elements in the `points` array
/// @param box bounding box for the system. If the system is non-periodic,
///     this is ignored. This should contain the three vectors of the bounding
///     box, one vector per row of the matrix.
/// @param periodic is the system using periodic boundary conditions? This
//      should be an array of three booleans, one for each dimension.
/// @param device device where the `points` and `box` data is allocated.
/// @param options options for the calculation
/// @param neighbors non-NULL pointer to `VesinNeighborList` that will be used
///     to store the computed list of neighbors.
/// This PLUMED adaptation uses a distinct symbol because the upstream C API
/// returns a pointer to thread-local storage instead of accepting a string.
/// @param error_message Non-NULL pointer to caller-owned error storage.
///     PLUMED uses a string here instead of the upstream thread-local buffer.
///     Independent calls must supply independent strings.
int VESIN_API plumed_vesin_neighbors(
    const double (*points)[3],
    size_t n_points,
    const double box[3][3],
    const bool periodic[3],
    VesinDevice device,
    struct VesinOptions options,
    struct VesinNeighborList* neighbors,
    std::string* error_message
);

#ifdef __cplusplus

} // namespace vesin
} // namespace metatomic
} // namespace PLMD

#endif

#endif
