#!/usr/bin/env python3
"""Regenerate the single-source Fortran MPIW provider from PLUMED's MPIW ABI."""

import argparse
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
MPIW = HERE.parents[1] / "src" / "mpiwrap"

LOGICAL_ARGUMENTS = {"flag", "high", "reorder"}
IN_PLACE = {
    "MPI_Allgather": "sendbuf",
    "MPI_Allgatherv": "sendbuf",
    "MPI_Allreduce": "sendbuf",
    "MPI_Alltoall": "sendbuf",
    "MPI_Alltoallv": "sendbuf",
    "MPI_Gather": "sendbuf",
    "MPI_Gatherv": "sendbuf",
    "MPI_Reduce": "sendbuf",
    "MPI_Reduce_scatter": "sendbuf",
    "MPI_Scan": "sendbuf",
    "MPI_Scatter": "recvbuf",
    "MPI_Scatterv": "recvbuf",
}
SOME_COMPLETIONS = {"MPI_Waitsome", "MPI_Testsome"}


def wrap_lines(lines):
    for line in lines:
        if len(line) <= 120:
            yield line
            continue
        indent = " " * (len(line) - len(line.lstrip()) + 4)
        while len(line) > 120:
            split = line.rfind(", ", 0, 115)
            if split == -1:
                split = max(line.rfind(" .and. ", 0, 115), line.rfind(" .or. ", 0, 115))
                if split == -1:
                    raise ValueError(f"line too long: {line}")
                yield line[:split] + " &"
                line = indent + line[split + 1 :]
            else:
                yield line[: split + 1] + " &"
                line = indent + line[split + 2 :]
        yield line


def call_mpi(name, args, choices, indent="    "):
    if not choices:
        yield f"{indent}call {name}({', '.join([*args, 'ierr'])})"
        return
    i, options = choices[0]
    for j, (test, value) in enumerate(options):
        yield f"{indent}{'if' if j == 0 else 'else if'} ({test}) then"
        changed = args.copy()
        changed[i] = value
        yield from call_mpi(name, changed, choices[1:], indent + "  ")
    yield f"{indent}else"
    yield from call_mpi(name, args, choices[1:], indent + "  ")
    yield f"{indent}end if"


def array_shape(name, extent):
    if "comm_size" in extent:
        return "peers"
    if extent == "ndims(comm)":
        return "dimensions"
    if extent.startswith("indx["):
        return "edge_count"
    if extent == "n * 3":
        return "3, max(0, n)"
    if re.fullmatch(r"\w+( capacity)?", extent):
        return f"max(0, {extent.split()[0]})"
    raise ValueError(f"{name} has an unrecognized array extent: {extent}")


def array_sizes(name, arguments):
    extents = [arg.get("extent", "") for arg in arguments]
    declarations, setup = [], []
    if any("comm_size" in extent for extent in extents):
        declarations.append("    integer :: peers")
        role = "root" if name in {"MPI_Gatherv", "MPI_Scatterv"} else "MPI_UNDEFINED"
        # Reduce_scatter distributes the result over the local group.
        sizing_call = (
            "MPI_Comm_size(comm, peers, ierr)"
            if name == "MPI_Reduce_scatter"
            else f"count_collective_peers(comm, {role}, peers, ierr)"
        )
        setup += [
            f"    call {sizing_call}",
            "    if (ierr /= MPI_SUCCESS) then",
            "      call store_error(output, ierr)",
            "      return",
            "    end if",
        ]
    if "ndims(comm)" in extents or name == "MPI_Cart_get":
        declarations.append("    integer :: dimensions")
        setup += [
            "    call MPI_Cartdim_get(comm, dimensions, ierr)",
            "    if (ierr /= MPI_SUCCESS) then",
            "      call store_error(output, ierr)",
            "      return",
            "    end if",
        ]
    if any(extent.startswith("indx[") for extent in extents):
        declarations.append("    integer :: edge_count")
    return declarations, setup


def output_condition(name, argument):
    if name == "MPI_Testall" and argument["name"] == "array_of_statuses":
        return "statuses_available"
    return " .or. ".join(
        f"ierr == {code}"
        for code in ("MPI_SUCCESS", *argument.get("valid_on_error_codes", ()))
    )


def wrap_function(function):
    name = function["name"]
    arguments = function["arguments"]
    names = [arg["name"] for arg in arguments]
    addresses = {arg: f"{arg}_address" for arg in names}
    transport = ", ".join([*addresses.values(), "output"])
    lines = [
        f"  subroutine wrap_{name}({transport}) bind(C)",
        f"    type(c_ptr), value :: {transport}",
    ]
    if name == "MPI_Comm_f2c":
        return lines + [
            "    integer(c_int32_t), pointer :: comm",
            "    type(MPI_Comm), target :: handle",
            "    call c_f_pointer(comm_address, comm)",
            "    handle%MPI_VAL = comm",
            "    call copy(output, c_loc(handle), c_sizeof(handle))",
            "  end subroutine",
            "",
        ]
    if function["return_type"] == "double":
        return lines + [
            "    real(c_double), pointer :: seconds",
            "    call c_f_pointer(output, seconds)",
            f"    seconds = real({name}(), c_double)",
            "  end subroutine",
            "",
        ]
    lines += ["    integer :: ierr"]
    declarations, size_setup = array_sizes(name, arguments)
    lines += declarations
    before, array_setup, completion, after, mpi_args, choices = [], [], [], [], [], []
    if name in SOME_COMPLETIONS:
        before.append("    outcount = MPI_UNDEFINED")
    if name == "MPI_Testall":
        lines += ["    logical :: statuses_available"]
        before.append("    flag = .false.")
        completion += [
            "    statuses_available = ierr == MPI_ERR_IN_STATUS",
            "    if (ierr == MPI_SUCCESS) statuses_available = flag",
        ]
    for arg in arguments:
        field = arg["name"]
        addr = addresses[field]
        category = arg["conversion"]
        datatype = arg["c_type"].partition(" *")[0]
        direction = arg["direction"]
        mpi_args.append(field)
        if category in ("opaque_handle_value", "handle_ref", "status"):
            datatype = datatype.removeprefix("const ")
            lines.append(f"    type({datatype}), target :: {field}")
            if direction in ("in", "inout"):
                before.append(
                    f"    call copy(c_loc({field}), {addr}, c_sizeof({field}))"
                )
            if direction in ("out", "inout"):
                code = f"call copy({addr}, c_loc({field}), c_sizeof({field}))"
                condition = output_condition(name, arg)
                if category == "status":
                    choices.append(
                        (
                            len(mpi_args) - 1,
                            [(f".not. c_associated({addr})", "MPI_STATUS_IGNORE")],
                        )
                    )
                    condition += f" .and. c_associated({addr})"
                    if name in {"MPI_Test", "MPI_Iprobe", "MPI_Testany"}:
                        code = f"if (flag) {code}"
                after += [f"    if ({condition}) then", f"      {code}", "    end if"]
        elif category in ("scalar_value", "scalar_ref"):
            logical = field in LOGICAL_ARGUMENTS
            lines.append(f"    {'logical' if logical else 'integer'} :: {field}")
            lines.append(f"    integer(c_int32_t), pointer :: {field}_c")
            before.append(f"    call c_f_pointer({addr}, {field}_c)")
            if direction in ("in", "inout"):
                expression = f"{field}_c /= 0" if logical else f"{field}_c"
                before.append(f"    {field} = {expression}")
            if direction in ("out", "inout"):
                value = (
                    f"merge(1_c_int32_t, 0_c_int32_t, {field})"
                    if logical
                    else f"int({field}, c_int32_t)"
                )
                condition = output_condition(name, arg)
                after.append(f"    if ({condition}) then")
                if field == "indx" and name in {"MPI_Waitany", "MPI_Testany"}:
                    after.append(
                        f"      if ({field} /= MPI_UNDEFINED) {field} = {field} - 1"
                    )
                after += [f"      {field}_c = {value}", "    end if"]
        elif category == "buffer":
            lines.append(
                f"    character(kind=c_char), pointer, asynchronous :: {field}"
            )
            lines.append(f"    character(kind=c_char), target :: {field}_ignored")
            before.append(f"    call borrow_buffer({addr}, {field}, {field}_ignored)")
            options = []
            if IN_PLACE.get(name) == field:
                options.append(
                    (f"c_associated({addr}, c_loc(in_place))", "MPI_IN_PLACE")
                )
            if name != "MPI_Buffer_attach":
                options.append((f"c_associated({addr}, c_loc(bottom))", "MPI_BOTTOM"))
                choices.append((len(mpi_args) - 1, options))
        elif category in {"array", "integer_array"}:
            extent = arg["extent"]
            shape = array_shape(name, extent)
            logical = field in {"periods", "remain_dims"}
            rank = "(:,:)" if field == "ranges" else "(:)"
            lines.append(f"    integer, pointer :: {field}{rank}")
            if logical:
                lines.append(f"    logical, allocatable :: {field}_logical(:)")
                mpi_args[-1] = f"{field}_logical"
            if extent.startswith("indx["):
                array_setup += [
                    "    edge_count = 0",
                    "    if (nnodes > 0) edge_count = max(0, indx(nnodes))",
                ]
            if rank == "(:)":
                array_setup.append(
                    f"    call borrow_integers({addr}, {field}, {shape})"
                )
            else:
                array_setup += [
                    "    if (n > 0) then",
                    f"      call c_f_pointer({addr}, {field}, [{shape}])",
                    "    else",
                    f"      {field} => empty_ranges",
                    "    end if",
                ]
            if logical:
                array_setup.append(f"    allocate({field}_logical({shape}))")
                if direction == "in":
                    array_setup.append(f"    {field}_logical(:) = {field} /= 0")
                else:
                    after += [
                        "    if (ierr == MPI_SUCCESS) then",
                        f"      {field}(:dimensions) = merge(1, 0, {field}_logical(:dimensions))",
                        "    end if",
                    ]
            if category == "integer_array":
                if name not in SOME_COMPLETIONS or field != "array_of_indices":
                    raise ValueError(
                        f"{name} has an unrecognized integer array: {field}"
                    )
                after += [
                    f"    if ({output_condition(name, arg)}) then",
                    f"      if (outcount > 0) {field}(:outcount) = {field}(:outcount) - 1",
                    "    end if",
                ]
        elif category in {"handle_array", "status_array"}:
            count = arg["extent"].split()[0]
            datatype = "MPI_Request" if category == "handle_array" else "MPI_Status"
            lines.append(f"    type({datatype}), target, allocatable :: {field}(:)")
            array_setup.append(f"    allocate({field}(max(0, {count})))")
            condition = output_condition(name, arg)
            length = count
            if category == "handle_array":
                # Size a scalar element so the copy also works with compilers
                # that reject C_SIZEOF on an allocatable array.
                array_setup += [
                    f"    if ({count} > 0) call copy(c_loc({field}(1)), {addr}, c_sizeof({field}(1)) * int({count}, c_size_t))"
                ]
            else:
                if arg.get("valid_on_error_codes"):
                    # Start with initialized storage even if the MPI binding omits error outputs.
                    array_setup += [
                        f"    if ({count} > 0 .and. c_associated({addr})) then",
                        f"      call copy(c_loc({field}(1)), {addr}, c_sizeof({field}(1)) * int({count}, c_size_t))",
                        f"      {field}%MPI_ERROR = MPI_ERR_OTHER",
                        "    end if",
                    ]
                choices.append(
                    (
                        len(mpi_args) - 1,
                        [(f".not. c_associated({addr})", "MPI_STATUSES_IGNORE")],
                    )
                )
                condition = f"({condition}) .and. c_associated({addr})"
                if name in SOME_COMPLETIONS:
                    length = "outcount"
            after += [
                f"    if ({condition}) then",
                f"      if ({length} > 0) call copy({addr}, c_loc({field}(1)), c_sizeof({field}(1)) * int({length}, c_size_t))",
                "    end if",
            ]
        elif category == "char_buffer":
            limit = (
                "MPI_MAX_ERROR_STRING"
                if name == "MPI_Error_string"
                else "MPI_MAX_PROCESSOR_NAME"
            )
            lines += [
                f"    character(len={limit}) :: {field}",
                f"    character(kind=c_char), pointer :: {field}_c(:)",
                "    integer :: i",
            ]
            after += [
                "    if (ierr == MPI_SUCCESS) then",
                f"      call c_f_pointer({addr}, {field}_c, [resultlen + 1])",
                "      do i = 1, resultlen",
                f"        {field}_c(i) = {field}(i:i)",
                "      end do",
                f"      {field}_c(resultlen + 1) = c_null_char",
                "    end if",
            ]
        elif category == "pointer_storage":
            lines.append(f"    type(c_ptr), pointer :: {field}")
            before.append(f"    call c_f_pointer({addr}, {field})")
        else:
            raise ValueError(f"Unsupported {name} argument: {arg}")
    return [
        *lines,
        *before,
        *size_setup,
        *array_setup,
        *call_mpi(name, mpi_args, choices),
        *completion,
        *after,
        "    call store_error(output, ierr)",
        "  end subroutine",
        "",
    ]


def wrap_constant(constant):
    name = constant["standard_api_name"]
    category = constant["class"]
    if category in ("compile_time_integer", "provider_integer"):
        declaration, expression = "integer(c_int32_t)", f"int({name}, c_int32_t)"
        mold = "0_c_int32_t"
    elif category == "provider_handle":
        declaration, expression = f"type({constant['native_type']})", name
        mold = name
    elif category.endswith("sentinel"):
        declaration = "type(c_ptr)"
        expression = {
            "MPI_IN_PLACE": "c_loc(in_place)",
            "MPI_BOTTOM": "c_loc(bottom)",
        }.get(name, "c_null_ptr")
        mold = "c_null_ptr"
    else:
        raise ValueError(f"Unsupported constant: {constant}")
    return [
        f"  subroutine value_{name}(output) bind(C)",
        "    type(c_ptr), value :: output",
        f"    {declaration}, target :: value",
        f"    value = {expression}",
        "    call copy(output, c_loc(value), c_sizeof(value))",
        "  end subroutine",
        "",
    ], f"int(c_sizeof({mold}), c_int64_t)"


def render():
    if (
        "PLUMED_MPIW_PROVIDER_ABI_MAJOR UINT32_C(3)"
        not in (MPIW / "provider-abi.h.in").read_text()
    ):
        raise ValueError("the Fortran descriptor mirrors MPIW provider ABI major 3")
    signatures = {
        name: (int(identifier, 16), int(version), int(arity))
        for name, identifier, version, arity in re.findall(
            r"^\s*PLUMED_MPIW_NATIVE_FUNCTION\((MPI_\w+), (0x[0-9a-f]+), (\d+), (\d+)\)",
            (MPIW / "mpiwrap.cpp").read_text(),
            re.MULTILINE,
        )
    }
    manifest = {
        item["name"]: item
        for item in json.loads((MPIW / "argument-metadata.json").read_text())[
            "functions"
        ]
    }
    functions = [
        name
        for name, item in manifest.items()
        if item.get("native_adapter") == "implemented"
    ]
    constants = [
        item
        for item in json.loads((MPIW / "constant-metadata.json").read_text())[
            "constants"
        ]
        if item.get("native_adapter") == "implemented"
    ]
    callbacks, register_functions, register_values = [], [], []
    for i, name in enumerate(functions, 1):
        identifier, version, arity = signatures[name]
        if identifier >= 2**31:
            identifier -= 2**32
        if arity != len(manifest[name]["arguments"]):
            raise ValueError(f"{name} transport arity changed")
        callbacks += wrap_function(manifest[name])
        register_functions += [
            f"    functions({i}) = function_entry(function_size, c_loc(function_names({i})(1:1)), &",
            f"        {identifier}_c_int32_t, {version}_c_int32_t, {arity}_c_int32_t, c_funloc(wrap_{name}))",
        ]
    for i, constant in enumerate(constants, 1):
        name = constant["standard_api_name"]
        callback, size = wrap_constant(constant)
        callbacks += callback
        register_values += [
            f"    accessors({i}) = c_funloc(value_{name})",
            f"    values({i}) = metadata_entry(metadata_size, 7_c_int32_t, 0_c_int32_t, &",
            f"        c_loc(value_names({i})(1:1)), funptr_size, {size}, c_loc(accessors({i})))",
        ]

    def names(values):
        return ", &\n".join(f"      '{value}'//c_null_char" for value in values)

    substitutions = {
        "FUNCTION_COUNT": str(len(functions)),
        "VALUE_COUNT": str(len(constants)),
        "FUNCTION_NAMES": names(functions),
        "VALUE_NAMES": names(
            f"value:{item['standard_api_name']}" for item in constants
        ),
        "REGISTER_FUNCTIONS": "\n".join(register_functions),
        "REGISTER_VALUES": "\n".join(register_values),
        "CALLBACKS": "\n".join(callbacks),
    }
    source = (HERE / "fortran_provider.f90.in").read_text()
    rendered = re.sub(r"@([A-Z_]+)@", lambda m: substitutions[m[1]], source)
    helpers = (HERE / "plumed_mpiw_legacy.f90.in").read_text()
    return "\n".join(wrap_lines(rendered.splitlines())) + "\n\n" + helpers


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--with-procedural-interface",
        action="store_true",
        help="bundle the typed PLUMED module and the optional provider in a .F90 file",
    )
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    source = render()
    if args.with_procedural_interface:
        interface = (HERE.parent / "plumed.f90").read_text()
        source = (
            f"{interface}\n#if defined(MPI) && defined(PLUMED_MPIW_FORTRAN)\n"
            f"{source}"
            "#else\n"
            "! CMake scans module declarations in inactive preprocessor branches.\n"
            "module plumed_mpiw_abi\nend module plumed_mpiw_abi\n"
            "module plumed_mpiw_provider\nend module plumed_mpiw_provider\n"
            "module plumed_mpiw_legacy\nend module plumed_mpiw_legacy\n"
            "#endif\n"
        )
    args.output.write_text(source)


if __name__ == "__main__":
    main()
