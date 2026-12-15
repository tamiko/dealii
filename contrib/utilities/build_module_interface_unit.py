#!/usr/bin/python3

## -----------------------------------------------------------------------------
##
## SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
## Copyright (C) 2026 by the deal.II authors
##
## This file is part of the deal.II library.
##
## Detailed license information governing the source code and contributions
## can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
##
## -----------------------------------------------------------------------------

# Given a list of deal.II header files, create the (single) module
# interface unit that defines the C++20 module 'dealii'.
#
# Call this script via
#   python3 contrib/utilities/build_module_interface_unit.py \
#       output.ccm <list of header files>
#
# The generated interface unit has the following structure:
#
#   module;
#   #include <deal.II/macros.h>
#   [... #include directives for all external headers ...]
#
#   export module dealii;
#   export import dealii.external.std;
#
#   #define DEAL_II_NAMESPACE_OPEN export namespace dealii {
#
#   extern "C++"
#   {
#   [... #include directives for all deal.II headers ...]
#   }
#
# The important point is that all declarations of the library are part
# of a linkage specification (the 'extern "C++"' block). Such declarations
# are attached to the global module rather than to the named module
# 'dealii'. This implies that they have exactly the same (mangled) symbol
# names as when a translation unit uses the header files via #include
# directives. Consequently, we only have to compile the library once,
# namely the usual way without any module support, and can use it either
# via header files or via 'import dealii;'.
#
# All external header files have to be included in the global module
# fragment, i.e., before the 'export module dealii;' declaration. Because
# of their include guards the corresponding #include directives in our
# own headers are then without effect. We collect the external #include
# directives from all header files and retain the preprocessor
# conditionals that surround them.

import re
import sys

output_file = sys.argv[1]
header_files = sorted(sys.argv[2:])

assert output_file, "No output file name given."
assert header_files, "No header files given."

match_dealii_header = re.compile(r".*/include/(deal\.II/.*\.h)$")
match_namespace_open = re.compile(r"^ *DEAL_II_NAMESPACE_OPEN\b", re.MULTILINE)

match_directive = re.compile(r"^\s*#\s*(\w+)\s*(.*?)\s*$")
match_include = re.compile(r'^\s*#\s*include\s*([<"])([^>"]+)[>"]')

conditional_open = ("if", "ifdef", "ifndef")
conditional_else = ("elif", "else", "elifdef", "elifndef")
conditional_close = ("endif",)


# Read a file and return its preprocessor directives as a list of
# (keyword, text) tuples. Directives that span multiple lines via line
# continuation are joined.
def read_directives(file_name):
    with open(file_name, "r") as input:
        lines = input.read().split("\n")

    directives = []
    n = 0
    while n < len(lines):
        line = lines[n]
        n += 1
        if not line.lstrip().startswith("#"):
            continue
        while line.endswith("\\") and n < len(lines):
            line = line[:-1] + " " + lines[n].strip()
            n += 1
        m = match_directive.match(line)
        if m:
            directives.append((m.group(1), line.strip()))
    return directives


# Remove the include guard of a header file from the list of directives.
# We must not repeat the include guard in the global module fragment
# because this would prevent the header from being included later on.
def remove_include_guard(directives, file_name):
    if (
        len(directives) >= 3
        and directives[0][0] == "ifndef"
        and directives[1][0] == "define"
        and directives[-1][0] == "endif"
        and directives[0][1].split()[-1] == directives[1][1].split()[-1]
    ):
        return directives[2:-1]
    raise RuntimeError(
        f"The file {file_name} does not have an include guard that "
        "follows the expected convention."
    )


# Reduce a list of directives to the #include directives for external
# header files and the preprocessor conditionals surrounding them.
def collect_external_includes(directives):
    result = []
    for keyword, text in directives:
        if keyword == "include":
            m = match_include.match(text)
            # Skip everything that is not a plain #include directive for
            # an external header.
            if not m or m.group(1) != "<" or m.group(2).startswith("deal.II/"):
                continue
            result.append((keyword, "#include <" + m.group(2) + ">"))
        elif keyword in conditional_open + conditional_else + conditional_close:
            result.append((keyword, re.sub(r"^#\s*", "#", text)))

    # Now repeatedly remove all conditional blocks that do not contain an
    # #include directive.
    changed = True
    while changed:
        changed = False
        n = 0
        while n + 1 < len(result):
            this, next = result[n][0], result[n + 1][0]
            if this in conditional_open and next in conditional_close:
                # "#if / #endif": remove both
                del result[n : n + 2]
                changed = True
                n = max(n - 1, 0)
            elif this in conditional_else and next in conditional_close:
                # "#else / #endif": remove the #else branch
                del result[n]
                changed = True
                n = max(n - 1, 0)
            else:
                n += 1
    return result


# Pretty print a list of directives with the usual indentation.
def format_directives(directives):
    lines = []
    depth = 0
    for keyword, text in directives:
        if keyword in conditional_close:
            depth -= 1
        indentation = depth - 1 if keyword in conditional_else else depth
        lines.append("#" + "  " * indentation + text[1:])
        if keyword in conditional_open:
            depth += 1
    assert depth == 0, "Unbalanced preprocessor conditionals."
    return lines


global_module_fragment = []
dealii_includes = []

for header_file in header_files:
    m = match_dealii_header.match(header_file)
    assert m, f"The file {header_file} is not a deal.II header file."
    header = m.group(1)

    with open(header_file, "r") as input:
        declares_something = match_namespace_open.search(input.read())

    # Only header files that declare something in namespace dealii become
    # part of the module. This excludes headers that only define macros,
    # and headers that only exist for backward compatibility.
    if not declares_something:
        continue

    dealii_includes.append("#include <" + header + ">")

    directives = remove_include_guard(read_directives(header_file), header_file)
    external_includes = collect_external_includes(directives)
    if external_includes:
        global_module_fragment.append("")
        global_module_fragment.append("// " + header + ":")
        global_module_fragment.extend(format_directives(external_includes))


with open(output_file, "w") as output:
    output.write(
        """// This file has been generated by
// contrib/utilities/build_module_interface_unit.py. Do not edit.

module;

#include <deal.II/macros.h>
"""
    )
    output.write("\n".join(global_module_fragment))
    output.write(
        """

export module dealii;

// Make the standard library visible to importers of the module. This is
// necessary because name lookup in a template that is instantiated by
// an importer only considers declarations that are visible to the
// importer.
export import dealii.external.std;

// We include our header files after the module declaration on purpose.
// Clang warns about every single #include directive in that case.
#ifdef __clang__
#  pragma clang diagnostic ignored "-Winclude-angled-in-module-purview"
#endif

// Export everything that is declared in namespace dealii:
#undef DEAL_II_NAMESPACE_OPEN
#define DEAL_II_NAMESPACE_OPEN export namespace dealii {

// Attach all declarations to the global module so that the symbol names
// are the same as when using the header files directly:
extern "C++"
{
"""
    )
    output.write("\n".join(dealii_includes))
    output.write("\n} // extern \"C++\"\n")
