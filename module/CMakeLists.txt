## -----------------------------------------------------------------------------
##
## SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
## Copyright (C) 2012 - 2026 by the deal.II authors
##
## This file is part of the deal.II library.
##
## Detailed license information governing the source code and contributions
## can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
##
## -----------------------------------------------------------------------------



#
# Set up the C++20 module "dealii".
#
# We do not compile a separate library for the module. Instead, the
# library is compiled once, the usual way from the files in the source/
# directory. The module consists of a single interface unit that includes
# all of our header files in a linkage specification:
#
#   export module dealii;
#   extern "C++" {
#   #include <deal.II/...>
#   }
#
# Declarations in a linkage specification are attached to the global
# module, which implies that they have the same symbol names
# irrespective of whether they are made available via an #include
# directive or via "import dealii;". Consequently, a project that imports
# the module links against the very same library as a project that uses
# the header files.
#
# We add the interface unit to the library targets so that the (almost
# empty) object file of the interface unit, which defines the module
# initializer function, ends up in the library as well.
#

if(DEAL_II_WITH_CXX20_MODULE)
  message(STATUS "Setting up the C++20 module")

  # First version with proper module support
  cmake_minimum_required(VERSION 3.28)

  if(CMAKE_CXX_STANDARD LESS 20)
    message(FATAL_ERROR
      "\nBuilding the C++20 module requires C++20 or newer, but the C++ "
      "standard is set to C++${CMAKE_CXX_STANDARD}. Configure with "
      "-DCMAKE_CXX_STANDARD=20 (or newer), or disable the module with "
      "-DDEAL_II_WITH_CXX20_MODULE=OFF.\n"
      )
  endif()

  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    message(WARNING
      "\nGCC (tested up to version 16.2) is able to compile the module "
      "interface unit of the C++20 module, but fails to import it again "
      "with the error message \"recursive lazy load\". Downstream projects "
      "will not be able to use \"import dealii;\" until this is fixed in "
      "the compiler.\n"
      )
  endif()

  #
  # The script used below is written in Python. Ensure that we have it
  # available.
  #

  find_package (Python3 COMPONENTS Interpreter)
  if (NOT Python3_FOUND)
    message(FATAL_ERROR
      "To build a C++20 module, you need to have the Python3 interpreter available"
      )
  endif()

  #
  # Create deal.II/macros.h:
  #
  # Modules cannot export macros. So we need to still provide a way to
  # export the macros that are part of deal.II, which includes
  # specifically the configuration stuff in config.h and the exception
  # stuff in exception_macros.h, along with macros we have cloned from
  # external libraries.
  #
  # To make things easier for users, we combine all of these into a
  # file deal.II/macros.h that downstream projects can include in
  # addition to importing the module.
  #

  set(_dealii_macros_header "${CMAKE_CURRENT_BINARY_DIR}/../include/deal.II/macros.h")
  add_custom_command(
    OUTPUT ${_dealii_macros_header}
    DEPENDS
      "${CMAKE_CURRENT_BINARY_DIR}/../include/deal.II/base/config.h"
      "${CMAKE_CURRENT_BINARY_DIR}/../include/deal.II/base/revision.h"
      "${CMAKE_CURRENT_SOURCE_DIR}/../include/deal.II/base/exception_macros.h"
      "${CMAKE_CURRENT_SOURCE_DIR}/include/deal.II/boost_macros.h"
      "${CMAKE_CURRENT_SOURCE_DIR}/include/deal.II/petsc_macros.h"
    COMMAND
      ${CMAKE_COMMAND}
      ARGS -E cat
      "${CMAKE_CURRENT_BINARY_DIR}/../include/deal.II/base/config.h"
      "${CMAKE_CURRENT_BINARY_DIR}/../include/deal.II/base/revision.h"
      "${CMAKE_CURRENT_SOURCE_DIR}/../include/deal.II/base/exception_macros.h"
      "${CMAKE_CURRENT_SOURCE_DIR}/include/deal.II/boost_macros.h"
      "${CMAKE_CURRENT_SOURCE_DIR}/include/deal.II/petsc_macros.h"
      ">"
      "${_dealii_macros_header}"
    )
  add_custom_target(build_macros_header DEPENDS ${_dealii_macros_header})

  #
  # Generate the module interface unit:
  #
  # We query the list of all header files from the DEAL_II_HEADER_FILES
  # property (which includes everything we picked up from the include/
  # directory, but not config.h which resided in the build directory). The
  # script selects all headers that declare something in namespace dealii
  # and collects the external headers they depend on.
  #

  set(_module_interface_unit "${CMAKE_CURRENT_BINARY_DIR}/dealii.ccm")
  set(_script
    "${CMAKE_SOURCE_DIR}/contrib/utilities/build_module_interface_unit.py"
    )
  get_property(_header_files GLOBAL PROPERTY DEAL_II_HEADER_FILES)

  add_custom_command(
    OUTPUT ${_module_interface_unit}
    DEPENDS ${_header_files} ${_script}
    COMMAND ${Python3_EXECUTABLE}
    ARGS ${_script} ${_module_interface_unit} ${_header_files}
    COMMENT "Generating module interface unit dealii.ccm"
    )

  #
  # The library targets are defined in the source/ subdirectory. A custom
  # command is only run on behalf of a target in the same directory, so we
  # have to define a custom target here that the library targets can
  # depend on.
  #
  add_custom_target(build_module_interface_unit
    DEPENDS ${_module_interface_unit} ${_dealii_macros_header}
    )

  foreach(build ${DEAL_II_BUILD_TYPES})
    string(TOLOWER ${build} build_lowercase)
    set(_target ${DEAL_II_TARGET_NAME}_${build_lowercase})

    #
    # Set the DEAL_II_BUILDING_CXX20_MODULE preprocessor variable for a
    # small number of cases where we need to work around things that work
    # differently when a header is part of the module interface unit. The
    # library targets themselves only compile the interface units (all
    # other source files are compiled in object targets), so this does not
    # affect the rest of the library.
    #
    target_compile_definitions(${_target}
      PRIVATE "DEAL_II_BUILDING_CXX20_MODULE"
      )

    #
    # Work around GCC 16 bugs: duplicate ABI compatibility aliases
    # ("conflicts with a previous mangle") and broken lazy loading of
    # compiled module interfaces.
    #
    if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
      target_compile_options(${_target}
        PRIVATE "-fabi-compat-version=0" "-fno-module-lazy"
        )
    endif()

    target_sources(${_target}
      PUBLIC
      FILE_SET module_interface_units
      TYPE CXX_MODULES
      FILES ${_module_interface_unit}
      BASE_DIRS "${CMAKE_CURRENT_BINARY_DIR}"
      )
    # Work around an issue with CMake 3.28.3 ... 4.0.3 (and possible later) where the
    # export() logic loses one of the BASE_DIRS. Thus, record the following
    # file separately
    target_sources(${_target}
      PUBLIC
      FILE_SET external_module_interface_units
      TYPE CXX_MODULES
      FILES "${CMAKE_CURRENT_SOURCE_DIR}/std.ccm"
      BASE_DIRS "${CMAKE_CURRENT_SOURCE_DIR}"
      )

    target_sources(${_target}
      PUBLIC
      FILE_SET module_headers
      TYPE HEADERS
      FILES ${_dealii_macros_header}
      BASE_DIRS ${CMAKE_CURRENT_BINARY_DIR}/../include/
      )

    # Ensure that the interface unit and the macro header are in place
    add_dependencies(${_target} build_module_interface_unit)
  endforeach()

  message(STATUS "Setting up the C++20 module - Done")
endif()
