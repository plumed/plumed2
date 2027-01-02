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
#ifndef __PLUMED_core_ModuleLoader_h
#define __PLUMED_core_ModuleLoader_h

#include <string>
#include <memory>
#include <vector>

namespace PLMD {
class DLLoader;
struct ModuleLoaderContextData;

/// Kernel-local discovery and activation of separately installed modules.
/// Native dependencies are loaded by the system loader. Each caller retains
/// its own handles, so explicit activation does not leak to other objects.
class ModuleLoader {
public:
  /// Retain automatic modules while a kernel client is alive. Declare this
  /// before its actions and DLLoader so it releases the shared handles last.
  /// Construction failures then release the lifetime just like normal teardown.
  class Lifetime {
  public:
    Lifetime();
    ~Lifetime();
    Lifetime(const Lifetime&)=delete;
    Lifetime& operator=(const Lifetime&)=delete;
  };
  class Context {
    std::unique_ptr<ModuleLoaderContextData> data;
    const ModuleLoaderContextData* previous;
    Context(const DLLoader& loader,DLLoader* borrowed);
  public:
    explicit Context(const DLLoader& loader);
    struct BorrowLoader {};
    /// The borrowed loader must outlive the context.
    Context(DLLoader& loader,BorrowLoader);
    /// Return the active context's borrowed loader, if any.
    static DLLoader* loader();
    static bool hasImages();
    ~Context();
    Context(const Context&)=delete;
    Context& operator=(const Context&)=delete;
  };
  static void inheritContext(DLLoader& loader);
  /// The caller must hold a Lifetime until its loader and dependent objects die.
  static void autoload(DLLoader& loader);
  static bool onDemand();
  /// Resolve an action through installed extensions at the point of use.
  static bool loadAction(const std::string& action, DLLoader& loader);
  static bool loadCommand(const std::string& command, DLLoader& loader);
  static void load(const std::string& name, DLLoader& loader);
  static bool available(const std::string& name, const DLLoader& loader);
  /// Path to a visible extension's shared library, if it has one.
  static std::string libraryPath(const std::string& name, const DLLoader& loader);
  /// Registered module names, without activating their libraries.
  static std::vector<std::string> installedModules();
  static std::vector<std::string> modules(const DLLoader& loader);
  /// Base native features plus features compiled into visible loaded modules.
  static std::vector<std::string> features(const DLLoader& loader, const std::string& module="");
};
}
#endif
