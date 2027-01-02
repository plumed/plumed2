# DO NOT EDIT ./configure FILE
# One should edit configure.ac and the run autoconf in this
# directory. Also the resulting "configure" is stored on the git,
# so as to allow people not to install a recent autoconf on their
# system.
# If you modify configure.ac, remember to run
# autoconf and then commit both files to the git repository.
# Make sure that you are using the same autoconf version that is
# installed on GitHub Actions see `.github/workflows/ci.yml`
# and search for `autoconf`. Otherwise, our codecheck job
# on GitHub Actions will complain.

# we require a recent version
# notice that autoconf is not necessary on user's machine, but only
# if one has to update configure.ac
AC_PREREQ([2.69])
AC_INIT([PLUMED], [2])

AC_ARG_WITH([extension-base],
  AS_HELP_STRING([--with-extension-base=PREFIX_OR_EXECUTABLE], [build extensions only, against an installed exact-compatible base]))
AC_ARG_ENABLE([extension-modules],
  AS_HELP_STRING([--enable-extension-modules=LIST], [colon-separated extension modules (requires --with-extension-base)]))

plumed_usable_extension_python() {
  "$[]1" -c 'import sys; sys.exit(sys.version_info.major != 3 or sys.version_info.minor < 8)'
}

##################################################################
# In order to add m4 macros, put then in a m4 directory and include them here.
# E.g.:
# m4_include([./m4/m4_ax_openmp.m4])

##################################################################
# Here we define a few useful macros

# PLUMED_CONFIG_ENABLE(variablename,optionname,doc,default)
# notice that variablename and optionname are likely identical,
# they just need to be different with optionname contains a "-"
# (not allowed in shell variable names)
AC_DEFUN([PLUMED_CONFIG_ENABLE], [
m4_bpatsubst([$1],-,_)=
AC_ARG_ENABLE([$1],
  AS_HELP_STRING([--enable-$1], [enable $2, default: $3]),
  [case "${enableval}" in
             (yes) m4_bpatsubst([$1],-,_)=true ;;
             (no)  m4_bpatsubst([$1],-,_)=false ;;
             (*)   AC_MSG_ERROR([wrong argument to --enable-$1]) ;;
  esac],
  [case "$3" in
             (yes) m4_bpatsubst([$1],-,_)=true ;;
             (no)  m4_bpatsubst([$1],-,_)=false ;;
  esac]
)
])

# The last arguments describe the automatic choice and the explicit request.
AC_DEFUN([PLUMED_CONFIG_MODE], [
AC_ARG_ENABLE([$1],
  AS_HELP_STRING([--enable-$1@<:@=auto|yes|no@:>@],
    [$2 (default: auto, $3); ]m4_default([$4], [yes requires it])),
  [case "${enableval}" in
    (auto|yes|no) ;;
    (*) AC_MSG_ERROR([wrong argument to --enable-$1 (expected auto, yes, or no)]) ;;
  esac],
  [enable_[]m4_bpatsubst([$1], [-], [_])=auto])
])

AC_DEFUN([PLUMED_CONFIG_LIBRARY], [
PLUMED_CONFIG_MODE([$1], [search for $2], m4_default([$3], [when a selected module needs it]), [$4])
])

# Keep the existing boolean used by build checks while retaining the request.
AC_DEFUN([PLUMED_CONFIG_FEATURE], [
PLUMED_CONFIG_MODE([$1], [$2], [$3], [$4])
m4_bpatsubst([$1], [-], [_])=false
if test "$enable_[]m4_bpatsubst([$1], [-], [_])" != no; then
  m4_bpatsubst([$1], [-], [_])=true
fi
])

AC_DEFUN([PLUMED_REQUIRE_FEATURE], [
if test "$enable_[]m4_bpatsubst([$1], [-], [_])" = yes && ! { $2; }; then
  AC_MSG_ERROR([--enable-$1=yes $3. See config.log for probe details.])
fi
])

# Requires module_needs_feature, defined after reading the module requirements.
AC_DEFUN([PLUMED_SELECT_LIBRARY_PROBE], [
$1=false
if test "$enable_$1" = yes ||
   { test "$enable_$1" = auto && module_needs_feature $2; }; then
  $1=true
fi
])

AC_DEFUN([PLUMED_REQUIRE_LIBRARY], [
PLUMED_REQUIRE_FEATURE([$1], [test "$__PLUMED_HAS_$2" = yes], [requires a usable $3 installation])
])

# PLUMED_CHECK_CXXFLAG(flag)
# use it to check if a flag is available on this compiler
AC_DEFUN([PLUMED_CHECK_CXXFLAG], [
  save_CXXFLAGS="$CXXFLAGS"
  CXXFLAGS="$CXXFLAGS $1"
  AC_MSG_CHECKING([whether $CXX accepts $1])
  AC_COMPILE_IFELSE([AC_LANG_PROGRAM([])],
    [
      AC_LINK_IFELSE([AC_LANG_PROGRAM([])],
        [AC_MSG_RESULT([yes])],
        [AC_MSG_RESULT([not linking]); CXXFLAGS="$save_CXXFLAGS"
         $2])
    ],
    [AC_MSG_RESULT([no]); CXXFLAGS="$save_CXXFLAGS"
     $2]
  )
])

# PLUMED_CHECK_CFLAG(flag)
# use it to check if a flag is available on this compiler
AC_DEFUN([PLUMED_CHECK_CFLAG], [
  AC_LANG_PUSH(C)
  save_CFLAGS="$CFLAGS"
  CFLAGS="$CFLAGS $1"
  AC_MSG_CHECKING([whether $CC accepts $1])
  AC_COMPILE_IFELSE([AC_LANG_PROGRAM([])],
    [
      AC_LINK_IFELSE([AC_LANG_PROGRAM([])],
        [AC_MSG_RESULT([yes])],
        [AC_MSG_RESULT([not linking]); CCFLAGS="$save_CCFLAGS"])
    ],
    [AC_MSG_RESULT([no]); CCFLAGS="$save_CCFLAGS"]
  )
  AC_LANG_POP
])

# PLUMED_CHECK_LDFLAGS(flag)
# use it to check if a flag is available for linking
AC_DEFUN([PLUMED_CHECK_LDFLAGS], [
  save_LDFLAGS="$LDFLAGS"
  LDFLAGS="$LDFLAGS $1"
  AC_MSG_CHECKING([whether LDFLAGS can contain $1])
  AC_LINK_IFELSE([AC_LANG_PROGRAM([])],
    [AC_MSG_RESULT([yes])],
    [AC_MSG_RESULT([no]); LDFLAGS="$save_LDFLAGS"
     $2])
])

# PLUMED_SEARCH_LIBS(function,search-libs[,action-if-found][,action-if-not-found][,other-libraries])
# same as AC_SEARCH_LIBS, but does not try any library unless $libsearch=true
# Should be used instead of AC_SEARCH_LIBS in order to make --disable-libsearch work correctly
AC_DEFUN([PLUMED_SEARCH_LIBS], [
  if test "${libsearch}" = true ; then
    AC_SEARCH_LIBS([$1],[$2],[$3],[$4],[$5])
  else
    AC_SEARCH_LIBS([$1],[],[$3],[$4],[])
  fi
])

# PLUMED_CHECK_PACKAGE(header,function,define[,library,quiet])
# first we check if the header is present. if so, we check if the given function can be found.
# if it cannot be found and the fourth argument (library) has been supplied, we look for it
# in the library. finally, we set the define flag
AC_DEFUN([PLUMED_CHECK_PACKAGE], [
    found=ko
    $3=no
    AC_CHECK_HEADER( [$1],[
      PLUMED_SEARCH_LIBS([$2],[$4],[found=ok])
    ])
    if test $found = ok ; then
       AC_DEFINE([$3])
       $3=yes
    m4_ifblank([$5], [else
       AC_MSG_WARN([cannot enable $3])])
    fi
])

# PLUMED_CHECK_CXX_PACKAGE(name,program,define[,library,multiple_libraries,quiet])
# Similar to PLUMED_CHECK_PACKAGE but suitable for checking C++ libraries.
# Name is just a string used in the configure log
# program is a string containing a short C++ program that should compiled.
# If present and necessary, library is also linked.
# If multiple_libraries is true check the program using all the libraries specified in `library` rather than as alternatives one at a time.
# If quiet is set, report failure through the probe result without an additional warning.
AC_DEFUN([PLUMED_CHECK_CXX_PACKAGE], [
    found=ko
    $3=no
    if test "${libsearch}" = true ; then
      testlibs="$4"
    else
      testlibs=""
    fi
    save_LIBS="$LIBS"

    # check if multiple libraries are required simultaneously
    multiple="no"
    if test "$5" = "true"; then
      multiple="yes"
      all_LIBS=""
      for testlib in $testlibs;
      do
        all_LIBS="$all_LIBS -l$testlib"
      done
      testlibs=" " # to check only without libraries, and later with all together
    fi

    # check without libraries
    AC_MSG_CHECKING([$1 without extra libs])
    AC_LINK_IFELSE([AC_LANG_SOURCE([$2])],
          [found=ok]
          [AC_MSG_RESULT([yes])],
          [AC_MSG_RESULT([no])]
      )

    if test "$found" = "ko" ; then
      if test "$multiple" = "yes" ; then
        AC_MSG_CHECKING([$1 with $all_LIBS])
        LIBS="$all_LIBS $LIBS"
        AC_LINK_IFELSE([AC_LANG_SOURCE([$2])],
              [found=ok]
              [AC_MSG_RESULT([yes])],
              [AC_MSG_RESULT([no])]
          )
      else
        for testlib in $testlibs
        do
          AC_MSG_CHECKING([$1 with -l$testlib])
          LIBS="-l$testlib $LIBS"
          AC_LINK_IFELSE([AC_LANG_SOURCE([$2])],
                [found=ok]
                [AC_MSG_RESULT([yes])],
                [AC_MSG_RESULT([no])]
          )
          if test $found = ok ; then
            break
          fi
          LIBS="$save_LIBS"
        done
      fi
    fi

    if test $found = ok ; then
      AC_DEFINE([$3])
      $3=yes
    else
      m4_ifblank([$6], [AC_MSG_WARN([cannot enable $3])])
      LIBS="$save_LIBS"
    fi
])

# PLUMED_OPENMP
# redefinition of AC_OPENMP that proposes -qopenmp among the choices
# -qopenmp is tested first because intel compiler have deprecated -fopenmp
# the base is the AC_OPENMP defined in autoconf 2.69
AC_DEFUN([PLUMED_OPENMP],
[
  OPENMP_[]_AC_LANG_PREFIX[]FLAGS=
  if test "$enable_openmp" != no; then
    AC_CACHE_CHECK([for $[]_AC_CC[] option to support OpenMP],
      [ac_cv_prog_[]_AC_LANG_ABBREV[]_openmp],
      [AC_LINK_IFELSE([_AC_LANG_OPENMP],
	 [ac_cv_prog_[]_AC_LANG_ABBREV[]_openmp='none needed'],
	 [ac_cv_prog_[]_AC_LANG_ABBREV[]_openmp='unsupported'
	  dnl Try these flags:
	  dnl   GCC >= 4.2           -fopenmp
	  dnl   SunPRO C             -xopenmp
	  dnl   Intel C              -qopenmp, -openmp
	  dnl   SGI C, PGI C         -mp
	  dnl   Tru64 Compaq C       -omp
	  dnl   IBM C (AIX, Linux)   -qsmp=omp
          dnl   Cray CCE             -homp
          dnl   NEC SX               -Popenmp
          dnl   Lahey Fortran (Linux)  --openmp
	  dnl If in this loop a compiler is passed an option that it do not
	  dnl understand or that it misinterprets, the AC_LINK_IFELSE test
	  dnl will fail (since we know that it failed without the option),
	  dnl therefore the loop will continue searching for an option, and
	  dnl no output file called 'penmp' or 'mp' is created.
	  for ac_option in -qopenmp -fopenmp -xopenmp -openmp -mp -omp -qsmp=omp -homp \
                           -Popenmp --openmp; do
	    ac_save_[]_AC_LANG_PREFIX[]FLAGS=$[]_AC_LANG_PREFIX[]FLAGS
	    _AC_LANG_PREFIX[]FLAGS="$[]_AC_LANG_PREFIX[]FLAGS $ac_option"
	    AC_LINK_IFELSE([_AC_LANG_OPENMP],
	      [ac_cv_prog_[]_AC_LANG_ABBREV[]_openmp=$ac_option])
	    _AC_LANG_PREFIX[]FLAGS=$ac_save_[]_AC_LANG_PREFIX[]FLAGS
	    if test "$ac_cv_prog_[]_AC_LANG_ABBREV[]_openmp" != unsupported; then
	      break
	    fi
	  done])])
    case $ac_cv_prog_[]_AC_LANG_ABBREV[]_openmp in #(
      "none needed" | unsupported)
	;; #(
      *)
	OPENMP_[]_AC_LANG_PREFIX[]FLAGS=$ac_cv_prog_[]_AC_LANG_ABBREV[]_openmp ;;
    esac
    PLUMED_REQUIRE_FEATURE([openmp], [test "$ac_cv_prog_[]_AC_LANG_ABBREV[]_openmp" != unsupported], [requires a compiler and runtime with OpenMP support])
  fi
  AC_SUBST([OPENMP_]_AC_LANG_PREFIX[FLAGS])
])

##################################################################

# Parse the shared GPU options before dispatching to the extension builder.
PLUMED_CONFIG_MODE([hip], [use HIP for modules with the CUDA toolchain], [try CUDA first and fall back to HIP],
  [yes requires HIP and no uses CUDA only])
AC_ARG_WITH([cudart],
  AS_HELP_STRING([--with-cudart=static|shared],[CUDA runtime for modules with toolchain cuda (default: static in a native build, shared against an installed base)]),
  [case "$withval" in
   (static|shared) ;;
   (*) AC_MSG_ERROR([wrong argument to --with-cudart: $withval (static or shared)]) ;;
   esac])

plumed_default_openacc() {
  : "${NVCXX:=nvc++}" "${ACCTARGET:=gpu}"
}

# Reuse the base configuration before running any native probes.
if test "${with_extension_base-no}" != no; then
  # Reject native-only options because extensions inherit the base settings.
  for plumed_option do
    case "$plumed_option" in
      --with-extension-base=*|--enable-extension-modules=*|--with-cudart=*|--prefix=*|\
      --enable-hip|--enable-hip=*|--disable-hip|\
      PYTHON_BIN=*|NVCC=*|HIPCC=*|CUDACXX=*|NVCCFLAGS=*|HIP_ARCHITECTURES=*|CUDA_LIBDIR=*|\
      NVCXX=*|ACCTARGET=*|NVCXXFLAGS=*) ;;
      *) AC_MSG_ERROR([unsupported extension configure argument: $plumed_option (see extensions/README.md)]) ;;
    esac
  done
  test -n "$with_extension_base" || AC_MSG_ERROR([--with-extension-base needs a prefix])
  test -n "$enable_extension_modules" || AC_MSG_ERROR([--enable-extension-modules is required])
  if ! plumed_usable_extension_python python3; then
    AC_MSG_ERROR([building separate extensions requires Python 3.8 or newer])
  fi
  plumed_default_openacc
  export NVCXX ACCTARGET
  rm -f confdefs.h
  exec python3 "$srcdir/extensions/configure.py" "$with_extension_base" \
    "$enable_extension_modules" "$prefix" "$enable_hip" "${with_cudart:-shared}"
fi
: "${with_cudart:=static}"

src/maketools/module-header check-obsolete src ||
  AC_MSG_ERROR([obsolete module declaration])

# Validate the restricted build fields with a POSIX reader, without Python.
for modules_file in src/*/module.yml; do
  src/maketools/module-header type "$modules_file" >/dev/null ||
    AC_MSG_ERROR([invalid module declaration $modules_file])
done

module_placements=" "
AC_ARG_WITH([module-placement],
  [AS_HELP_STRING([--with-module-placement=MODULE=PLACEMENT,...],
    [override native module placement with kernel or extension])], [
  if test "$withval" != no; then
    for placement_entry in $(printf '%s\n' "$withval" | tr ',' ' '); do
      placement_module=${placement_entry%%=*}
      placement_target=${placement_entry#*=}
      placement_file="src/$placement_module/module.yml"
      if ! printf '%s\n' "$placement_module" | grep -Eq '^[[a-z]][[a-z0-9_-]]*$' ||
         test ! -f "$placement_file"; then
        AC_MSG_ERROR([unknown module in placement override: $placement_module])
      fi
      case "$placement_target" in
        (kernel)
          if test "$(src/maketools/module-header toolchain "$placement_file")" = openacc; then
            AC_MSG_ERROR([$placement_module requires separate OpenACC placement])
          fi ;;
        (extension)
          if test "$(src/maketools/module-header type "$placement_file")" = always; then
            AC_MSG_ERROR([$placement_module must be built into the kernel])
          fi ;;
        (*) AC_MSG_ERROR([invalid placement for $placement_module: expected kernel or extension]) ;;
      esac
      module_placements=$(printf '%s\n' "$module_placements" |
        sed "s/ $placement_module=kernel / /g; s/ $placement_module=extension / /g")
      module_placements="$module_placements$placement_module=$placement_target "
    done
  fi
])
plumed_module_placement() {
  case "$module_placements" in
    (*" $[]1=kernel "*) echo any ;;
    (*" $[]1=extension "*) echo extension ;;
    (*)
      # Builds without extension support can compile supported toolchains
      # directly into the kernel when there is no explicit placement override.
      if { test "$shared" != true || test "$__PLUMED_HAS_DLOPEN" != yes; } &&
         test "$(src/maketools/module-header toolchain "src/$[]1/module.yml")" != openacc; then
        echo any
      else
        src/maketools/module-header placement "src/$[]1/module.yml"
      fi
      ;;
  esac
}

# These are overrides, not a snapshot: new modules retain their live defaults.
PLUMED_MODULE_ENABLED=" "
PLUMED_MODULE_DISABLED=" "
modules_excluded=" "
modules_requested=" "
modules_mode=reset
plumed_module_enable() {
  PLUMED_MODULE_ENABLED=`echo "$PLUMED_MODULE_ENABLED" | sed "s/ $[]1 / /g"`
  PLUMED_MODULE_ENABLED="$PLUMED_MODULE_ENABLED$[]1 "
  PLUMED_MODULE_DISABLED=`echo "$PLUMED_MODULE_DISABLED" | sed "s/ $[]1 / /g"`
}
plumed_module_disable() {
  PLUMED_MODULE_DISABLED=`echo "$PLUMED_MODULE_DISABLED" | sed "s/ $[]1 / /g"`
  PLUMED_MODULE_DISABLED="$PLUMED_MODULE_DISABLED$[]1 "
  PLUMED_MODULE_ENABLED=`echo "$PLUMED_MODULE_ENABLED" | sed "s/ $[]1 / /g"`
}

AC_ARG_ENABLE([modules],
  AS_HELP_STRING([--enable-modules], [choose modules with a colon-separated expression (default: reset).
    +NAME requires a module alongside the current selection. -NAME excludes it.
    all also considers default-off modules. none starts with always-enabled modules, as in none:+bias.]),
  [
   if test "${enableval}" = yes ; then
     enableval=reset
   fi
   if test "${enableval}" = no ; then
     enableval=none
   fi
   # Preserve names containing hyphens while accepting legacy all-foo+bar syntax.
   modules_words=""
   for modules_word in `echo "${enableval}" | sed 's/:/ /g'`; do
     modules_name=$modules_word
     case "$modules_name" in
       (+*|-*) modules_name=${modules_name#?} ;;
     esac
     if test -f "src/$modules_name/module.yml"; then
       modules_words="$modules_words $modules_word"
     else
       modules_words="$modules_words `echo "$modules_word" | sed 's/+/ +/g' | sed 's/-/ -/g'`"
     fi
   done
   for modules_mod in $modules_words
   do
     case "$modules_mod" in
     (none|all|reset)
       modules_excluded=" "
       modules_requested=" "
       modules_mode=$modules_mod
       PLUMED_MODULE_ENABLED=" "
       PLUMED_MODULE_DISABLED=" "
       AC_MSG_NOTICE([Setting modules to ${modules_mod}])
       for modules_file in src/*/module.yml; do
         modules_kind=$(src/maketools/module-header type "$modules_file")
         modules_name=${modules_file%/module.yml}
         modules_name=${modules_name#src/}
         case "$modules_mod:$modules_kind" in
           (none:default-on) plumed_module_disable "$modules_name" ;;
           (all:default-off)
             plumed_module_enable "$modules_name" ;;
         esac
       done ;;
     (-*)
       modules_mod=`echo "${modules_mod}" | sed "s|-||"`
       if test ! -f src/$modules_mod/module.yml ; then
         AC_MSG_ERROR([trying to remove module $modules_mod which does not exist])
       fi
       if test "$(src/maketools/module-header type "src/$modules_mod/module.yml")" = always ; then
         AC_MSG_ERROR([trying to remove module $modules_mod which is always enabled])
       fi
       case "$modules_excluded" in
         (*" $modules_mod "*) ;;
         (*) modules_excluded="$modules_excluded$modules_mod " ;;
       esac
       modules_requested=$(echo "$modules_requested" | sed "s/ $modules_mod / /g")
       AC_MSG_NOTICE([Disabling module ${modules_mod}])
       plumed_module_disable "$modules_mod" ;;
     (+*)
       modules_mod=`echo "${modules_mod}" | sed "s|+||"`
       if test ! -f src/$modules_mod/module.yml ; then
         AC_MSG_ERROR([trying to add module $modules_mod which does not exist])
       fi
       modules_excluded=`echo "$modules_excluded" | sed "s/ $modules_mod / /g"`
       case "$modules_requested" in
         (*" $modules_mod "*) ;;
         (*) modules_requested="$modules_requested$modules_mod " ;;
       esac
       AC_MSG_NOTICE([Enabling module ${modules_mod}])
       plumed_module_enable "$modules_mod" ;;
     (*)
       if test ! -f src/$modules_mod/module.yml ; then
         AC_MSG_ERROR([trying to add module $modules_mod which does not exist])
       fi
       modules_excluded=`echo "$modules_excluded" | sed "s/ $modules_mod / /g"`
       case "$modules_requested" in
         (*" $modules_mod "*) ;;
         (*) modules_requested="$modules_requested$modules_mod " ;;
       esac
       AC_MSG_NOTICE([Enabling module ${modules_mod}])
       plumed_module_enable "$modules_mod" ;;
     esac
   done
  ]
  ,
  []
)


# Capability-dependent defaults enter the probes as candidates. The make
# selector needs a configured result before enabling them.
if test "$modules_mode" != none ; then
  for modules_file in src/*/module.yml; do
    test "$(src/maketools/module-header selection "$modules_file")" = 'default-on checked' || continue
    modules_name=${modules_file%/module.yml}
    modules_name=${modules_name#src/}
    case "$modules_excluded" in
      (*" $modules_name "*) continue ;;
    esac
    plumed_module_enable "$modules_name"
  done
fi

# Evaluate dependencies only after the complete ordered selection expression.
# The resolver checks conflicts before printing any automatic additions.
plumed_resolve_modules() {
modules_added=$(src/maketools/resolve-modules src "$PLUMED_MODULE_ENABLED" "$PLUMED_MODULE_DISABLED" "$modules_excluded") ||
  AC_MSG_ERROR([cannot satisfy module dependencies])
if test -n "$modules_added"; then
  while read -r modules_mod modules_reason; do
    AC_MSG_WARN([enabling module $modules_mod required by $modules_reason])
    plumed_module_enable "$modules_mod"
  done <<_PLUMED_MODULES
$modules_added
_PLUMED_MODULES
fi
}
# Autoconf has already parsed enable_kenref; include this alternate module
# entry point before compiler/library probes, too.
case "$enable_kenref" in
  (yes)
    case "$modules_excluded" in
      (*" kenref "*) AC_MSG_ERROR([kenref is explicitly disabled but --enable-kenref was given]) ;;
    esac
    modules_requested="${modules_requested}kenref "
    plumed_module_enable kenref ;;
  (no) modules_excluded="${modules_excluded}kenref " ;;
esac
# Requiring libhdf5 also requires a usable table provider.
if test "$enable_libhdf5" = yes ; then
  case "$modules_excluded" in
    (*" hdf5 "*) AC_MSG_ERROR([hdf5 is explicitly disabled but --enable-libhdf5 was given]) ;;
  esac
  modules_requested="${modules_requested}hdf5 "
  plumed_module_enable hdf5
fi
plumed_skip_unavailable_modules() {
  modules_skipped=$(src/maketools/resolve-modules src "$PLUMED_MODULE_ENABLED" "$PLUMED_MODULE_DISABLED" "$modules_requested" filter "$modules_unavailable") ||
    AC_MSG_ERROR([cannot satisfy module requirements])
  if test -n "$modules_skipped"; then
    while read -r modules_name modules_reason; do
      AC_MSG_NOTICE([Skipping module $modules_name: $modules_reason])
      plumed_module_disable "$modules_name"
    done <<_PLUMED_SKIPPED
$modules_skipped
_PLUMED_SKIPPED
  fi
}
# Treat a user's exclusion like any other unavailable hard dependency for
# automatic candidates. A named request still reports the dependency chain.
modules_unavailable=
for modules_name in $modules_excluded; do
  modules_unavailable="$modules_unavailable $modules_name:excluded"
done
test -z "$modules_unavailable" || plumed_skip_unavailable_modules
plumed_resolve_modules
AC_MSG_NOTICE([Module overrides: PLUMED_MODULE_ENABLED=$PLUMED_MODULE_ENABLED PLUMED_MODULE_DISABLED=$PLUMED_MODULE_DISABLED])



# set enable flags for ./configure

# Package builds can disable discovery and supply libraries in LIBS.
# STATIC_LIBS supplies the separate runtime-wrapper and host-engine links.
PLUMED_CONFIG_ENABLE([libsearch], [library searches that add flags during probes], [yes])

# The host engine's C or Fortran compiler may need an explicit C++ runtime
# library when linking PLUMED statically. These probes can add it to LIBS.
PLUMED_CONFIG_FEATURE([static-patch], [check C and Fortran linking of C++ objects for static patching], [warn on failed checks], [yes requires successful checks])

PLUMED_CONFIG_FEATURE([doc], [generate documentation], [when Doxygen is usable])
PLUMED_CONFIG_ENABLE([pdfdoc],[pdf version of the manual],[no])
PLUMED_CONFIG_ENABLE([debug],[debugging],[no])
PLUMED_CONFIG_ENABLE([gcov],[gcov to estimate code coverage],[no])
AC_ARG_ENABLE([cxx],
  AS_HELP_STRING([--enable-cxx], [17, 20, or 23. To link libraries with headers that need this C++ level. Use --enable-cxx=none to remove -std=c++ flag]),
  [
    case "${enableval}" in
    (11) cxx_level=17 ;;
    (14) cxx_level=17 ;;
    (17) cxx_level=17 ;;
    (20) cxx_level=20 ;;
    (23) cxx_level=23 ;;
    (none) cxx_level="" ;;
    (*) AC_MSG_ERROR([cxx level not supported])
    esac
    AC_MSG_NOTICE([Selected C++ level: $cxx_level])
  ],
  [
    cxx_level="17"
  ]
)
PLUMED_CONFIG_FEATURE([basic-warnings], [enable basic compiler warnings], [when the compiler accepts them])
PLUMED_CONFIG_ENABLE([fussy],[fussy warnings, ignored if basic-warnings is disabled],[no])
PLUMED_CONFIG_ENABLE([werror], [fatal C++ warnings in modules that opt in], [no])
PLUMED_WERROR_CXXFLAGS=
if test "$werror" = true; then
  PLUMED_WERROR_CXXFLAGS=-Werror
fi
AC_SUBST([PLUMED_WERROR_CXXFLAGS])
PLUMED_CONFIG_ENABLE([debug-glibcxx],[enable boundary check],[no])
PLUMED_CONFIG_FEATURE([shared], [build shared libraries], [when supported by the platform and linker])
PLUMED_CONFIG_FEATURE([dependency-tracking], [track header dependencies], [when the compiler supports it])
PLUMED_CONFIG_FEATURE([no-gnu-unique], [avoid GNU unique symbols with -fno-gnu-unique], [when the compiler accepts the flag])
PLUMED_CONFIG_FEATURE([rpath], [store the library runtime path], [on Linux when supported])
PLUMED_CONFIG_ENABLE([absolute-soname],[store absolute soname (Linux only - this is the default behavior on OSX). Only enable for testing!],[no])
PLUMED_CONFIG_FEATURE([absolute-install-name], [use an absolute shared-library install name], [on macOS])
PLUMED_CONFIG_FEATURE([loader-path], [use @loader_path for libplumedKernel.dylib], [on macOS])
PLUMED_CONFIG_FEATURE([bsymbolic], [link shared libraries with -Bsymbolic], [on Linux when the linker supports it])
PLUMED_CONFIG_FEATURE([ld-r], [group object files with ld -r], [when the linker supports it])
PLUMED_CONFIG_FEATURE([ar-cr], [build libplumedWrapper.a with ar], [when supported])
PLUMED_CONFIG_FEATURE([static-archive], [build libplumed.a for static linking], [when the archive can be linked])
PLUMED_CONFIG_FEATURE([asmjit], [enable embedded AsmJit], [on supported architectures and platforms])
PLUMED_CONFIG_FEATURE([mpi], [build with native MPI], [when usable unless thread-MPI is required])
PLUMED_CONFIG_MODE([thread-mpi], [build with the internal thread-MPI provider], [when native MPI is unavailable and POSIX threads work])
PLUMED_CONFIG_MODE([openmp], [enable OpenMP], [when the compiler and runtime support it])
if test "$enable_thread_mpi" = yes; then
  if test "$enable_mpi" = yes; then
    AC_MSG_ERROR([--enable-thread-mpi=yes conflicts with --enable-mpi=yes])
  fi
  mpi=false
fi
PLUMED_CONFIG_LIBRARY([external-lapack],[external LAPACK],[fall back to the bundled copy])
PLUMED_CONFIG_LIBRARY([external-blas],[external BLAS],[fall back to the bundled copy])
PLUMED_CONFIG_LIBRARY([zlib],[zlib],[always probe])
PLUMED_CONFIG_FEATURE([dlopen], [enable dynamic library loading], [when dlopen is usable])
PLUMED_CONFIG_FEATURE([dladdr], [enable library path discovery], [when dladdr is usable])
PLUMED_CONFIG_FEATURE([rtld_default], [enable default-scope symbol lookup], [when RTLD_DEFAULT is usable])
PLUMED_CONFIG_FEATURE([subprocess], [enable POSIX subprocess support], [when the required APIs are usable])
PLUMED_CONFIG_FEATURE([execinfo], [enable backtraces], [when execinfo.h and backtrace are usable])
PLUMED_CONFIG_LIBRARY([boost_serialization],[Boost Serialization])
PLUMED_CONFIG_LIBRARY([fftw],[FFTW])
PLUMED_CONFIG_FEATURE([python], [enable Python interpreter discovery], [when the wrapper or a selected module needs it])
PLUMED_CONFIG_FEATURE([python-wrapper], [build the Python interface], [when Python and its build packages are usable])
PLUMED_CONFIG_LIBRARY([libtorch],[LibTorch])
PLUMED_CONFIG_LIBRARY([libmetatomic],[LibMetatomic])
PLUMED_CONFIG_LIBRARY([libitensor],[ITensor])
PLUMED_CONFIG_LIBRARY([libhdf5],[HDF5 for HDF5 tables and TT-Sketch],[always probe])
AC_ARG_ENABLE([system-gemmi],
  AS_HELP_STRING([--enable-system-gemmi], [alias for --enable-external-gemmi]),
  [if test "${enable_external_gemmi+set}" = set && test "$enable_external_gemmi" != "$enableval"; then
    AC_MSG_ERROR([conflicting values for --enable-external-gemmi and --enable-system-gemmi])
  fi
  enable_external_gemmi=$enableval])
PLUMED_CONFIG_LIBRARY([external-gemmi],[external Gemmi headers],[fall back to the bundled copy])
PLUMED_CONFIG_LIBRARY([libchemfiles],[Chemfiles for additional trajectory formats],[always probe])
PLUMED_CONFIG_ENABLE([linuxperf],[activate the compile options for a more accurate report with perf on linux],[no])
PLUMED_CONFIG_LIBRARY([kenref],[an installed KEnRef library],[when the module is selected],[yes requires KEnRef and permits fetching])
# KEnRef find-or-fetch controls: with --enable-kenref, if kenref_core is not already installed, configure
# clones the KEnRef repo and delegates the build to its own CMake. Override the source / coordinates here.
AC_ARG_WITH([kenref-src],
  AS_HELP_STRING([--with-kenref-src=DIR],[use a local KEnRef checkout instead of cloning it (with --enable-kenref)]),
  [with_kenref_src="$withval"],[with_kenref_src=""])
AC_ARG_VAR([KENREF_GIT_URL],[KEnRef git URL to clone when --enable-kenref and kenref_core is not installed (default: https://github.com/Smith-Group/KEnRef.git)])
AC_ARG_VAR([KENREF_GIT_TAG],[KEnRef git branch/tag to clone (default: stable, KEnRef's latest verified release; master gives its development trunk)])
dnl NB: -DACCEL is passed to KEnRef's CMake only when this variable is SET (see below), so leaving it
dnl empty does not select a fixed tier -- it lets KEnRef auto-detect this machine's SIMD, as it does for
dnl its own builds. Set it explicitly for a portable binary (e.g. KENREF_ACCEL=AVX2_256).
AC_ARG_VAR([KENREF_ACCEL],[ACCEL/SIMD width to build the fetched kenref_core with (default: auto-detect this machine's SIMD)])

# modules with "toolchain: cuda" in module.yml (e.g. --enable-modules=+gpu_cuda_hip)
AC_ARG_VAR(NVCC,[CUDA compiler for the modules with toolchain cuda - default: nvcc])
AC_ARG_VAR(NVCC_CCBIN,[host compiler given to nvcc with -ccbin - default: CXX without ccache])
AC_ARG_VAR(HIPCC,[HIP compiler for the modules with toolchain cuda with --enable-hip - default: hipcc])
AC_ARG_VAR(HIP_ARCHITECTURES,[GPU targets for hipcc, e.g. "gfx90a gfx942" - default: native (the GPUs of the machine that compiles)])
AC_ARG_VAR(NVCCFLAGS,[additional flags for nvcc or hipcc, e.g. -arch=sm_80])
AC_ARG_VAR(CUDA_LIBDIR,[directory of the CUDA runtime library - default: asked to nvcc; with --enable-hip, the directory of the HIP runtime - default: the lib directory beside the bin directory of hipcc])

AC_ARG_VAR(SOEXT,[extension of dynamic libraries (so/dylib)])
AC_ARG_VAR(STATIC_LIBS,[variables that should be linked statically directly to MD code - configure will add here -ldl if necessary ])
AC_ARG_VAR(LDSHARED,[command for linking shared library - configure will use CXX plus the proper flags ])
AC_ARG_VAR(PYTHON_BIN,[python executable (e.g. python2.7 or /opt/local/bin/python2.7) - default: search for a python executable])
AC_ARG_VAR(BASH_COMPLETION_DIR,[path where bash completion will be installed - default: search with pkg-config])
AC_ARG_VAR(MPIEXEC,[command to run mpi programs in tests - default not specified, which means use PLUMED_MPIRUN env var at runtime for backward compatibility])
# by default use -O flag
# we override the autoconf default (-g) because in release build we do not want to
# include symbol information (obj files are huge)
if test -z "$CXXFLAGS"
then
  CXXFLAGS=-O3
fi

# this is a list of common compilers
compilers="g++ c++ cxx icpc"
c_compilers="gcc cc icc"

# on OSX, prefer clang++
case `(uname)` in
  (Darwin)
    compilers="clang++ $compilers"
    c_compilers="clang $c_compilers"
  ;;
esac

# if searching for MPI, try first mpi-like compilers
if test $mpi = true ; then
compilers="mpic++ mpicxx mpiicpc openmpic++ openmpicxx $compilers"
fi

# do the actual search
AC_PROG_CXX([$compilers])
AC_PROG_CC([$c_compilers])

# also setup Fortran compiler
# this is optional, and can be used in the late part of this
# script to verify that fortran can indeed link properly the
# a c++ library
AC_PROG_FC

# we use C++ for all the autoconf tests
AC_LANG(C++)

if test -z "$LDSHARED" ; then
  LDSHARED="$CXX"
fi

AC_MSG_NOTICE([Initial CXX:         $CXX])
AC_MSG_NOTICE([Initial CXXFLAGS:    $CXXFLAGS])
AC_MSG_NOTICE([Initial CPPFLAGS:    $CPPFLAGS])
AC_MSG_NOTICE([Initial CFLAGS:      $CFLAGS])
AC_MSG_NOTICE([Initial LDFLAGS:     $LDFLAGS])
AC_MSG_NOTICE([Initial LIBS:        $LIBS])
AC_MSG_NOTICE([Initial STATIC_LIBS: $STATIC_LIBS])
AC_MSG_NOTICE([Initial LD:          $LD])
AC_MSG_NOTICE([Initial LDSHARED:    $LDSHARED])
AC_MSG_NOTICE([Initial SOEXT:       $SOEXT])

# check C++ flags
if test $shared = true
then
  PLUMED_CHECK_CXXFLAG([-fPIC])
  PLUMED_CHECK_CFLAG([-fPIC])
fi

if test $basic_warnings = true
then
  basic_warnings_supported=yes
  PLUMED_CHECK_CXXFLAG([-Wall], [basic_warnings_supported=no])
  PLUMED_REQUIRE_FEATURE([basic-warnings], [test "$basic_warnings_supported" = yes], [requires compiler support for -Wall])
  PLUMED_CHECK_CXXFLAG([-pedantic])
  PLUMED_CHECK_CXXFLAG([-Wno-unknown-pragmas])
  if test $fussy = true
  then
    PLUMED_CHECK_CXXFLAG([-Wextra])
    PLUMED_CHECK_CXXFLAG([-Wfloat-equal])
    PLUMED_CHECK_CXXFLAG([-Wwrite-strings])
    PLUMED_CHECK_CXXFLAG([-Wpointer-arith])
    PLUMED_CHECK_CXXFLAG([-Wcast-qual])
    PLUMED_CHECK_CXXFLAG([-Wcast-align])
    PLUMED_CHECK_CXXFLAG([-Wconversion])
    PLUMED_CHECK_CXXFLAG([-Wredundant-decls])
    PLUMED_CHECK_CXXFLAG([-Wvariadic-macros])
    PLUMED_CHECK_CXXFLAG([-Wold-style-cast])
  fi
else
  PLUMED_CHECK_CXXFLAG([-w])
  AC_MSG_NOTICE([All warning disabled])
  if test $fussy = true
  then
     AC_MSG_WARN(["fussy warnings" won't be enabled without basic warnings])
  fi
fi

if test -n "$cxx_level"
then
  PLUMED_CHECK_CXXFLAG([-std=c++$cxx_level])
fi

if test $debug = true
then
  PLUMED_CHECK_CXXFLAG([-g])
fi

if test $gcov = true
then
  CXX="$CXX --coverage"
  LDSHARED="$LDSHARED --coverage"
  CFLAGS="$CFLAGS --coverage"
  PLUMED_CHECK_LDFLAGS([--coverage])
  STATIC_LIBS="$STATIC_LIBS --coverage"
fi

# useful for having a clearer (and correct) flamegraph in linux
if test $linuxperf = true
then
  PLUMED_CHECK_CXXFLAG([-fno-omit-frame-pointer])
  PLUMED_CHECK_CXXFLAG([-gdwarf])
fi

AC_MSG_CHECKING([whether $CXX declares c++17 support])
AC_COMPILE_IFELSE([AC_LANG_PROGRAM([
#if __cplusplus < 201703L
this_compiler_does_not_support_cxx17
#endif
])],
  [AC_MSG_RESULT([yes])];
  support_cxx17=true,
  [AC_MSG_RESULT([no]) ;
  support_cxx17=false])

if test "$support_cxx17" = false
then
   AC_MSG_WARN([C++17 support is required as of PLUMED 2.10])
   AC_MSG_WARN([Your compiler appears not to support C++17])
   AC_MSG_WARN([Please change compiler or make sure that everything works correctly])
fi

# We assume now that compiler supports C++11 library
AC_DEFINE([__PLUMED_WRAPPER_LIBCXX11])

AC_SUBST(disable_dependency_tracking)

if test "$dependency_tracking" = true
then
  AC_MSG_CHECKING([whether $CXX can generate dependency file with -MM -MF])
  dependency=ko
  echo "#include \"conftest1.h\"" > conftest.cpp
  echo "#include \"conftest2.h\"" > conftest1.h
  echo "/* */" > conftest2.h
  $CXX $CXXFLAGS -c -MM -MF conftest.d conftest.cpp 1> /dev/null 2> /dev/null
  grep conftest2 conftest.d 1> /dev/null 2>/dev/null && dependency=ok
  if test "$dependency" = ok ; then
    AC_MSG_RESULT([yes])
    disable_dependency_tracking=no
  else
    AC_MSG_RESULT([no])
    disable_dependency_tracking=yes
  fi
else
  disable_dependency_tracking=yes
fi

if test "$disable_dependency_tracking" = yes ; then
  PLUMED_REQUIRE_FEATURE([dependency-tracking], [false], [requires compiler support for -MM -MF])
  AC_MSG_WARN([dependencies tracking disabled - always make clean before make])
else
  AC_MSG_NOTICE([dependency tracking enabled])
fi


if test "$no_gnu_unique" = true
then
  no_gnu_unique_supported=yes
  PLUMED_CHECK_CXXFLAG([-fno-gnu-unique], [no_gnu_unique_supported=no])
  PLUMED_REQUIRE_FEATURE([no-gnu-unique], [test "$no_gnu_unique_supported" = yes], [requires compiler support for -fno-gnu-unique])
fi

#### Compulsory libraries ####
# some of them might be made optional if we find that are not available in some system
AC_MSG_NOTICE([Now we will check compulsory headers and libraries])

PLUMED_CHECK_CXX_PACKAGE([filesystem library],[
#include <filesystem>
#include <iostream>
#include <string>

int main(){
  std::filesystem::path path;
  for (auto const& dir_entry : std::filesystem::directory_iterator{"a"}) {
    std::cout<<std::string(dir_entry.path().filename())<<"\n";
  }
  return 0;
}
  ], [__PLUMED_CXX17_FILESYSTEM], [stdc++fs])

if test "$__PLUMED_CXX17_FILESYSTEM" != yes
then
  AC_MSG_ERROR([C++17 filesystem library not supported, please check your compiler])
fi


# Then check for blas. This is a bit complicated because we want to allow
# either the version with underscore or the one without
blas_found=
lapack_found=

# first look for blas
if test "$enable_external_blas" != no ; then
  AC_MSG_CHECKING([whether dgemv_ can be linked with no library])
  AC_LINK_IFELSE([AC_LANG_CALL([], [dgemv_])],[
    AC_MSG_RESULT([yes])
    blas_found=underscore
    ],[
    AC_MSG_RESULT([no])
    AC_MSG_CHECKING([whether dgemv_ can be linked with no library])
    AC_LINK_IFELSE([AC_LANG_CALL([], [dgemv])],[
      AC_MSG_RESULT([yes])
      blas_found=nounderscore
    ],[
      AC_MSG_RESULT([no])
      PLUMED_SEARCH_LIBS([dgemv_],[blas],[blas_found=underscore],[
        PLUMED_SEARCH_LIBS([dgemv],[blas],[blas_found=nounderscore])
      ])
    ])
  ])
fi

# if not found, then use internal lapack and blas
if test -z "$blas_found" ; then
  if test "$enable_external_blas" = yes ; then
    AC_MSG_ERROR([--enable-external-blas=yes requires a usable external BLAS library. See config.log for probe details.])
  fi
  if test "$enable_external_lapack" = yes ; then
    AC_MSG_ERROR([--enable-external-lapack=yes requires a usable external BLAS library as well as external LAPACK.])
  fi
  AC_MSG_NOTICE([Using bundled BLAS and LAPACK])
fi

# if found, also look for external lapack
if test -n "$blas_found" ; then

AC_DEFINE([__PLUMED_HAS_EXTERNAL_BLAS])

if test "$enable_external_lapack" != no ; then
# Then we look for lapack using same underscoring
case "$blas_found" in
(underscore) search_for=dsyevr_ ;;
(nounderscore) search_for=dsyevr ;;
esac
PLUMED_SEARCH_LIBS( [$search_for],[lapack],[lapack_found=yes])
fi

# if not found, then use internal lapack with external blas
if test -z "$lapack_found" ; then
  if test "$enable_external_lapack" = yes ; then
    AC_MSG_ERROR([--enable-external-lapack=yes requires a usable external LAPACK library. See config.log for probe details.])
  fi
  AC_MSG_NOTICE([Using bundled LAPACK])
else
AC_DEFINE([__PLUMED_HAS_EXTERNAL_LAPACK])
fi

fi

# in case external blas have been found, take note of their underscoring
# notice that this applies also when external blas are used with internal lapack
# in the latter case, also (internal) lapack names will be underscored consistently
if test "$blas_found" = nounderscore
then
  AC_DEFINE([F77_NO_UNDERSCORE])
fi

if test -n "$blas_found" ; then

AC_DEFUN([PLUMED_TEST_SDOT],[
#if ! defined(F77_NO_UNDERSCORE)
#define sdot sdot_
#endif
extern "C"{
$1 sdot(int *n, float *dx, int *incx, float *dy, int *incy);
}

int main(){
  int size=5;
// notice that [[]] is required to cheat autoconf
  float af[[5]],bf[[5]];
  for(unsigned i=0;i<size;i++){
    af[[i]]=size;
    bf[[i]]=size-i;
  }
  int inca=1;
  int incb=1;
  $1 f=sdot(&size,af,&inca,bf,&incb)-75;
  if(f*f<1e-10) return 0;
  else return 1;
}
])


AC_MSG_CHECKING([whether sdot returns float])
AC_RUN_IFELSE([AC_LANG_SOURCE([PLUMED_TEST_SDOT([float])])],
  [ sdot_returns_float=yes ; AC_MSG_RESULT([yes]) ],
  [ sdot_returns_float=no ;  AC_MSG_RESULT([no]) ],
  [ AC_MSG_RESULT([not checked (cross compiling)]) ]
)

if test "$sdot_returns_float" = no ;
then

AC_MSG_CHECKING([whether sdot returns double])
AC_RUN_IFELSE([AC_LANG_SOURCE([PLUMED_TEST_SDOT([double])])],
  [ sdot_returns_double=yes ; AC_MSG_RESULT([yes]) ],
  [ sdot_returns_double=no ;  AC_MSG_RESULT([no]) ],
  [ AC_MSG_RESULT([not checked (cross compiling)]) ]
)

fi

if test "$sdot_returns_double" = yes ; then
  AC_MSG_NOTICE([Setting workaround for blas float functions returning double])
  AC_DEFINE(__PLUMED_BLAS_RETURNS_FLOAT,double)
  if test -n "$lapack_found" ; then
    AC_MSG_NOTICE([Setting workaround for lapack float functions returning double])
    AC_DEFINE(__PLUMED_LAPACK_RETURNS_FLOAT,double)
  fi
else if test "$sdot_returns_float" = no && test "$sdot_returns_double" = no ;
then
  AC_MSG_WARN([There is a problem with your blas implementation])
fi

fi

fi

#### End of compulsory libraries ####

#### Optional libraries ####
AC_MSG_NOTICE([Now we will check for optional headers and libraries])

# libdl may also need to be on the host engine's link line.
if test "$libsearch" = true &&
   { test "$dlopen" = true || test "$dladdr" = true || test "$rtld_default" = true; }; then
  AC_CHECK_LIB([dl],dlsym, [STATIC_LIBS="-ldl $STATIC_LIBS"] [LIBS="-ldl $LIBS"])
fi

if test "$dladdr" = true; then
  PLUMED_CHECK_PACKAGE([dlfcn.h],[dladdr],[__PLUMED_HAS_DLADDR], [], [quiet])
fi
PLUMED_REQUIRE_FEATURE([dladdr], [test "$__PLUMED_HAS_DLADDR" = yes], [requires a usable dladdr function])

mpi_found=ko
# optional libraries follow
if test "$mpi" = true ; then
  PLUMED_CHECK_PACKAGE([mpi.h],[MPI_Init],[__PLUMED_HAS_MPI], [], [quiet])
  if test "$__PLUMED_HAS_MPI" = yes; then
    mpi_found=ok
  fi
fi
PLUMED_REQUIRE_FEATURE([mpi], [test "$mpi_found" = ok], [requires usable native MPI headers and libraries])

# An explicit thread-MPI request has already turned off the native MPI probe.
thread_mpi_found=no
if test "$mpi_found" != ok && test "$enable_thread_mpi" != no; then
  # OpenMP may be disabled, and older libc implementations require a separate
  # pthread library for the embedded runtime even when C++ links successfully.
  PLUMED_SEARCH_LIBS([pthread_create],[pthread],[thread_mpi_found=yes])
  if test "$thread_mpi_found" = yes; then
    AC_DEFINE([__PLUMED_HAS_THREAD_MPI])
  fi
fi
PLUMED_REQUIRE_FEATURE([thread-mpi], [test "$thread_mpi_found" = yes], [requires POSIX threads])
# The provider frontend also supplies runtime-selected serial fallbacks.
# Compiling it does not select or initialize an MPI implementation.
AC_DEFINE([__PLUMED_MPIWRAP])

# search for openmp is automatically disabled by autoconf
# when configuring with --disable-openmp
PLUMED_OPENMP

if test $asmjit = true ; then
  AC_MSG_CHECKING([whether architecture is X86/X64 or AArch64])
  AC_COMPILE_IFELSE([AC_LANG_PROGRAM([
#if !(defined(_M_IX86 ) || defined(__X86__ ) || defined(__i386  ) || \
      defined(__IA32__) || defined(__I86__ ) || defined(__i386__) || \
      defined(__i486__) || defined(__i586__) || defined(__i686__) || \
      defined(_M_X64  ) || defined(__x86_64) || defined(__x86_64__) || \
      defined(_M_AMD64) || defined(__amd64 ) || defined(__amd64__) || \
      defined(__aarch64__) || defined(_M_ARM64))
this_is_not_x86_x64_or_aarch64
#endif
  ])],
  [AC_MSG_RESULT([yes])];
  asmjit_arch_supported=true,
  [AC_MSG_RESULT([no]) ;
  asmjit_arch_supported=false])
fi

if test $asmjit = true && test $asmjit_arch_supported = false ; then
  PLUMED_REQUIRE_FEATURE([asmjit], [false], [requires an x86 or AArch64 architecture])
  AC_MSG_WARN([asmjit does not support this architecture, it will be disabled])
  asmjit=false
fi

if test $asmjit = true ; then
  found=ko
# On older Linux systems, AsmJit's clock and POSIX shared-memory functions
# require librt. Check each symbol: clock_gettime can be in libc even when
# shm_open and shm_unlink still require -lrt.
  if test `(uname)` = Linux ; then
    found=ok
    PLUMED_SEARCH_LIBS([clock_gettime],[rt],[],[found=ko])
    PLUMED_SEARCH_LIBS([shm_open],[rt],[],[found=ko])
    PLUMED_SEARCH_LIBS([shm_unlink],[rt],[],[found=ko])
  else
    found=ok
  fi
  if test "$found" = ok ; then
    AC_MSG_NOTICE([Enabling embedded asmjit])
    AC_DEFINE([__PLUMED_HAS_ASMJIT])
  else
    PLUMED_REQUIRE_FEATURE([asmjit], [false], [requires usable clock and shared-memory functions])
    AC_MSG_WARN([cannot link required clock or shared-memory functions on this Linux, asmjit will not be enabled])
  fi
fi

# Prefer compatible system headers when available (see CPPFLAGS).
# The header-only fallback lives in src/gemmi.
if test "$enable_external_gemmi" != no ; then
  AC_MSG_CHECKING([whether the gemmi CIF parser installed in the system can be used])
  AC_COMPILE_IFELSE([AC_LANG_PROGRAM([
#include <gemmi/cif.hpp>
template<typename Rule> struct plumed_test_action : tao::pegtl::nothing<Rule> {};
  ],[
  tao::pegtl::memory_input<> in("data_test\n", "test");
  return tao::pegtl::parse<gemmi::cif::rules::file, plumed_test_action, gemmi::cif::Errors>(in) ? 0 : 1;
  ])],
  [AC_MSG_RESULT([yes]);
  AC_DEFINE([__PLUMED_HAS_SYSTEM_GEMMI])],
  [AC_MSG_RESULT([no]);
  if test "$enable_external_gemmi" = yes; then
    AC_MSG_ERROR([--enable-external-gemmi=yes requires compatible external Gemmi headers. See config.log for probe details.])
  fi])
fi

if test $dlopen = true ; then
  PLUMED_CHECK_PACKAGE([dlfcn.h],[dlopen],[__PLUMED_HAS_DLOPEN], [], [quiet])
fi
PLUMED_REQUIRE_FEATURE([dlopen], [test "$__PLUMED_HAS_DLOPEN" = yes], [requires a usable dlopen function])
AC_SUBST([SHARED_WRAPPER_DLOPEN], ["$__PLUMED_HAS_DLOPEN"])

PTHREAD_STARTUP_LIBS=
AC_SUBST(PTHREAD_STARTUP_LIBS)
if test "$libsearch" = true && test "$shared" = true && test "$__PLUMED_HAS_DLOPEN" = yes; then
  # On older glibc, libstdc++ can resolve weak pthread references before the
  # launcher or host engine loads the kernel. Retain libpthread at startup.
  # Keep the linker options together when exporting them to host builds.
  AC_MSG_CHECKING([whether to retain a separate libpthread in runtime hosts])
  plumed_pthread_flag="-Wl,--push-state,--no-as-needed,-lpthread,--pop-state"
  plumed_save_LIBS="$LIBS"
  LIBS="$plumed_pthread_flag $LIBS"
  AC_LINK_IFELSE([AC_LANG_PROGRAM([[#include <pthread.h>
#if !defined(__GLIBC__)
#error Not glibc
#elif __GLIBC_PREREQ(2, 34)
#error No separate pthread implementation
#endif
  ]])], [PTHREAD_STARTUP_LIBS="$plumed_pthread_flag"
        STATIC_LIBS="$PTHREAD_STARTUP_LIBS $STATIC_LIBS"
        AC_MSG_RESULT([yes])],
        [AC_MSG_RESULT([no])])
  LIBS="$plumed_save_LIBS"
fi

if test $rtld_default = true ; then
  PLUMED_CHECK_CXX_PACKAGE([RTLD_DEFAULT],[
#include <dlfcn.h>
int
main ()
{
  void* f=dlsym(RTLD_DEFAULT,"path");
  return 0;
}
  ], [__PLUMED_HAS_RTLD_DEFAULT], [], [], [quiet])
fi
PLUMED_REQUIRE_FEATURE([rtld_default], [test "$__PLUMED_HAS_RTLD_DEFAULT" = yes], [requires usable RTLD_DEFAULT symbol lookup])

if test $subprocess = true ; then
  PLUMED_CHECK_CXX_PACKAGE([subprocess],[
/* Check the functions used to spawn, communicate with and reap a subprocess. */
#include <cstdio>
#include <unistd.h>
#include <csignal>
#include <spawn.h>
#include <sys/wait.h>
extern char **environ;

int
main ()
{
// notice that [[]] is required to cheat autoconf
  int cp[[2]];
  FILE* fp;
  char* arr[[4]]={nullptr,nullptr,nullptr,nullptr};
  posix_spawn_file_actions_t actions;
  posix_spawnattr_t attributes;
  posix_spawn_file_actions_init(&actions);
  posix_spawnattr_init(&attributes);
  pipe(cp);
  posix_spawn_file_actions_adddup2(&actions,cp[[0]],STDIN_FILENO);
  posix_spawn_file_actions_addclose(&actions,cp[[1]]);
  posix_spawnattr_setpgroup(&attributes,0);
  posix_spawnattr_setflags(&attributes,POSIX_SPAWN_SETPGROUP);
  pid_t p;
  posix_spawn(&p,"/bin/sh",&actions,&attributes,arr,environ);
  posix_spawnattr_destroy(&attributes);
  posix_spawn_file_actions_destroy(&actions);
  fp=fdopen(cp[[0]],"w");
  fclose(fp);
  close(cp[[1]]);
  kill(p,SIGINT);
  kill(p,SIGCONT);
  kill(p,SIGSTOP);
  siginfo_t info;
  waitid(P_PID,p,&info,WEXITED|WNOHANG|WNOWAIT);
  int status;
  waitpid(p,&status,0);
  return 0;
}

  ], [__PLUMED_HAS_SUBPROCESS], [], [], [quiet])
fi
PLUMED_REQUIRE_FEATURE([subprocess], [test "$__PLUMED_HAS_SUBPROCESS" = yes], [requires usable POSIX subprocess APIs])

if test $execinfo = true ; then
  PLUMED_CHECK_PACKAGE([execinfo.h],[backtrace],[__PLUMED_HAS_EXECINFO], [], [quiet])
fi
PLUMED_REQUIRE_FEATURE([execinfo], [test "$__PLUMED_HAS_EXECINFO" = yes], [requires a usable backtrace function and execinfo.h])
if test "$enable_zlib" != no ; then
  PLUMED_CHECK_PACKAGE([zlib.h],[gzopen],[__PLUMED_HAS_ZLIB],[z],[quiet])
fi
PLUMED_REQUIRE_LIBRARY([zlib],[ZLIB],[zlib])

# Ask for library probes only when selected modules need them. Explicit feature
# switches take precedence over the automatic probe request.
modules_requirements=$(src/maketools/module-selection src --overrides "$PLUMED_MODULE_ENABLED" "$PLUMED_MODULE_DISABLED" requirements) ||
  AC_MSG_ERROR([cannot read module requirements])
module_needs_feature() {
  printf '%s\n' "$modules_requirements" | awk -v capability="$[]1" '
    { for (i=2; i<=NF; i++) if ($[]i == capability) found=1 }
    END { exit !found }'
}
PLUMED_SELECT_LIBRARY_PROBE([fftw],[FFTW])
PLUMED_SELECT_LIBRARY_PROBE([boost_serialization],[BOOST_SERIALIZATION])
PLUMED_SELECT_LIBRARY_PROBE([libtorch],[LIBTORCH])
PLUMED_SELECT_LIBRARY_PROBE([libmetatomic],[LIBMETATOMIC])
PLUMED_SELECT_LIBRARY_PROBE([libitensor],[LIBITENSOR])

feature_saved_LIBS="$LIBS"
if test $boost_serialization = true ; then
  PLUMED_CHECK_CXX_PACKAGE([boost serialization],[
#include <fstream>
#include <boost/archive/text_oarchive.hpp>
int main() {
    std::ofstream ofs("filename");
    boost::archive::text_oarchive oa(ofs);
    return 0;
}
  ], [__PLUMED_HAS_BOOST_SERIALIZATION],[boost_serialization boost_serialization-mt], [], [quiet])
# notice: macports install libraries with -mt suffix
fi

boost_added_LIBS=
if test "$LIBS" != "$feature_saved_LIBS"; then
  boost_added_LIBS=${LIBS%" $feature_saved_LIBS"}
fi

feature_saved_LIBS="$LIBS"
if test $fftw = true ; then
  PLUMED_CHECK_PACKAGE([fftw3.h],[fftw_execute],[__PLUMED_HAS_FFTW],[fftw3],[quiet])
fi

fftw_added_LIBS=
if test "$LIBS" != "$feature_saved_LIBS"; then
  fftw_added_LIBS=${LIBS%" $feature_saved_LIBS"}
fi

# python executable: if PYTHON_BUILD_FOUND is on will store the python executable
AC_SUBST(PYTHON_BIN)
# set if PYTHON_BIN has build in its environment
AC_SUBST(PYTHON_BUILD_FOUND)

# if PYTHON_BIN is defined, it is expected to be the full path to python
# A single interpreter can serve the Python interface and embedded Python.
if test "$python" = true && test -z "$PYTHON_BIN" &&
   { test "$enable_python" = yes || test "$python_wrapper" = true || module_needs_feature PYTHON_EMBED; }; then
    AC_CHECK_PROGS([PYTHON_BIN],[python3])
fi
PLUMED_REQUIRE_FEATURE([python], [test -n "$PYTHON_BIN" && "$PYTHON_BIN" -c 'import sys; sys.exit(sys.version_info.major != 3)' >&AS_MESSAGE_LOG_FD 2>&1], [requires a usable Python 3 interpreter])
# Save the interpreter before the wrapper's separate dependencies are checked.
python_embed_bin="$PYTHON_BIN"
PYTHON_BUILD_FOUND=
if test "$python" = true && test "$python_wrapper" = true && test -n "$PYTHON_BIN" ; then
  AC_MSG_NOTICE([Python executable is $PYTHON_BIN])
  AC_MSG_CHECKING([python wrapper: support for required python modules (build>=0.4, setuptools>=68, wheel)])
# make builds the wrapper with "python -m build --no-isolation" (python/onlyBuild.sh):
# check exactly what that needs, in this interpreter, so that make never needs the network.
# The current directory is removed from sys.path, since make does not run from here:
# a directory named build (e.g. a CMake build directory) would otherwise be imported
# as an empty namespace package and pass the check.
# "import build.__main__" fails on such a namespace package, as "python -m build" does.
  testimport="
import os
import sys
sys.path[[:]] = [[p for p in sys.path if p and os.path.abspath(p) != os.getcwd()]]
if sys.version_info < (3,):
    sys.exit('PLUMED>= 2.6 only supports Python 3')
import build.__main__
from packaging.version import Version
# --skip-dependency-check (used by python/onlyBuild.sh) is in build>=0.4.0
if Version(build.__version__) < Version('0.4'):
    sys.exit('build>=0.4 is required, found ' + build.__version__)
import setuptools
from setuptools import Extension
if Version(setuptools.__version__) < Version('68'):
    sys.exit('setuptools>=68 is required, found ' + setuptools.__version__)
# setuptools>=70.1 provides bdist_wheel by itself
if Version(setuptools.__version__) < Version('70.1'):
    import wheel
"
  if echo "$testimport" | "$PYTHON_BIN" >&AS_MESSAGE_LOG_FD 2>&1;  then
     AC_MSG_RESULT([yes])
     AC_DEFINE([__PLUMED_HAS_PYTHON])
     PYTHON_BUILD_FOUND=yes
  else
     AC_MSG_RESULT([no])
     AC_MSG_WARN([cannot build the Python wrapper: $PYTHON_BIN needs the packages build>=0.4, setuptools>=68 and wheel (e.g. python -m pip install -U build setuptools wheel), see config.log])
  fi
fi
PLUMED_REQUIRE_FEATURE([python-wrapper], [test "$PYTHON_BUILD_FOUND" = yes], [requires Python 3 with the packages build>=0.4, setuptools>=68 and wheel])

if test "${PYTHON_BUILD_FOUND}" != yes; then
  #this deactivate python bin if no package was found
  PYTHON_BIN=
fi

# ==============================================================================
# KEnRef library check.
#
# Deliberately NOT PKG_CHECK_MODULES: that macro lives in pkg.m4, pkg-config's own
# aclocal file, and PLUMED does not use aclocal — there is no aclocal.m4 in this tree
# and plain `autoconf` regenerates `configure` byte-for-byte. Calling PKG_CHECK_MODULES
# here would leave it (and every AC_SUBST/AC_MSG_NOTICE nested inside it) UNEXPANDED in
# the generated configure. Plain `pkg-config` shell calls are also what the rest of this
# file already does — see the BASH_COMPLETION_DIR probe.
#
# Two flavours are accepted, the first preferred:
#   kenref_core       + external eigen3   (kenref_core.pc has `Requires: eigen3`)
#   kenref_and_eigen3                     (self-contained; Eigen headers embedded)
# ==============================================================================
AC_DEFUN([KENREF_CHECK_LIBS], [
  # PKG_CONFIG_ALLOW_SYSTEM_LIBS=1 on the --libs calls: pkg-config SUPPRESSES -L for any directory it
  # considers a system library path, and it treats the caller's LIBRARY_PATH entries as exactly that.
  # Users may put the kenref libdir on LIBRARY_PATH (so --enable-rpath records it), and
  # doing so silently reduces `pkg-config --libs kenref_core` to a bare -lkenref_core. The captured LIBS
  # then only link while LIBRARY_PATH happens to be set, which fails as soon as `make` runs in a fresh
  # shell. Forcing the flag through keeps the captured value self-contained.
  have_kenref=no
  HAVE_KENREF=no
  KENREF_LIBS=""
  KENREF_INCLUDE=""
  kenref_flavor=""

  for kenref_pair in kenref_core:kenref_plumed kenref_and_eigen3:kenref_plumed_and_eigen3; do
    kenref_core_pc=${kenref_pair%:*}
    kenref_plumed_pc=${kenref_pair#*:}
    if ! pkg-config --exists "$kenref_core_pc >= $KENREF_MIN_VERSION" "$kenref_plumed_pc" 2>/dev/null; then
      continue
    fi
    KENREF_INCLUDE=$(pkg-config --cflags "$kenref_core_pc")
    KENREF_PLUMED_INCLUDE=$(pkg-config --cflags "$kenref_plumed_pc")
    KENREF_LIBS=$(PKG_CONFIG_ALLOW_SYSTEM_LIBS=1 pkg-config --libs "$kenref_core_pc")
    kenref_save_CPPFLAGS="$CPPFLAGS"
    kenref_save_LIBS="$LIBS"
    CPPFLAGS="$CPPFLAGS -I$srcdir/src -DKENREF_DOUBLE $KENREF_PLUMED_INCLUDE $KENREF_INCLUDE"
    LIBS="$KENREF_LIBS $LIBS"
    AC_MSG_CHECKING([whether $kenref_core_pc links with the exported PLUMED interface])
    # The exported interface includes PLUMED classes whose implementations
    # are not linked until make. Check its headers separately from the core link.
    AC_COMPILE_IFELSE([AC_LANG_SOURCE([[
#include "KEnRefBias.h"
#if !__has_include("KEnRefBias_setup.cpp")
#error missing KEnRef PLUMED interface source
#endif
    ]])], [kenref_interface=yes], [kenref_interface=no])
    have_kenref=no
    if test "$kenref_interface" = yes; then
      AC_LINK_IFELSE([AC_LANG_SOURCE([[
#include "core/ModelRegistry.h"
int main() { ::kenref::bootstrapModels(); }
      ]])], [have_kenref=yes], [have_kenref=no])
    fi
    AC_MSG_RESULT([$have_kenref])
    CPPFLAGS="$kenref_save_CPPFLAGS"
    LIBS="$kenref_save_LIBS"
    if test "$have_kenref" = yes; then
      kenref_flavor="$kenref_core_pc + $kenref_plumed_pc"
      break
    fi
    KENREF_INCLUDE=""
    KENREF_PLUMED_INCLUDE=""
    KENREF_LIBS=""
  done

  if test "$have_kenref" = yes ; then
    AC_MSG_NOTICE([KEnRef: using $kenref_flavor])
    LIBS="$KENREF_LIBS $LIBS"
    HAVE_KENREF=yes

  fi
  AC_SUBST([HAVE_KENREF])
  AC_SUBST([KENREF_LIBS])
  AC_SUBST([KENREF_INCLUDE])
])dnl

# Automatic selection requires an installed library. Only --enable-kenref
# permits fetching and building it.
KENREF_MIN_VERSION=2.0.0          # floor that catches a stale/mismatched kenref_core (keep in lockstep
                                  # with KEnRef's CMake project(VERSION); v2.0.0 = model-abstraction restructure)

# The kenref module's COMPILE includes are resolved ONCE here (below, on success) and baked into
# Makefile.conf as KENREF_PLUMED_INCLUDE, so src/kenref/Makefile never calls pkg-config at parse time (which
# would fail under a `sudo make install` that re-parses this Makefile with a stripped PKG_CONFIG_PATH).
# Default empty so @KENREF_PLUMED_INCLUDE@ always substitutes, even when KEnRef is disabled.
AC_SUBST([KENREF_PLUMED_INCLUDE], [""])

kenref_module_on=no
kenref_modules=$(src/maketools/module-selection src --overrides "$PLUMED_MODULE_ENABLED" "$PLUMED_MODULE_DISABLED") ||
  AC_MSG_ERROR([invalid module selection])
case " $(echo "$kenref_modules" | tr '\n' ' ') " in
  (*" kenref "*) kenref_module_on=yes ;;
esac

# Only this option permits fetching. Broad selection skips unavailable KEnRef.
kenref_required=no
test "$enable_kenref" = yes && kenref_required=yes

if test "$kenref_module_on" = yes ; then
  # FIND OR FETCH+BUILD the core library, so `--enable-kenref` ALONE is self-sufficient (no build.sh
  #     needed). A plain pkg-config pre-check (NOT PKG_CHECK_MODULES, to dodge autoconf's result caching):
  #     if kenref_core is not already installed, clone the KEnRef repo and DELEGATE the build to its OWN
  #     build manager (CMake — core lib + the exported plumedinterface source the module compiles in-tree)
  #     — kenref knows how to build kenref. Then the authoritative
  #     KENREF_CHECK_LIBS runs once and wires the CFLAGS/LIBS. Controls: --with-kenref-src=DIR (local
  #     checkout), KENREF_GIT_URL / KENREF_GIT_TAG (clone coords), KENREF_ACCEL (SIMD of the built core).
  if pkg-config --exists "kenref_core >= $KENREF_MIN_VERSION" 2>/dev/null \
     || pkg-config --exists "kenref_and_eigen3 >= $KENREF_MIN_VERSION" 2>/dev/null ; then
    AC_MSG_NOTICE([KEnRef: found an installed kenref_core >= $KENREF_MIN_VERSION via pkg-config])
  elif test "$kenref_required" = no ; then
    case "$modules_requested" in
      (*" kenref "*) AC_MSG_ERROR([kenref was requested but kenref_core was not found; install it or use --enable-kenref to allow fetching]) ;;
    esac
    # Broad selection uses only locally available dependencies.
    AC_MSG_NOTICE([KEnRef: kenref_core not found and --enable-kenref was not given -> skipping the kenref module])
    plumed_module_disable kenref
    kenref_skipped=yes
  else
    test -n "$KENREF_GIT_URL" || KENREF_GIT_URL="https://github.com/Smith-Group/KEnRef.git"
    test -n "$KENREF_GIT_TAG" || KENREF_GIT_TAG="stable"
    AC_MSG_NOTICE([KEnRef: not installed -> fetch+build kenref_core (delegated to the KEnRef repo's CMake)])
    kn_src="$with_kenref_src"
    if test -z "$kn_src" ; then
      kn_src="$PWD/kenref-deps/src"
      if test ! -d "$kn_src/.git" ; then
        kn_git=`command -v git 2>/dev/null`
        test -n "$kn_git" || AC_MSG_ERROR([git is required to fetch KEnRef (or pass --with-kenref-src=DIR)])
        AC_MSG_NOTICE([  cloning $KENREF_GIT_URL${KENREF_GIT_TAG:+ (branch $KENREF_GIT_TAG)}])
        git clone ${KENREF_GIT_TAG:+--branch "$KENREF_GIT_TAG"} "$KENREF_GIT_URL" "$kn_src" \
          || AC_MSG_ERROR([failed to clone KEnRef from $KENREF_GIT_URL -- pass --with-kenref-src=DIR to use a local checkout])
      fi
    fi
    test -f "$kn_src/CMakeLists.txt" || AC_MSG_ERROR([--with-kenref-src='$kn_src' is not a KEnRef checkout])
    kn_cmake=`command -v cmake 2>/dev/null`
    test -n "$kn_cmake" || AC_MSG_ERROR([cmake is required to build the fetched KEnRef core])
    kn_bdir="$PWD/kenref-deps/build"
    kn_prefix="$PWD/kenref-deps/prefix"
    # Build kenref_core AND export the plumedinterface (headers + src/plumedinterface/*.cpp + kenref_plumed.pc)
    # -- KENREF_EXPORT_PLUMEDINTERFACE=ON: this PLUMED build needs that source to compile the module in-tree
    # (Option A), so it IS "asked for" here. We do NOT compile-validate it (BUILD_KENREF_PLUMED) -- that is a
    # separate opt-in the module's own `make` covers.
    AC_MSG_NOTICE([  building kenref_core + exporting plumedinterface -> $kn_prefix (delegated to KEnRef's CMake; a few minutes)])
    "$kn_cmake" -S "$kn_src" -B "$kn_bdir" -DCMAKE_BUILD_TYPE=Release \
        -DBUILD_KENREF_CORE=ON -DBUILD_KENREF_GMX=OFF -DKENREF_EXPORT_PLUMEDINTERFACE=ON \
        ${KENREF_ACCEL:+-DACCEL="$KENREF_ACCEL"} -DCMAKE_INSTALL_PREFIX="$kn_prefix" \
        ${CXX:+-DCMAKE_CXX_COMPILER="$CXX"} ${CC:+-DCMAKE_C_COMPILER="$CC"} \
        ${CXXFLAGS:+-DCMAKE_CXX_FLAGS="$CXXFLAGS"} \
        || AC_MSG_ERROR([CMake configure of KEnRef failed])
    "$kn_cmake" --build "$kn_bdir" -j || AC_MSG_ERROR([building KEnRef core failed])
    "$kn_cmake" --install "$kn_bdir" || AC_MSG_ERROR([installing KEnRef core failed])
    export PKG_CONFIG_PATH="$kn_prefix/lib/pkgconfig:$kn_prefix/share/pkgconfig:$PKG_CONFIG_PATH"
    # prefer the external-eigen flavor: surface the eigen3.pc KEnRef's CMake used (from its build cache)
    kn_eig=`sed -n 's/^Eigen3_DIR:PATH=//p' "$kn_bdir/CMakeCache.txt" 2>/dev/null`
    if test -n "$kn_eig" && test -f "$kn_eig/eigen3.pc" ; then
      export PKG_CONFIG_PATH="$kn_eig:$PKG_CONFIG_PATH"
    fi
    AC_MSG_NOTICE([KEnRef: kenref_core built; PKG_CONFIG_PATH updated for the checks below])
  fi

fi

# Everything below wires the library in. It is skipped when the module was switched off just above
# because it was only implied by --enable-modules and no library is present.
if test "$kenref_skipped" != yes && test "$kenref_module_on" = yes ; then

  # Broad selection also needs the exported interface before adding link flags.
  if test "$kenref_required" = no && ! pkg-config --exists kenref_plumed 2>/dev/null &&
     ! pkg-config --exists kenref_plumed_and_eigen3 2>/dev/null; then
    case "$modules_requested" in
      (*" kenref "*) AC_MSG_ERROR([kenref was requested but its PLUMED interface was not found; check PKG_CONFIG_PATH]) ;;
    esac
    AC_MSG_NOTICE([KEnRef: PLUMED interface not found -> skipping the kenref module])
    plumed_module_disable kenref
    kenref_skipped=yes
  fi
fi

if test "$kenref_skipped" != yes && test "$kenref_module_on" = yes ; then
  # The same link probe handles installed and explicitly fetched libraries.
  KENREF_CHECK_LIBS
  if test "$HAVE_KENREF" != yes ; then
    if test "$kenref_required" = no ; then
      case "$modules_requested" in
        (*" kenref "*) AC_MSG_ERROR([kenref was requested but the installed kenref_core is unusable; see config.log]) ;;
      esac
      AC_MSG_NOTICE([KEnRef: kenref_core unusable and --enable-kenref was not given -> skipping the kenref module])
      plumed_module_disable kenref
      kenref_skipped=yes
    else
      AC_MSG_ERROR([KEnRef requested but kenref_core >= $KENREF_MIN_VERSION could not be located even after
  fetch+build. See the build log above, or pass --with-kenref-src=DIR / set KENREF_GIT_URL.])
    fi
  fi
fi

if test "$kenref_skipped" != yes && test "$HAVE_KENREF" = yes ; then
  # The module's sources are guarded by this, so that a tree configured with --enable-modules=all but
  # without the library still compiles (the guarded translation units simply produce nothing).
  AC_DEFINE([__PLUMED_HAS_KENREF],[1],[Define to 1 if you have the KEnRef library])

  AC_MSG_NOTICE([KEnRef: module compile includes from $kenref_plumed_pc: $KENREF_PLUMED_INCLUDE])
else
  # Either neither switch was given, or the module was implied by --enable-modules and the library turned
  # out to be absent. In both cases: no dependency, no module.
  if test "$kenref_skipped" = yes ; then
    AC_MSG_NOTICE([KEnRef: module skipped (library not available and not explicitly requested).])
  else
    AC_MSG_NOTICE([KEnRef: module excluded from this configuration.])
  fi
  AC_SUBST([HAVE_KENREF],[no])
  have_kenref=no
fi

# libmetatomic requires libtorch
if test $libmetatomic = true && test "$enable_libtorch" != no ; then
  libtorch=true;
fi

#added by luigibonati
feature_saved_LIBS="$LIBS"
if test $libtorch = true ; then
  # CUDA and CPU libtorch libs have different libraries
  # first test CUDA program
  PLUMED_CHECK_CXX_PACKAGE([libtorch_cuda],[
    #include <torch/torch.h>
    #include <torch/script.h>
    #include <torch/cuda.h>
    int main() {
      std::cerr << "CUDA is available: " << torch::cuda::is_available() << std::endl;
      torch::Tensor tensor = torch::rand({2, 3});
      torch::Device device = torch::kCPU;
      device = torch::kCUDA;
      tensor.to(device);
      return 0;
    }
  ], [__PLUMED_HAS_LIBTORCH], [ torch_cpu c10 c10_cuda torch_cuda ], [true], [quiet])

  # if not found test CPU version
  if test "$__PLUMED_HAS_LIBTORCH" = no; then
  # AC_MSG_NOTICE([CUDA-enabled libtorch not found (or devices not available), trying with CPU version.])
    PLUMED_CHECK_CXX_PACKAGE([libtorch_cpu],[
    #include <torch/torch.h>
    #include <torch/script.h>
    int main() {
      torch::Tensor tensor = torch::rand({2, 3});

      return 0;
    }
  ], [__PLUMED_HAS_LIBTORCH], [ torch_cpu c10 ], [true], [quiet])
  fi
fi

torch_added_LIBS=
if test "$LIBS" != "$feature_saved_LIBS"; then
  torch_added_LIBS=${LIBS%" $feature_saved_LIBS"}
fi

feature_saved_LIBS="$LIBS"
if test $libmetatomic = true && test "$__PLUMED_HAS_LIBTORCH" = yes ; then
  # find metatomic & related libraries
  PLUMED_CHECK_CXX_PACKAGE([libmetatomic],[
    // torch header creates a lot a pedantic warnings, which we can't do anything about
    // we disable them to make finding the relevant part in the config.log easier
    #pragma GCC diagnostic push
    #pragma GCC diagnostic ignored "-Wpedantic"
    #pragma GCC diagnostic ignored "-Wunused-parameter"
    #pragma GCC diagnostic ignored "-Wfloat-equal"
    #pragma GCC diagnostic ignored "-Wfloat-conversion"
    #pragma GCC diagnostic ignored "-Wimplicit-float-conversion"
    #pragma GCC diagnostic ignored "-Wimplicit-int-conversion"
    #pragma GCC diagnostic ignored "-Wshorten-64-to-32"
    #pragma GCC diagnostic ignored "-Wsign-conversion"
    #pragma GCC diagnostic ignored "-Wold-style-cast"
    #include <torch/torch.h>
    #include <torch/script.h>
    #pragma GCC diagnostic pop
    #include <metatensor.hpp>
    #include <metatensor/torch.hpp>
    #include <metatomic/torch.hpp>
    #if METATOMIC_TORCH_VERSION_MAJOR != 0 || METATOMIC_TORCH_VERSION_MINOR != 1 || METATOMIC_TORCH_VERSION_PATCH < 12
    #error "this code is only compatible with metatomic-torch >=0.1.12,<0.2"
    #endif
    int main() {
      metatomic_torch::version();
      metatensor_torch::version();
      mts_version();
      return 0;
    }
  ], [__PLUMED_HAS_LIBMETATOMIC], [metatomic_torch metatensor_torch metatensor], [true], [quiet])
fi

metatomic_added_LIBS=
if test "$LIBS" != "$feature_saved_LIBS"; then
  metatomic_added_LIBS=${LIBS%" $feature_saved_LIBS"}
fi

m4_pushdef([PLUMED_HDF5_LINK_SOURCE], [[
  #include <hdf5.h>
  int main() {
    unsigned majnum, minnum, relnum;
    H5get_libversion(&majnum, &minnum, &relnum);
    return 0;
  }
]])
feature_saved_LIBS="$LIBS"
if test "$enable_libhdf5" != no ; then
  # distributions may install hdf5.h in a subdirectory (e.g. Debian/Ubuntu: /usr/include/hdf5/serial):
  # if it is not found as it is, the flags given by pkg-config are used
  AC_MSG_CHECKING([whether hdf5.h needs the flags of pkg-config])
  AC_COMPILE_IFELSE([AC_LANG_SOURCE([
#include <hdf5.h>
int main() { return 0; }
  ])],
  [hdf5_pkgconfig=no],
  [hdf5_pkgconfig=yes])
  if test "$hdf5_pkgconfig" = yes && pkg-config --exists hdf5 2>/dev/null ; then
    AC_MSG_RESULT([yes])
    CPPFLAGS="$CPPFLAGS `pkg-config --cflags-only-I hdf5`"
    LDFLAGS="$LDFLAGS `pkg-config --libs-only-L hdf5`"
  else
    AC_MSG_RESULT([no])
  fi
  PLUMED_CHECK_CXX_PACKAGE([libhdf5], PLUMED_HDF5_LINK_SOURCE,
                          [__PLUMED_HAS_LIBHDF5], [ hdf5 hdf5_serial ], [], [quiet])
fi
PLUMED_REQUIRE_LIBRARY([libhdf5],[LIBHDF5],[HDF5])
HDF5_LIBS=
hdf5_added_LIBS=
if test "$__PLUMED_HAS_LIBHDF5" = yes ; then
  # A successful probe can use an explicit library supplied in LIBS.
  HDF5_LIBS="$LIBS"
  if test "$LIBS" != "$feature_saved_LIBS"; then
    hdf5_added_LIBS=${LIBS%" $feature_saved_LIBS"}
    hdf5_probe_LIBS="$LIBS"
    LIBS="$hdf5_added_LIBS"
    AC_MSG_CHECKING([whether the discovered HDF5 library links on its own])
    AC_LINK_IFELSE([AC_LANG_SOURCE(PLUMED_HDF5_LINK_SOURCE)], [
      HDF5_LIBS="$hdf5_added_LIBS"
      AC_MSG_RESULT([yes])
    ], [AC_MSG_RESULT([no])])
    LIBS="$hdf5_probe_LIBS"
  fi
fi
m4_popdef([PLUMED_HDF5_LINK_SOURCE])
AC_SUBST([HDF5_LIBS])

if test "$enable_libchemfiles" != no ; then
  PLUMED_CHECK_CXX_PACKAGE([libchemfiles],[
    #include <chemfiles.hpp>
    #if CHEMFILES_VERSION_MAJOR == 0 && CHEMFILES_VERSION_MINOR < 10
    #error "PLUMED needs chemfiles 0.10 or later"
    #endif
    int main() {
      chemfiles::Frame frame;
      return static_cast<int>(frame.size());
    }
  ], [__PLUMED_HAS_LIBCHEMFILES], [chemfiles], [], [quiet])
fi
PLUMED_REQUIRE_LIBRARY([libchemfiles],[LIBCHEMFILES],[Chemfiles 0.10 or later])

feature_saved_LIBS="$LIBS"
if test $libitensor = true && test "$__PLUMED_HAS_LIBHDF5" = yes ; then
  # NOTE: ITensor headers use C++20 'requires' expressions. -fconcepts enables them on
  # GCC without forcing -std=c++20 globally. When PLUMED upgrades to -std=c++20
  # everywhere, this PLUMED_CHECK_CXXFLAG call can be removed.
  # PLUMED_CHECK_CXXFLAG([-fconcepts])

  save_CXXFLAGS="$CXXFLAGS"
  CXXFLAGS="$CXXFLAGS -fconcepts $OPENMP_CXXFLAGS"
  # A static ITensor built with HDF5 can also need its high-level library.
  case " $HDF5_LIBS " in
    (*" -lhdf5_serial "*) itensor_hdf5_hl=hdf5_serial_hl ;;
    (*) itensor_hdf5_hl=hdf5_hl ;;
  esac
  for itensor_extra_libs in "" "$itensor_hdf5_hl"; do
    PLUMED_CHECK_CXX_PACKAGE([libitensor],[
      #include <itensor/all.h>
      int main() {
        auto i = itensor::Index(2,"i");
        auto j = itensor::Index(2,"j");
        auto T = itensor::ITensor(i,j);
        return 0;
      }
    ], [__PLUMED_HAS_LIBITENSOR], [ itensor openblas $itensor_extra_libs ], [true], [quiet])
    if test "$__PLUMED_HAS_LIBITENSOR" = yes || test "$libsearch" != true ; then
      break
    fi
  done
  CXXFLAGS="$save_CXXFLAGS"
fi

ITENSOR_LIBS=
if test "$LIBS" != "$feature_saved_LIBS"; then
  ITENSOR_LIBS=${LIBS%" $feature_saved_LIBS"}
fi
AC_SUBST([ITENSOR_LIBS])

PLUMED_REQUIRE_LIBRARY([boost_serialization],[BOOST_SERIALIZATION],[Boost Serialization])
PLUMED_REQUIRE_LIBRARY([fftw],[FFTW],[FFTW])
PLUMED_REQUIRE_LIBRARY([libtorch],[LIBTORCH],[LibTorch])
PLUMED_REQUIRE_LIBRARY([libmetatomic],[LIBMETATOMIC],[LibMetatomic and LibTorch])
PLUMED_REQUIRE_LIBRARY([libitensor],[LIBITENSOR],[ITensor and HDF5])

# in non-debug mode, add -DNDEBUG
if test "$debug" = false ; then
  AC_MSG_NOTICE([Release mode, adding -DNDEBUG])
  AC_DEFINE([NDEBUG])
fi

AC_SUBST(use_debug_glibcxx)
# in debug-glibcxx mode, add -D_GLIBCXX_DEBUG
# also take note that we are using this to relax `make nmcheck`
use_debug_glibcxx=no
if test "$debug_glibcxx" = true ; then
  AC_MSG_NOTICE([Check boundaries, adding -D_GLIBCXX_DEBUG])
  AC_DEFINE([_GLIBCXX_DEBUG])
  use_debug_glibcxx=yes
fi

# this is necessary in many MPI implementations
# I leave it by default, since it seems harmless
AC_DEFINE([_REENTRANT])

# Apply embedding flags only after the selected interpreter passes the link probe.
plumed_check_python_embed() {
  if test -z "$python_embed_bin" || ! command -v "$python_embed_bin" >/dev/null 2>&1; then
    python_embed_reason="Python interpreter not found (set PYTHON_BIN)"
    return 1
  fi
  case "$(uname)" in
  (Darwin) python_embed_soext=dylib ;;
  (*) python_embed_soext=so ;;
  esac
  if ! python_embed_settings=$("$python_embed_bin" "$srcdir/extensions/python_embed.py" "$python_embed_bin" "$python_embed_soext" 2>conftest_python.err) ; then
    python_embed_reason=$(cat conftest_python.err)
    rm -f conftest_python.err
    return 1
  fi
  rm -f conftest_python.err
  python_embed_version=$(echo "$python_embed_settings" | sed -n 1p)
  python_embed_cppflags=$(echo "$python_embed_settings" | sed -n 2p)
  python_embed_libs=$(echo "$python_embed_settings" | sed -n 3p)
  cat > conftest_python.cpp <<_PLUMED_PYTHON_EOF
#include <pybind11/embed.h>
int main() {
  pybind11::scoped_interpreter interpreter;
  return 0;
}
_PLUMED_PYTHON_EOF
  python_embed_ok=no
  if eval "$CXX $CXXFLAGS $CPPFLAGS $python_embed_cppflags conftest_python.cpp -o conftest_python$EXEEXT $LDFLAGS $python_embed_libs $LIBS" >conftest_python.log 2>&1 ; then
    python_embed_ok=yes
  fi
  if test "$python_embed_ok" = no ; then
    cat conftest_python.log >&AS_MESSAGE_LOG_FD
    rm -f conftest_python*
    python_embed_reason="cannot compile and link a program embedding Python $python_embed_version (see config.log)"
    return 1
  fi
  rm -f conftest_python*
  return 0
}

PYTHON_EMBED_CPPFLAGS=
if module_needs_feature PYTHON_EMBED; then
  AC_MSG_CHECKING([for a usable Python embedding toolchain])
  python_embed_reason="Python support is disabled"
  if test "$python" = true && plumed_check_python_embed; then
    AC_MSG_RESULT([Python $python_embed_version ($python_embed_bin)])
    PYTHON_EMBED_CPPFLAGS=$python_embed_cppflags
    AC_DEFINE([__PLUMED_HAS_PYTHON_EMBED],[1],[Define to 1 if the kernel embeds Python])
  else
    AC_MSG_RESULT([no])
    AC_MSG_NOTICE([Python embedding unavailable: $python_embed_reason])
  fi
fi
AC_SUBST(PYTHON_EMBED_CPPFLAGS)

# Remove unavailable candidates before routing modules to build targets. Walk the
# hard dependencies for each root so missing capabilities propagate through USE.
modules_unavailable=$(
  printf '%s\n' "$modules_requirements" | while read -r modules_name modules_features; do
    for modules_feature in $modules_features; do
      if ! grep "^#define __PLUMED_HAS_${modules_feature} 1$" confdefs.h >/dev/null; then
        printf '%s:%s ' "$modules_name" "$modules_feature"
        break
      fi
    done
  done
)
plumed_skip_unavailable_modules
modules_unavailable=

# Test shared-library support before deciding which modules can be extensions.
bsymbolic_supported=no
if test "$shared" = true ; then
  case `(uname)` in
  (Darwin)
    AC_MSG_NOTICE([*** Special settings for dynamic libraries on OSX ***])
    AC_MSG_NOTICE([Dynamic library extension is 'dylib'])
    AC_MSG_NOTICE([LDSHARED needs special flags])
    SOEXT=dylib
    LDSHARED="$LDSHARED -dynamiclib -Wl,-headerpad_max_install_names"
  ;;
  (Linux)
    AC_MSG_NOTICE([*** Special settings for dynamic libraries on Linux ***])
    AC_MSG_NOTICE([Dynamic library extension is 'so'])
    AC_MSG_NOTICE([LDSHARED and LDFLAGS need special flags])
    SOEXT=so
    LDSHARED="$LDSHARED -shared"
    PLUMED_CHECK_LDFLAGS([-rdynamic])
    if test "$bsymbolic" = true ; then
      bsymbolic_supported=yes
      PLUMED_CHECK_LDFLAGS([-Wl,-Bsymbolic], [bsymbolic_supported=no])
    fi
  ;;
  (*)
    AC_MSG_NOTICE([*** Dynamic library only enabled on OSX and Linux ***])
  esac
else
  SOEXT=
fi

# check linking of runtime library
if test -n "$SOEXT"
then
  AC_MSG_NOTICE([Using LDSHARED='$LDSHARED'])
  AC_MSG_NOTICE([Using LDFLAGS='$LDFLAGS'])
  AC_MSG_CHECKING([whether LDSHARED can create dynamic libraries])
  rm -f conftest.*
  echo "void f(void){ return;}" > conftest.cpp
  $CXX $CXXFLAGS $CPPFLAGS -c conftest.cpp 1>/dev/null 2>/dev/null
  $LDSHARED $LDFLAGS conftest.o -o conftest.$SOEXT 1>/dev/null 2>/dev/null
  if test -f conftest.$SOEXT
  then
    AC_MSG_RESULT([yes])
  else
    AC_MSG_RESULT([no])
    AC_MSG_WARN([dynamic library will be disabled])
    SOEXT=
  fi
  rm -f conftest.*
fi
PLUMED_REQUIRE_FEATURE([shared], [test -n "$SOEXT"], [requires a linker that can create a shared library])
PLUMED_REQUIRE_FEATURE([bsymbolic], [test -n "$SOEXT" && test "$bsymbolic_supported" = yes], [requires Linux shared libraries and linker support for -Bsymbolic])
if test -z "$SOEXT"; then
  shared=false
fi

#### Modules with "toolchain: cuda" in module.yml ####
# Only when such a module is enabled: their .cu files are compiled by nvcc (or hipcc with
# --enable-hip); the kernel is still linked by the C++ compiler (LDSHARED), with the GPU runtime
# library. No Python is needed. The flags of the C++ compiler are translated by src/maketools/cuda-flags.
CUDA_COMPILER=
CUDA_FLAGS=
KERNEL_LDFLAGS=
cuda_modules=
PLUMED_NATIVE_EXTENSIONS=
AC_ARG_VAR([EXTENSION_PYTHON],[Python 3.8 or newer for building separate extensions])
AC_ARG_VAR([NVCXX],[NVIDIA C++ compiler for OpenACC extensions])
AC_ARG_VAR([ACCTARGET],[OpenACC targets for separate extensions, default gpu])
AC_ARG_VAR([NVCXXFLAGS],[additional OpenACC compiler and linker flags])
toolchain_modules=$(src/maketools/module-selection src --overrides "$PLUMED_MODULE_ENABLED" "$PLUMED_MODULE_DISABLED") ||
  AC_MSG_ERROR([invalid module selection for compiler checks])
# Follow hard dependencies so a kernel module never has to link a separate
# extension. Header-only dependencies do not affect placement.
separate_placements=
for modules_name in $toolchain_modules; do
  if test "$(plumed_module_placement "$modules_name")" = extension; then
    separate_placements="$separate_placements $modules_name:separate-placement"
  fi
done
kernel_placements=
for placement_entry in $module_placements; do
  case "$placement_entry" in
    (*=kernel) kernel_placements="$kernel_placements ${placement_entry%=kernel}" ;;
  esac
done
if test -n "$separate_placements"; then
  separate_modules=$(src/maketools/resolve-modules src "$PLUMED_MODULE_ENABLED" "$PLUMED_MODULE_DISABLED" "$kernel_placements" filter "$separate_placements") ||
    AC_MSG_ERROR([cannot place a module in the kernel when it requires a separate extension])
else
  separate_modules=
fi
separate_modules=$(printf '%s\n' "$separate_modules" | awk 'NF { printf " %s", $[]1 }')
for modules_name in $toolchain_modules; do
  modules_file=src/$modules_name/module.yml
  case " $separate_modules " in
    (*" $modules_name "*)
    if test "$shared" != true || test "$__PLUMED_HAS_DLOPEN" != yes; then
      case " $modules_requested " in
        (*" $modules_name "*)
          if test "$(src/maketools/module-header toolchain "$modules_file")" != openacc; then
            AC_MSG_NOTICE([use --with-module-placement=$modules_name=kernel to build $modules_name without shared extension support])
          fi
          ;;
      esac
      modules_unavailable="$modules_unavailable $modules_name:shared-library-support"
      continue
    fi
    case "$(src/maketools/module-header toolchain "$modules_file")" in
      cxx|cuda|python) ;;
      openacc)
        plumed_default_openacc
        AC_MSG_CHECKING([whether $NVCXX can compile and link an OpenACC program])
        cat > conftest_openacc.cpp <<_PLUMED_OPENACC_EOF
#include <openacc.h>
int main() { return acc_get_num_devices(acc_device_default); }
_PLUMED_OPENACC_EOF
        if $NVCXX $NVCXXFLAGS -acc="$ACCTARGET" conftest_openacc.cpp -o conftest_openacc$EXEEXT >&AS_MESSAGE_LOG_FD 2>&1 ; then
          AC_MSG_RESULT([yes])
        else
          AC_MSG_RESULT([no])
          rm -f conftest_openacc.cpp conftest_openacc$EXEEXT
          modules_unavailable="$modules_unavailable $modules_name:OpenACC-compiler-and-runtime"
          continue
        fi
        rm -f conftest_openacc.cpp conftest_openacc$EXEEXT
        ;;
    esac
    PLUMED_NATIVE_EXTENSIONS="$PLUMED_NATIVE_EXTENSIONS $modules_name" ;;
  esac
  if test "$(src/maketools/module-header toolchain "$modules_file")" = cuda ; then
    cuda_modules="$cuda_modules $modules_name"
  fi
done
AC_SUBST([PLUMED_NATIVE_EXTENSIONS])

plumed_probe_cuda() {
  AC_MSG_NOTICE([Modules compiled with the cuda toolchain:$cuda_modules])
  cuda_cxxflags=
  for cuda_flag in $CXXFLAGS $OPENMP_CXXFLAGS ; do
    cuda_cxxflags="$cuda_cxxflags $cuda_flag"
  done
  if test "$[]1" = hipcc ; then
    test -n "$HIPCC" || HIPCC=hipcc
    AC_MSG_CHECKING([for the HIP compiler])
    cuda_path=`command -v "$HIPCC"`
    if test -z "$cuda_path" ; then
      AC_MSG_RESULT([no])
      return 1
    fi
    AC_MSG_RESULT([$cuda_path])
    CUDA_COMPILER="$HIPCC"
    CUDA_FLAGS=$(src/maketools/cuda-flags hip-options $HIP_ARCHITECTURES | paste -sd ' ' -)
    CUDA_FLAGS="$CUDA_FLAGS "`src/maketools/cuda-flags compile hipcc $cuda_cxxflags | tr '\n' ' '`
    # hipcc does not use the C++ compiler, that may be an MPI wrapper
    if grep -q __PLUMED_HAS_MPI confdefs.h ; then
      cuda_mpi=`src/maketools/cuda-flags mpi-include $CXX` ||
        return 1
      CUDA_FLAGS="$CUDA_FLAGS $cuda_mpi"
    fi
    if test -z "$CUDA_LIBDIR" ; then
      CUDA_LIBDIR=`dirname "$cuda_path"`
      CUDA_LIBDIR=`cd "$CUDA_LIBDIR/../lib" 2>/dev/null && pwd`
    fi
    # the HIP runtime is a shared library
    cuda_runtime="shared HIP runtime (amdhip64)"
  else
    test -n "$NVCC" || NVCC=nvcc
    AC_MSG_CHECKING([for the CUDA compiler])
    cuda_path=`command -v "$NVCC"`
    if test -z "$cuda_path" ; then
      AC_MSG_RESULT([no])
      return 1
    fi
    AC_MSG_RESULT([$cuda_path])
    CUDA_COMPILER="$NVCC"
    test -n "$NVCC_CCBIN" || NVCC_CCBIN=`src/maketools/cuda-flags host-compiler $CXX`
    CUDA_FLAGS="-ccbin $NVCC_CCBIN "`src/maketools/cuda-flags compile nvcc $cuda_cxxflags | tr '\n' ' '`
    if test -z "$CUDA_LIBDIR" ; then
      CUDA_LIBDIR=$(src/maketools/cuda-flags runtime-dir so $NVCC)
    fi
    test -n "$CUDA_LIBDIR" || return 1
    # The static runtime (the default, as nvcc does) lets the kernel load also on machines
    # without the CUDA toolkit or a GPU: the driver is opened at the first use.
    if test "$with_cudart" = static ; then
      cuda_runtime="static CUDA runtime"
    else
      cuda_runtime="shared CUDA runtime"
    fi
  fi
  cuda_libs="-L$CUDA_LIBDIR $(src/maketools/cuda-flags runtime "$[]1" "$with_cudart" | paste -sd ' ' -)"
  # no -L for the directories that the linker searches anyway
  case "$CUDA_LIBDIR" in
  (/usr/lib|/usr/lib/|/usr/lib64|/usr/lib64/|/lib|/lib64|/usr/lib/*-linux-gnu|/usr/lib/*-linux-gnu/)
    cuda_libs=`echo "$cuda_libs" | sed "s|-L$CUDA_LIBDIR ||"` ;;
  esac
  CUDA_FLAGS=`echo $CUDA_FLAGS $NVCCFLAGS`
  AC_MSG_NOTICE([Using CUDA_COMPILER='$CUDA_COMPILER'])
  AC_MSG_NOTICE([Using CUDA_FLAGS='$CUDA_FLAGS'])
  AC_MSG_CHECKING([whether $CUDA_COMPILER compiles and the C++ compiler links with the $cuda_runtime])
  rm -f conftest*
  cat > conftest_cuda.cu <<_PLUMED_CUDA_EOF
#ifdef __HIP__
#include <hip/hip_runtime.h>
#define cudaGetDeviceCount hipGetDeviceCount
#else
#include <cuda_runtime.h>
#endif
__global__ void plumed_conftest_kernel(int*x) { *x = 1; }
int plumed_conftest_cuda() {
  int n = 0;
  plumed_conftest_kernel<<<1, 1>>>(nullptr);
  return static_cast<int>(cudaGetDeviceCount(&n));
}
_PLUMED_CUDA_EOF
  cat > conftest_main.cpp <<_PLUMED_CUDA_EOF
int plumed_conftest_cuda();
int main() { return plumed_conftest_cuda(); }
_PLUMED_CUDA_EOF
  cuda_ok=no
  if eval "$CUDA_COMPILER $CUDA_FLAGS $CPPFLAGS -c conftest_cuda.cu -o conftest_cuda.o" >conftest_cuda.log 2>&1 &&
     eval "$CXX $CXXFLAGS $CPPFLAGS -c conftest_main.cpp -o conftest_main.o" >>conftest_cuda.log 2>&1 &&
     eval "$CXX $CXXFLAGS conftest_main.o conftest_cuda.o -o conftest_cuda$EXEEXT $LDFLAGS $cuda_libs $LIBS" >>conftest_cuda.log 2>&1 ; then
    cuda_ok=yes
  fi
  AC_MSG_RESULT([$cuda_ok])
  if test "$cuda_ok" = no ; then
    cat conftest_cuda.log >&AS_MESSAGE_LOG_FD
    rm -f conftest*
    return 1
  fi
  rm -f conftest*

}
EXTENSION_CUDA_BACKEND=nvcc
if test -n "$cuda_modules" || test "$enable_hip" = yes; then
  cuda_saved_libdir=$CUDA_LIBDIR
  cuda_backends=$(src/maketools/cuda-flags backends "$enable_hip" "$NVCC" "$cuda_saved_libdir") ||
    AC_MSG_ERROR([cannot determine CUDA toolchain candidates])
  for cuda_backend in $cuda_backends; do
    CUDA_LIBDIR=$cuda_saved_libdir
    if plumed_probe_cuda "$cuda_backend"; then
      EXTENSION_CUDA_BACKEND=$cuda_backend
      break
    fi
    CUDA_COMPILER=
  done
  PLUMED_REQUIRE_FEATURE([hip], [test -n "$CUDA_COMPILER"], [requires a usable HIP compiler and runtime])
  if test -z "$CUDA_COMPILER"; then
    CUDA_FLAGS=
    for modules_name in $cuda_modules; do
      modules_unavailable="$modules_unavailable $modules_name:CUDA-or-HIP-compiler-and-runtime"
    done
  fi
fi
if test -n "$PLUMED_NATIVE_EXTENSIONS"; then
  test -n "$EXTENSION_PYTHON" || EXTENSION_PYTHON=python3
  if ! plumed_usable_extension_python "$EXTENSION_PYTHON" >&AS_MESSAGE_LOG_FD 2>&1; then
    for modules_name in $PLUMED_NATIVE_EXTENSIONS; do
      case " $modules_unavailable " in
        (*" $modules_name:"*) continue ;;
      esac
      modules_unavailable="$modules_unavailable $modules_name:Python-3.8-or-newer"
    done
  fi
fi
plumed_skip_unavailable_modules
for modules_name in $PLUMED_NATIVE_EXTENSIONS; do
  case " $PLUMED_MODULE_DISABLED " in
    (*" $modules_name "*)
      PLUMED_NATIVE_EXTENSIONS=$(echo "$PLUMED_NATIVE_EXTENSIONS" | sed "s/ $modules_name / /g; s/ $modules_name$//")
      ;;
  esac
done
AC_SUBST(EXTENSION_CUDA_BACKEND)
AC_SUBST(CUDA_LIBDIR)
AC_SUBST(NVCCFLAGS)
AC_SUBST(HIP_ARCHITECTURES)
AC_SUBST(with_cudart)
AC_SUBST(python_embed_bin)
# Only modules remaining in the kernel contribute their CUDA runtime to it.
for modules_name in $cuda_modules; do
  case " $PLUMED_NATIVE_EXTENSIONS $PLUMED_MODULE_DISABLED " in
    (*" $modules_name "*) continue ;;
  esac
  LIBS="$LIBS $cuda_libs"
  # The host may hold GPU memory after the PLUMED wrapper closes the kernel.
  if test "$(uname)" = Linux; then
    KERNEL_LDFLAGS="-Wl,-z,nodelete"
  fi
  break
done
AC_SUBST(CUDA_COMPILER)
AC_SUBST(CUDA_FLAGS)
AC_SUBST(KERNEL_LDFLAGS)

# Optional probes prepend their library flags. Drop those contributions when
# their consumers live entirely in separate extensions or were skipped.
# Preserve an explicit feature switch when no module consumes the feature.
kernel_requirements=$(src/maketools/module-selection src --overrides "$PLUMED_MODULE_ENABLED" "$PLUMED_MODULE_DISABLED" requirements) ||
  AC_MSG_ERROR([cannot read final module requirements])
module_feature_location() {
  printf '%s\n' "$kernel_requirements" | while read -r requirement_module requirement_features; do
    case " $requirement_features " in
      (*" $[]1 "*)
        case " $PLUMED_NATIVE_EXTENSIONS " in
          (*" $requirement_module "*) echo extension ;;
          (*) echo kernel ;;
        esac ;;
    esac
  done
}
remove_non_kernel_feature() {
  feature_name=$[]1
  feature_libs=$[]2
  feature_locations=$(module_feature_location "$feature_name")
  case "$feature_locations" in
    (*kernel*) return ;;
    ("") test "${3-no}" != yes || return ;;
  esac
  # The compiler/linker for the extension probes this feature separately.
  feature_define="__PLUMED_HAS_${feature_name}"
  sed "/^#define $feature_define /d" confdefs.h > confdefs.tmp &&
    mv confdefs.tmp confdefs.h
  if test -n "$feature_libs"; then
    case "$LIBS" in
      (*"$feature_libs "*) LIBS=${LIBS%%"$feature_libs "*}${LIBS#*"$feature_libs "} ;;
    esac
  fi
}
remove_non_kernel_feature BOOST_SERIALIZATION "$boost_added_LIBS" "${enable_boost_serialization-no}"
remove_non_kernel_feature FFTW "$fftw_added_LIBS" "${enable_fftw-no}"
remove_non_kernel_feature LIBMETATOMIC "$metatomic_added_LIBS" "${enable_libmetatomic-no}"
# A kernel build of metatomic uses the Torch libraries even if other Torch
# modules are routed separately.
case "$(module_feature_location LIBMETATOMIC)" in
  (*kernel*) ;;
  (*) remove_non_kernel_feature LIBTORCH "$torch_added_LIBS" "${enable_libtorch-no}" ;;
esac
# Retain Torch registration libraries when their modules are in the kernel.
case "$(module_feature_location LIBTORCH) $(module_feature_location LIBMETATOMIC)" in
  (*kernel*) PLUMED_CHECK_LDFLAGS([-Wl,--no-as-needed]) ;;
esac
remove_non_kernel_feature LIBITENSOR "$ITENSOR_LIBS" "${enable_libitensor-no}"
remove_non_kernel_feature LIBHDF5 "$hdf5_added_LIBS"
remove_non_kernel_feature KENREF "$KENREF_LIBS"
case "$(module_feature_location KENREF)" in
  (*kernel*)
    # With --enable-rpath, include the directories configured by pkg-config.
    for kenref_flag in $KENREF_LIBS; do
      case "$kenref_flag" in
        (-L*)
          kenref_libdir=${kenref_flag#-L}
          case ":$LIBRARY_PATH:" in
            (*":$kenref_libdir:"*) ;;
            (*) LIBRARY_PATH="$kenref_libdir${LIBRARY_PATH:+:$LIBRARY_PATH}" ;;
          esac ;;
      esac
    done
    export LIBRARY_PATH ;;
esac

case "$(module_feature_location PYTHON_EMBED)" in
  (*kernel*) LIBS="$LIBS $python_embed_libs" ;;
  (*) remove_non_kernel_feature PYTHON_EMBED ""
      PYTHON_EMBED_CPPFLAGS= ;;
esac


#### Options for dynamic library to work properly ####
AC_SUBST(SOEXT)
AC_SUBST(LDSHARED)
AC_SUBST(LDSHARED_WRAPPER)
AC_SUBST(LD_MAIN_RUNPATH)
# these are libraries that should be linked also to MD engines
AC_SUBST(STATIC_LIBS)

AC_SUBST(MPIEXEC)
AC_SUBST([EXTENSION_RPATH], ["$rpath"])

LD_MAIN_RUNPATH=
LDSHARED_WRAPPER=$LDSHARED
if test "$SOEXT" = so && test "$__PLUMED_HAS_DLOPEN" = yes; then
    # Keep calls between wrapper entry points within that wrapper on ELF.
    plumed_save_LDFLAGS="$LDFLAGS"
    LDFLAGS="$LDFLAGS -Wl,-Bsymbolic-functions"
    AC_LINK_IFELSE([AC_LANG_PROGRAM([])],
        [LDSHARED_WRAPPER="$LDSHARED_WRAPPER -Wl,-Bsymbolic-functions"])
    LDFLAGS="$plumed_save_LDFLAGS"
fi
wrapper_dtags=
if test -n "$SOEXT" && test "$rpath" = true && test "$(uname)" = Linux; then
    rm -f conftest.*
    echo "void f(void){ return;}" > conftest.cpp
    $CXX $CXXFLAGS $CPPFLAGS -c conftest.cpp 1>/dev/null 2>/dev/null
    # Empty path components would make the loader search the working directory.
    runtime_path=`printf '%s\n' "$libdir:$LIBRARY_PATH" | sed 's/::*/:/g; s/^://; s/:$//'`
    rm -f conftest.$SOEXT
    readelf=""
    AC_CHECK_PROG([readelf],[readelf],[found])
    if test "$readelf" = found ; then
      test_LDSHARED="$LDSHARED -Wl,-R -Wl,/some/random/dir/"
      $test_LDSHARED $LDFLAGS conftest.o -o conftest.$SOEXT 1>/dev/null 2>/dev/null
      if readelf -d conftest.$SOEXT | grep RPATH | grep -q /some/random/dir ; then
        # RPATH takes precedence over LD_LIBRARY_PATH: the executables of the build tree would then
        # load the kernel installed in $libdir (e.g. an older version) instead of their own one,
        # even after sourcing sourceme.sh. Ask the linker for RUNPATH instead, if it can.
        rm -f conftest.$SOEXT
        test_LDSHARED="$LDSHARED -Wl,--enable-new-dtags -Wl,-R -Wl,/some/random/dir/"
        $test_LDSHARED $LDFLAGS conftest.o -o conftest.$SOEXT 1>/dev/null 2>/dev/null
        if test -f conftest.$SOEXT && readelf -d conftest.$SOEXT | grep RUNPATH | grep -q /some/random/dir ; then
          LD_MAIN_RUNPATH="-Wl,--enable-new-dtags -Wl,-R -Wl,\"$runtime_path\""
          wrapper_dtags="-Wl,--enable-new-dtags "
          LDSHARED="$LDSHARED $LD_MAIN_RUNPATH"
          AC_MSG_NOTICE([Enabling RUNPATH (with --enable-new-dtags)])
        else
          LD_MAIN_RUNPATH="-Wl,-R -Wl,\"$runtime_path\""
          LDSHARED="$LDSHARED $LD_MAIN_RUNPATH"
          AC_MSG_NOTICE([Enabling RPATH])
          AC_MSG_WARN([with RPATH the executables of the build tree load the kernel installed in $libdir, if there is one, also after sourcing sourceme.sh])
        fi
      elif readelf -d conftest.$SOEXT | grep RUNPATH | grep -q /some/random/dir ; then
        LD_MAIN_RUNPATH="-Wl,-R -Wl,\"$runtime_path\""
        LDSHARED="$LDSHARED $LD_MAIN_RUNPATH"
        AC_MSG_NOTICE([Enabling RUNPATH])
      else
        AC_MSG_WARN([-R option seems not working, disabling rpath])
      fi
    else
      AC_MSG_WARN([readelf not available, no way to set rpath])
    fi
    rm -f conftest.*
    if test -n "$LD_MAIN_RUNPATH" ; then
      # The wrapper and kernel live together in both the build tree and the install.
      # Keep the configured paths for dependencies of the wrapper, such as libstdc++.
      # Make reduces the doubled dollar before the shell sees the quoted token.
      wrapper_runpath="'\$\$ORIGIN'"
      if test -n "$runtime_path"; then
        wrapper_runpath="$wrapper_runpath:\"$runtime_path\""
      fi
      LDSHARED_WRAPPER="$LDSHARED_WRAPPER ${wrapper_dtags}-Wl,-R,$wrapper_runpath"
    fi
fi
PLUMED_REQUIRE_FEATURE([rpath], [test -n "$LD_MAIN_RUNPATH"], [requires Linux shared libraries and linker support for runtime paths])
#### Options for dynamic library to work properly ####

AC_SUBST(make_doc)
make_doc=no
if test "$doc" = true
then

make_doc=yes

### Look for doxygen
AC_CHECK_PROG([doxygen],[doxygen],[found])
if test "$doxygen" = found
then
  doxygen_version=`doxygen --version | awk 'BEGIN{FS="."}{if($1>1 || ($1==1 && $2>=8)) print "ok"}'`
  if test "$doxygen_version" = ok
  then
    AC_MSG_NOTICE([Doxygen version is fine])
  else
    AC_MSG_WARN([Doxygen version is <1.8])
    make_doc=no
  fi
  AC_CHECK_PROG([dot],[dot],[found])
  if test "$dot" != found
  then
    AC_MSG_WARN([You will not be able to see diagrams in the manual])
  fi
else
  make_doc=no
fi
fi

if test "$make_doc" = yes
then
  AC_MSG_NOTICE([Manuals will be generated])
else
  AC_MSG_NOTICE([Manuals will not be generated])
fi
PLUMED_REQUIRE_FEATURE([doc], [test "$make_doc" = yes], [requires Doxygen 1.8 or newer])

AC_SUBST(make_pdfdoc)
make_pdfdoc=""
if test "$pdfdoc" = true && test "$make_doc" = yes
then
  AC_MSG_NOTICE([A PDF version of the manual will be generated])
  make_pdfdoc=yes
else
  AC_MSG_NOTICE([A PDF version of the manual will not be generated])
  make_pdfdoc=no
fi

AC_SUBST(program_can_run)
program_can_run=""
AC_MSG_CHECKING([whether a program can be run on this machine])
AC_RUN_IFELSE([AC_LANG_SOURCE([
#ifdef __PLUMED_HAS_MPI
#include <mpi.h>
#endif
// notice that [[]] is required to cheat autoconf
int main(int argc,char*argv[[]]){
#ifdef __PLUMED_HAS_MPI
// this emulates what happens when plumed
// is compiled with mpi and invoked with --no-mpi
  if(argc==10){
    MPI_Init(&argc,&argv);
    return MPI_Finalize();
  }
#endif
  return 0;
}
])],
  [ program_can_run=yes ; AC_MSG_RESULT([yes]) ],
  [ program_can_run=no ; AC_MSG_RESULT([no]) ],
  [ program_can_run=no ; AC_MSG_RESULT([no (cross compiling)]) ]
)

if test $mpi_found = ok ; then
AC_SUBST(program_can_run_mpi)
program_can_run_mpi=""
AC_MSG_CHECKING([whether a program compiled with mpi can be run on this machine])
AC_RUN_IFELSE([AC_LANG_SOURCE([
#ifdef __PLUMED_HAS_MPI
#include <mpi.h>
#endif
// notice that [[]] is required to cheat autoconf
int main(int argc,char*argv[[]]){
#ifdef __PLUMED_HAS_MPI
  MPI_Init(&argc,&argv);
  return MPI_Finalize();
#endif
  return 0;
}
])],
  [ program_can_run_mpi=yes ; AC_MSG_RESULT([yes]) ],
  [ program_can_run_mpi=no ; AC_MSG_RESULT([no]) ],
  [ program_can_run_mpi=no ; AC_MSG_RESULT([no (cross compiling)]) ]
)
fi

if test $mpi_found = ok ; then
  if test -n "$MPIEXEC" ; then
    AC_MSG_NOTICE([Regtest suite will use $MPIEXEC command to run MPI tests])
  else
    AC_MSG_NOTICE([Regtest suite will use env var PLUMED_MPIRUN to run MPI tests (default: mpirun)])
  fi
fi

if test "$SOEXT" = "dylib" ; then
  use_absolute_soname=yes
else
  use_absolute_soname=no
fi

AC_SUBST(use_absolute_soname)
if test "$absolute_soname" = true ; then
  if test "$SOEXT" = "dylib" ; then
    AC_MSG_WARN([--enable-absolute-soname has no effect on OSX])
  else
    AC_MSG_NOTICE([enabling absolute soname. Full path will be hardcoded in plumed library soname])
    use_absolute_soname=yes
  fi
fi

if test "$absolute_install_name" = false ; then
  if test "$SOEXT" = "so" ; then
    AC_MSG_WARN([--disable-absolute-install-name has no effect on Linux])
  else
    AC_MSG_NOTICE([enabling relative install_name. You will have to set DYLD_LIBRARY_PATH yor plumed libraries to be found at runtime])
    use_absolute_soname=no
  fi
fi
PLUMED_REQUIRE_FEATURE([absolute-install-name], [test "$SOEXT" = dylib && test "$use_absolute_soname" = yes], [requires a macOS shared library])

AC_SUBST(use_loader_path)
if test "$SOEXT" = "dylib" ; then
  if test "$loader_path" = true ; then
    use_loader_path=yes
  else
    use_loader_path=no
  fi
else
  use_loader_path=no
fi
PLUMED_REQUIRE_FEATURE([loader-path], [test "$use_loader_path" = yes], [requires a macOS shared library])

#### This further tests are required to allow linking with non c++ compiler
AC_MSG_NOTICE([PLUMED seems to be configured properly!])
AC_MSG_NOTICE([**************************])
AC_SUBST(LD_RO)
LD_RO=
if test "$ld_r" = true ; then
for test_LD_RO in "$($CXX --print-prog-name=ld) -r -o" "$CXX -Wl,-r -o" "ld -r -o"
do
  AC_MSG_CHECKING([whether C++ objects can be grouped with $test_LD_RO])

  rm -f conftest*

  cat << EOF > conftest-main.cpp
  void f(void);
  int main(int argc,char**argv){ f(); return 0; }
EOF
  cat << EOF > conftest-f.cpp
  void g(void);
  void f(void){ g(); }
EOF
  cat << EOF > conftest-g.cpp
  void g(void){ return; }
EOF

  $CXX $CXXFLAGS -c conftest-main.cpp 1> /dev/null 2> /dev/null
  $CXX $CXXFLAGS -c conftest-f.cpp 1> /dev/null 2> /dev/null
  $CXX $CXXFLAGS -c conftest-g.cpp 1> /dev/null 2> /dev/null

  $test_LD_RO conftest-both.o conftest-f.o conftest-g.o 1> /dev/null 2> /dev/null

  $CXX $CXXFLAGS -o conftest.exe conftest-main.o conftest-both.o 1> /dev/null 2> /dev/null

  if test -f conftest.exe
  then
    AC_MSG_RESULT([yes])
    LD_RO="$test_LD_RO"
    break
  else
    AC_MSG_RESULT([no])
  fi
done

fi
PLUMED_REQUIRE_FEATURE([ld-r], [test -n "$LD_RO"], [requires a linker that can group object files])

AC_SUBST(AR_CR)
AR_CR=
if test "$ar_cr" = true ; then
for test_AR_CR in "$($CXX --print-prog-name=ar) cr" "ar cr"
do
  AC_MSG_CHECKING([whether static libraries can be created with $test_AR_CR])

  rm -f conftest*

  cat << EOF > conftest-main.cpp
  void f(void);
  int main(int argc,char**argv){ f(); return 0; }
EOF
  cat << EOF > conftest-f.cpp
  void g(void);
  void f(void){ g(); }
EOF
  cat << EOF > conftest-g.cpp
  void g(void){ return; }
EOF

  $CXX $CXXFLAGS -c conftest-main.cpp 1> /dev/null 2> /dev/null
  $CXX $CXXFLAGS -c conftest-f.cpp 1> /dev/null 2> /dev/null
  $CXX $CXXFLAGS -c conftest-g.cpp 1> /dev/null 2> /dev/null

  $test_AR_CR conftest-both.a conftest-f.o conftest-g.o 1> /dev/null 2> /dev/null

  $CXX $CXXFLAGS -o conftest.exe conftest-main.o conftest-both.a 1> /dev/null 2> /dev/null

  if test -f conftest.exe
  then
    AC_MSG_RESULT([yes])
    AR_CR="$test_AR_CR"
    break
  else
    AC_MSG_RESULT([no])
  fi
done

fi
PLUMED_REQUIRE_FEATURE([ar-cr], [test -n "$AR_CR"], [requires ar and a linker that can read its archives])

make_static_archive=no
AC_SUBST(make_static_archive)

if test "${static_archive}" = true ; then
  if test -z "$LD_RO" || test -z "$AR_CR" ; then
    AC_MSG_WARN([no way to create a static archive if ld -ro or ar cr do not work])
    static_archive=false
  fi
fi

if test "${static_archive}" = true ; then
  AC_MSG_CHECKING([whether static-object constructors can be linked from a static archive])

  magic_token=c1bc476d093a3a5c67b4530e6c54c633593fe9aa
  rm -f conftest-*

  cat << EOF > conftest-main.cpp
  void f(void);
  int main(int argc,char**argv){ f(); return 0; }
EOF
  cat << EOF > conftest-f.cpp
  void f(void){ return; }
EOF
  cat << EOF > conftest-g.cpp
#include <iostream>
  class g{
    public:
    g(){ std::cout<<"$magic_token\n"; }
  } init;
EOF

  $CXX $CXXFLAGS -c conftest-main.cpp 1> /dev/null 2> /dev/null
  $CXX $CXXFLAGS -c conftest-f.cpp 1> /dev/null 2> /dev/null
  $CXX $CXXFLAGS -c conftest-g.cpp 1> /dev/null 2> /dev/null

  $LD_RO conftest-both.o conftest-f.o conftest-g.o 1> /dev/null 2> /dev/null
# linking the previously merged objects should work:
  $AR_CR conftest-both.a conftest-both.o 1> /dev/null 2> /dev/null
# something like the following, instead, should not work:
#  $AR_CR conftest-both.a conftest-f.o conftest-g.o 1> /dev/null 2> /dev/null
#
  $CXX $CXXFLAGS -o conftest.exe conftest-main.o conftest-both.a 1> /dev/null 2> /dev/null
  if grep -q $magic_token ./conftest.exe ; then
    AC_MSG_RESULT([yes])
    make_static_archive=yes
  else
    AC_MSG_RESULT([no])
  fi
fi
PLUMED_REQUIRE_FEATURE([static-archive], [test "$make_static_archive" = yes], [requires a usable static library with linked object constructors])

if test "${static_patch}" = true ; then

AC_MSG_NOTICE([I will now check if C++ objects can be linked by C/Fortran compilers])
AC_MSG_NOTICE([This is relevant if you want to use plumed patch --static on a non-C++ code])

for compiler in CC FC
do
  rm -f conftest.* conftest-main.*
  eval compexe=\$$compiler
  if test -n "$compexe" ; then
    case $compiler in
    (CC)
      name=C
      cat << EOF > conftest-main.c
int main(int argc,char**argv){
  return 0;
}
EOF
      $CC -c conftest-main.c
    ;;
    (FC)
      name=FORTRAN
      cat << EOF > conftest-main.f90
       program main
       integer i
       end program main
EOF
      $FC -c conftest-main.f90
    ;;
    esac
    cat << EOF > conftest.cpp
#include <iostream>
void f(void){
  std::cout<<"ciao";return;
}
EOF
    $CXX $CXXFLAGS -c conftest.cpp
# start search:
    found=
    if test "${libsearch}" = true ; then
      testlibs="-lstdc++ -lc++ -lmpi_cxx"
    else
      testlibs=""
    fi
    for testlib in "" $testlibs ; do
      comment=
      test -n "$testlib" && comment=" with library $testlib"
      AC_MSG_CHECKING([whether $name can link a C++ object$comment])
      $compexe conftest.o conftest-main.o $LDFLAGS $testlib $LIBS -o conftest.exe 1>/dev/null 2>/dev/null
      if test -f conftest.exe
      then
        found=yes
        AC_MSG_RESULT([yes])
        LIBS="$testlib $LIBS"
        break
      else
        AC_MSG_RESULT([no])
      fi
    done
    if test -z "$found" ; then
      PLUMED_REQUIRE_FEATURE([static-patch], [false], [requires the configured $name compiler to link C++ objects])
      AC_MSG_WARN([You might have problems linking $name programs.])
      AC_MSG_WARN([Please add c++ library to LIBS])
    fi
  else
    AC_MSG_NOTICE([$compiler compiler not configured])
  fi
  rm -f conftest.* conftest-main.*
done

else
AC_MSG_NOTICE([Skipping the C and Fortran link checks for static patching])
fi

if test "$prefix" = NONE
then
  prefix=/usr/local
fi

pkgconfig_bin=""

AC_PATH_PROGS(pkgconfig_bin,pkg-config)

if test -z "$BASH_COMPLETION_DIR" && test -n "$pkgconfig_bin"; then
  if test "$prefix" = "$(pkg-config --variable=prefix bash-completion 2>/dev/null)"
  then
    AC_MSG_NOTICE([bash-completion is installed on the same prefix where plumed will be installed])
    if pkg-config --variable=completionsdir bash-completion 2>/dev/null >/dev/null ; then
      BASH_COMPLETION_DIR="$(pkg-config --variable=completionsdir  bash-completion 2>/dev/null)"
    fi
  else
    AC_MSG_NOTICE([bash-completion is not installed or it is installed on a different prefix])
    pkgconfig_bin=""
  fi
fi

if test -n "$BASH_COMPLETION_DIR"
then
  AC_MSG_NOTICE([bash completion for plumed will be installed in $BASH_COMPLETION_DIR])
else
  AC_MSG_NOTICE([bash completion for plumed will not be installed])
fi

AC_SUBST(BASH_COMPLETION_DIR)

AC_ARG_PROGRAM


# version modified to work in shell script instead of makefile:
program_transform_name_sh=$(echo "${program_transform_name}" | sed 's:\$\$:$:g')
program_name=$(echo plumed | sed "$program_transform_name_sh")
AC_SUBST(program_name)
AC_DEFINE_UNQUOTED([__PLUMED_PROGRAM_NAME],["$program_name"])
AC_DEFINE_UNQUOTED([__PLUMED_SOEXT],["$SOEXT"])

if test "$(echo "$program_name" | tr '[A-Z]' '[a-z]')" != "$(echo "$program_name" | tr '[A-Z]' '[a-z]' | sed 's/wrapper$//')" ; then
  AC_MSG_ERROR([$program_name is not a valid program name (should not terminate with Wrapper)])
fi
if test "$(echo "$program_name" | tr '[A-Z]' '[a-z]')" != "$(echo "$program_name" | tr '[A-Z]' '[a-z]' | sed 's/kernel$//')" ; then
  AC_MSG_ERROR([$program_name is not a valid program name (should not terminate with Kernel)])
fi
if test "$(echo "$program_name" | tr '[A-Z]' '[a-z]')" != "$(echo "$program_name" | tr '[A-Z]' '[a-z]' | sed 's/-patch$//')" ; then
  AC_MSG_ERROR([$program_name is not a valid program name (should not terminate with -patch)])
fi
if test "$(echo "$program_name" | tr '[A-Z]' '[a-z]')" != "$(echo "$program_name" | tr '[A-Z]' '[a-z]' | sed 's/-config$//')" ; then
  AC_MSG_ERROR([$program_name is not a valid program name (should not terminate with -config)])
fi

AC_MSG_NOTICE([**** PLUMED will be installed using the following paths:])
AC_MSG_NOTICE([**** prefix: $prefix])
if test "$exec_prefix" = NONE ; then
  exec_prefix_='${prefix}'
else
  exec_prefix_="${exec_prefix}"
fi
AC_MSG_NOTICE([**** exec_prefix: $exec_prefix_])
AC_MSG_NOTICE([**** bindir: $bindir])
AC_MSG_NOTICE([**** libdir: $libdir])
AC_MSG_NOTICE([**** includedir: $includedir])
AC_MSG_NOTICE([**** datarootdir: $datarootdir])
AC_MSG_NOTICE([**** datadir: $datadir])
AC_MSG_NOTICE([**** docdir: ${datarootdir}/doc/$program_name])
AC_MSG_NOTICE([**** htmldir: $htmldir])
AC_MSG_NOTICE([**** Executable will be named $program_name])
AC_MSG_NOTICE([**** As of PLUMED 2.5, you cannot change paths anymore during "make install"])
AC_MSG_NOTICE([**** Please configure and make clean to change the prefix])

if test -z "$BASH_COMPLETION_DIR" ; then
  AC_MSG_WARN([**** Bash completion for plumed will not be installed, please add the following two lines to your bashrc])
  AC_MSG_WARN([**** _$program_name() { eval "\$($program_name --no-mpi completion 2>/dev/null)";}])
  AC_MSG_WARN([**** complete -F _$program_name -o default -o filenames $program_name])
fi

if test $mpi = true; then
  if test $mpi_found = ok; then
    AC_MSG_NOTICE([**** PLUMED will be compiled using MPI])
  else
    AC_MSG_WARN([**** PLUMED will NOT be compiled using MPI because MPI have not been found!])
  fi
else
    AC_MSG_NOTICE([**** PLUMED will be compiled without MPI])
fi

if test $program_can_run = no ; then
  AC_MSG_WARN([plumed executable will not run on this machine])
  AC_MSG_WARN([to patch an MD code use 'plumed-patch'])
elif test $mpi_found = ok ; then
  if test $program_can_run_mpi = no ; then
    AC_MSG_WARN([plumed executable will not run on this machine])
    AC_MSG_WARN([unless you invoke it as 'plumed --no-mpi'])
    AC_MSG_WARN([all command line tools are thus available as 'plumed --no-mpi name-of-the-tool'])
    AC_MSG_WARN([e.g. 'plumed --no-mpi driver'])
    AC_MSG_WARN([to patch an MD code use 'plumed --no-mpi patch'])
    AC_MSG_WARN([(notice that MPI will be available anyway in the patched code)])
  fi
fi

AC_SUBST(build_dir)
build_dir=`pwd`



# Library probes can remove modules; never silently re-enable unavailable ones.
src/maketools/resolve-modules src "$PLUMED_MODULE_ENABLED" "$PLUMED_MODULE_DISABLED" "$modules_excluded" check ||
  AC_MSG_ERROR([module dependencies are not satisfied after feature checks])
modules_final=$(src/maketools/module-selection src --overrides "$PLUMED_MODULE_ENABLED" "$PLUMED_MODULE_DISABLED") ||
  AC_MSG_ERROR([cannot report enabled modules])
modules_final=$(echo "$modules_final" | tr '\n' ' ')
AC_MSG_NOTICE([Enabled modules: $modules_final])

if test -n "$PLUMED_NATIVE_EXTENSIONS"; then
  if test -z "$SOEXT" || test "$__PLUMED_HAS_DLOPEN" != yes; then
    AC_MSG_ERROR([separate modules require shared libraries and dynamic loading:$PLUMED_NATIVE_EXTENSIONS])
  fi
  for modules_name in $PLUMED_NATIVE_EXTENSIONS; do
    plumed_module_disable "$modules_name"
  done
  src/maketools/resolve-modules src "$PLUMED_MODULE_ENABLED" "$PLUMED_MODULE_DISABLED" "$PLUMED_NATIVE_EXTENSIONS" check ||
    AC_MSG_ERROR([a kernel module depends on a separate extension])
  AC_MSG_NOTICE([Separate modules:$PLUMED_NATIVE_EXTENSIONS])
fi

# Normalize the two persistent override lists; no module state files are written.
PLUMED_MODULE_ENABLED=$(echo "$PLUMED_MODULE_ENABLED" | xargs)
PLUMED_MODULE_DISABLED=$(echo "$PLUMED_MODULE_DISABLED" | xargs)
AC_SUBST([PLUMED_MODULE_ENABLED])
AC_SUBST([PLUMED_MODULE_DISABLED])

# This is to replace tags in Makefile.conf.in
# saving the result to Makefile.conf
AC_CONFIG_FILES([Makefile.conf sourceme.sh])
# This is to have the stamp-h file up to date
# The date of this file keeps track of when Makefile.conf and sourceme.sh have been updated
AC_CONFIG_FILES([stamp-h], [echo timestamp > stamp-h])

#small report for the final configuaration, useful to inspects flags in the CI
AC_MSG_NOTICE([Reporting the configuration:])
AC_MSG_NOTICE([Final CXX:         $CXX])
AC_MSG_NOTICE([Final CXXFLAGS:    $CXXFLAGS])
AC_MSG_NOTICE([Final CPPFLAGS:    $CPPFLAGS])
AC_MSG_NOTICE([Final CFLAGS:      $CFLAGS])
AC_MSG_NOTICE([Final LDFLAGS:     $LDFLAGS])
AC_MSG_NOTICE([Final LIBS:        $LIBS])
AC_MSG_NOTICE([Final STATIC_LIBS: $STATIC_LIBS])
AC_MSG_NOTICE([Final LD:          $LD])
AC_MSG_NOTICE([Final LDSHARED:    $LDSHARED])
AC_MSG_NOTICE([Final SOEXT:       $SOEXT])

AC_OUTPUT
