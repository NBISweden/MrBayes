#                                               -*- Autoconf -*-
# Process this file with autoconf to produce a configure script.

AC_PREREQ([2.72])
AC_INIT([MrBayes],[3.2.11-dev])

AC_CONFIG_AUX_DIR([autotools])
AC_CONFIG_MACRO_DIRS([autotools])
# Fail at autoreconf time if pkg.m4 (from pkg-config or pkgconf) wasn't found.
m4_pattern_forbid([^PKG_[A-Z_]+$], [pkg.m4 not found; install pkg-config or pkgconf or check ACLOCAL_PATH])

AC_REQUIRE_AUX_FILE([tap-driver.sh])

AM_INIT_AUTOMAKE([foreign])
AM_MAINTAINER_MODE

AC_CONFIG_SRCDIR([src/bayes.c])
AC_CONFIG_HEADERS([src/config.h])

AC_CANONICAL_HOST
AC_DEFINE_UNQUOTED([HOST_TYPE], ["$host"], [Host triplet])
AC_DEFINE_UNQUOTED([HOST_CPU], ["$host_cpu"], [Host CPU type])

# NB: DEFAULT CFLAGS:
#     Using --enable-debug sets CFLAGS to "-g"  ($debug_cflags)
#     Not using --enable-debug sets CFLAGS to "-O3 -DNDEBUG" ($release_cflags)
#     "-std=c99 -pedantic" will always be added ($default_cflags)
#
# (warning flags are added by the AX_CFLAGS_WARN_ALL macro further down)

debug_cflags="-g"
release_cflags="-O3 -DNDEBUG"
default_cflags="-std=c99 -pedantic"

# Optional feature: debug

AC_ARG_ENABLE([debug],
    [AS_HELP_STRING([--enable-debug],
        [Enable debugging @<:@default=no@:>@])],
    [enable_debug=$enableval],
    [enable_debug=no])

# Handle CFLAGS at once, before AX_PROG_CC_MPI further down.

AS_IF([test "x$enable_debug" = "xyes"],
    [our_cflags="$debug_cflags"],
    [our_cflags="$release_cflags"])

# Use our_cflags, the default_cflags,
# plus any CFLAGS given to us by the user.
CFLAGS="$our_cflags $default_cflags $CFLAGS"

# Optional features: SSE, AVX, FMA

AC_ARG_ENABLE([sse],
    [AS_HELP_STRING([--enable-sse],
        [Enable use of code written using SSE (Streaming SIMD Extensions)
         @<:@default=yes@:>@ (if supported)])],
    [enable_sse=$enableval],
    [enable_sse=yes])

AC_ARG_ENABLE([avx],
    [AS_HELP_STRING([--enable-avx],
        [Enable use of code written using AVX (Advanced Vector Extensions)
         @<:@default=yes@:>@ (if supported)])],
    [enable_avx=$enableval],
    [enable_avx=yes])

AC_ARG_ENABLE([fma],
    [AS_HELP_STRING([--enable-fma],
        [Enable use of code written using FMA (Fused multiply-add SIMD Extensions)
         @<:@default=yes@:>@ (if supported)])],
    [enable_fma=$enableval],
    [enable_fma=yes])

# Optional feature: Enable/disable building of documentation under doc/
# (enabled by default)

AC_ARG_ENABLE([doc],
    [AS_HELP_STRING([--enable-doc],
        [Enable building supplied documentation from sources in doc/
         @<:@default=yes@:>@])],
    [enable_doc=$enableval],
    [enable_doc=yes])

# Optional external libraries:  MPI, Readline, Beagle

AC_ARG_WITH([mpi],
    [AS_HELP_STRING([--with-mpi],
        [Build with MPI parallelization support @<:@default=no@:>@])],
    [],
    [with_mpi=no])

AC_ARG_WITH([readline],
    [AS_HELP_STRING([--with-readline],
        [Build with the Readline library @<:@default=check@:>@])],
    [],
    [with_readline=check])

AC_ARG_WITH([beagle],
    [AS_HELP_STRING([--with-beagle[[=PATH]]],
        [Build with the Beagle library @<:@default=no@:>@.
        The optional PATH argument should be the prefix path where Beagle
        was installed, e.g. @S|@HOME/local, /opt/local etc.
        If no path is specified, /usr/local, /usr, and pkg-config are tried,
        with pkg-config first if PKG_CONFIG_PATH is set.])],
    [],
    [with_beagle=no])

# Checks for programs.

AC_PROG_INSTALL
PKG_PROG_PKG_CONFIG

AM_CONDITIONAL([BUILD_DOC], [test "$enable_doc" = "yes"])
AM_COND_IF([BUILD_DOC], [

    # Test whether we can rebuild the documentation.
    # This does not affect the pre-built PDF documents unless these are deleted.
    AC_PATH_PROG(PDFLATEX, [pdflatex])
    AC_PATH_PROG(BIBTEX, [bibtex])
    AC_PATH_PROG(LATEXMK, [latexmk])

]) dnl AM_COND_IF([BUILD_DOC])

AM_CONDITIONAL([HAVE_LATEX], [test -n "$PDFLATEX" && test -n "$BIBTEX"])
AM_COND_IF([BUILD_DOC], [
    AM_COND_IF([HAVE_LATEX], [],
               [AC_MSG_WARN([pdflatex and/or bibtex is missing, documentation will not be rebuilt])])
])
AM_CONDITIONAL([HAVE_LATEXMK], [test -n "$LATEXMK"])

# Determine if we can (and want) to use an MPI C compiler.
AX_PROG_CC_MPI([test "x$with_mpi" != "xno"],
    [use_mpi=yes
     AC_DEFINE([MPI_ENABLED], [1], [Define if you want to enable MPI])],
    [use_mpi=no
     AS_IF([test "x$with_mpi" = "xyes"],
        [AC_MSG_ERROR([--with-mpi was given, but test for MPI failed])
    ]) dnl AS_IF
]) dnl AX_PROG_CC_MPI
TESTS_USE_MPI=$use_mpi
AC_SUBST([TESTS_USE_MPI])

# Checks for libraries.
AC_CHECK_LIB([m], [sqrt])

# Check for the Beagle library.
#
# Strategy:
#   - Honor user-supplied BEAGLE_CFLAGS/BEAGLE_LIBS if present.
#   - Otherwise, if a prefix was given with --with-beagle=PATH, look for
#     Beagle there and nowhere else.
#   - Otherwise, look in /usr/local and /usr, and then ask pkg-config.
#   - If PKG_CONFIG_PATH is set, instead ask pkg-config first.  Beagle may
#     have been installed under another prefix than it was configured for,
#     so before using the flags in the .pc file, look for Beagle under the
#     prefix where the .pc file is.
#   - Never use any flags, wherever they come from, without testing that
#     they work.
#
# We assume the headers are installed in
#   $beagle_prefix/include/libhmsbeagle-1
# and the library in
#   $beagle_prefix/lib
#
# There may not be a link called libhmsbeagle.so on systems where shared
# libraries are installed only under names that include a version, like
# OpenBSD.  The linker may then not find the library using -lhmsbeagle, so
# also try using the name of the file.

# MB_CHECK_BEAGLE
# Set beagle_found to "yes" if a test program can be compiled and linked
# using BEAGLE_CFLAGS and BEAGLE_LIBS, or to "no" otherwise.
AC_DEFUN([MB_CHECK_BEAGLE], [
  old_CPPFLAGS=$CPPFLAGS
  old_LIBS=$LIBS

  CPPFLAGS="$CPPFLAGS $BEAGLE_CFLAGS"
  LIBS="$BEAGLE_LIBS $LIBS"

  AC_MSG_CHECKING([whether Beagle works with $BEAGLE_CFLAGS $BEAGLE_LIBS])
  AC_LINK_IFELSE(
    [AC_LANG_PROGRAM(
      [[#include <libhmsbeagle/beagle.h>]],
      [[(void) beagleCreateInstance;]]
    )],
    [beagle_found=yes
     AC_MSG_RESULT([yes])],
    [beagle_found=no
     # Find out what failed, to be able to tell the user.
     AC_COMPILE_IFELSE(
       [AC_LANG_PROGRAM(
         [[#include <libhmsbeagle/beagle.h>]],
         [[(void) beagleCreateInstance;]]
       )],
       [AC_MSG_RESULT([no, linking with the library failed])],
       [AC_MSG_RESULT([no, compiling with the header failed])])
    ])

  CPPFLAGS=$old_CPPFLAGS
  LIBS=$old_LIBS
]) dnl MB_CHECK_BEAGLE

beagle_found=no
beagle_pkg_name=hmsbeagle-1

AS_IF([test "x$with_beagle" != xno], [

  # Respect explicit user overrides first.
  AS_IF([test -n "$BEAGLE_CFLAGS" || test -n "$BEAGLE_LIBS"], [
    AC_MSG_NOTICE([using user-supplied BEAGLE_CFLAGS/BEAGLE_LIBS])
    MB_CHECK_BEAGLE
  ], [

    AS_CASE([$with_beagle],
      [yes|check], [
        beagle_prefixes="/usr/local /usr pkg-config"
        AS_IF([test -n "$PKG_CONFIG" && test -n "$PKG_CONFIG_PATH"], [
          # The .pc file is in lib/pkgconfig, or similar, under the prefix.
          beagle_prefix=
          beagle_pcdir=`$PKG_CONFIG --variable=pcfiledir "$beagle_pkg_name" 2>/dev/null`
          AS_IF([test -n "$beagle_pcdir" && test -d "$beagle_pcdir/../.."],
            [beagle_prefix=`cd "$beagle_pcdir/../.." && pwd`])
          beagle_prefixes="$beagle_prefix pkg-config /usr/local /usr"
        ])
      ],
      [*], [beagle_prefixes=$with_beagle])

    for beagle_prefix in $beagle_prefixes; do
      BEAGLE_CFLAGS=
      BEAGLE_LIBS=

      AS_IF([test "x$beagle_prefix" != xpkg-config], [
        BEAGLE_CFLAGS="-I$beagle_prefix/include/libhmsbeagle-1"
        for beagle_lib in -lhmsbeagle "$beagle_prefix"/lib/libhmsbeagle.so.*; do
          AS_CASE([$beagle_lib], [*/lib/*], [test -f "$beagle_lib" || continue])
          BEAGLE_LIBS="-L$beagle_prefix/lib -Wl,-rpath,$beagle_prefix/lib $beagle_lib"
          MB_CHECK_BEAGLE
          AS_IF([test "x$beagle_found" = xyes], [break])
        done
      ], [test -n "$PKG_CONFIG"], [
        PKG_CHECK_MODULES([BEAGLE], [$beagle_pkg_name],
          [beagle_libdir=`$PKG_CONFIG --libs-only-L "$beagle_pkg_name" | sed -n 's/^-L//p'`
           AS_IF([test -n "$beagle_libdir"], [
             BEAGLE_LIBS="-Wl,-rpath,$beagle_libdir $BEAGLE_LIBS"
           ])
           MB_CHECK_BEAGLE],
          [AC_MSG_NOTICE([pkg-config did not find $beagle_pkg_name])])
      ])

      AS_IF([test "x$beagle_found" = xyes], [break])
    done
  ])

  AS_IF([test "x$beagle_found" = xyes], [
    AC_DEFINE([BEAGLE_ENABLED], [1], [Define if Beagle support is enabled])

    # Beagle loads its plugins at run time.  With glibc, the path given with
    # -rpath is used for this only if it's stored as RPATH, not as RUNPATH.
    old_LDFLAGS=$LDFLAGS
    LDFLAGS="$LDFLAGS -Wl,--disable-new-dtags"
    AC_MSG_CHECKING([whether the linker accepts -Wl,--disable-new-dtags])
    AC_LINK_IFELSE(
      [AC_LANG_PROGRAM([], [])],
      [AC_MSG_RESULT([yes])
       BEAGLE_LIBS="-Wl,--disable-new-dtags $BEAGLE_LIBS"],
      [AC_MSG_RESULT([no])])
    LDFLAGS=$old_LDFLAGS

    # Feature test for Beagle v3.1+.
    old_CPPFLAGS=$CPPFLAGS
    old_LIBS=$LIBS

    CPPFLAGS="$CPPFLAGS $BEAGLE_CFLAGS"
    LIBS="$BEAGLE_LIBS $LIBS"

    AC_LINK_IFELSE(
      [AC_LANG_PROGRAM(
        [[#include <libhmsbeagle/beagle.h>]],
        [[(void) beagleSetCPUThreadCount;]]
      )],
      [AC_DEFINE([BEAGLE_V3_ENABLED], [1],
         [Define to enable Beagle v3.1 extensions])
       BEAGLE_CFLAGS="$BEAGLE_CFLAGS -pthread"],
      [])

    CPPFLAGS=$old_CPPFLAGS
    LIBS=$old_LIBS

    AC_MSG_NOTICE([using BEAGLE_CFLAGS="$BEAGLE_CFLAGS"])
    AC_MSG_NOTICE([using BEAGLE_LIBS="$BEAGLE_LIBS"])
  ], [
    BEAGLE_CFLAGS=
    BEAGLE_LIBS=
    AS_IF([test "x$with_beagle" != xcheck], [
      AC_MSG_ERROR([--with-beagle was given, but no working Beagle library was found.
The checks above show what was tried, and config.log shows why it failed.])
    ])
  ])
])

AC_SUBST([BEAGLE_CFLAGS])
AC_SUBST([BEAGLE_LIBS])

# Check for readline, but only if we don't have MPI, because apparently
# it won't work.

AS_IF([test "x$use_mpi" = "xno"],
    [AS_IF([test "x$with_readline" != "xno"], [AX_LIB_READLINE])],
    [AS_IF([test "x$with_readline" = "xyes"],
        [AC_MSG_WARN(
            [--with-readline was given, but MPI support requires
            readline to be disabled.  Retry with --without-mpi if you
            *really* need readline support])
    ]) dnl AS_IF
]) dnl AS_IF

# Checks for header files.
AC_CHECK_HEADERS([float.h limits.h memory.h stdlib.h string.h])

# Checks for typedefs, structures, and compiler characteristics.
AC_CHECK_TYPE([long long])
AC_TYPE_SIZE_T
AC_CHECK_HEADER_STDBOOL

# Get compiler's vendor and version
AX_COMPILER_VENDOR
AX_COMPILER_VERSION

AC_DEFINE_UNQUOTED([COMPILER_VENDOR],
    ["$ax_cv_c_compiler_vendor"], [Compiler vendor])
AC_DEFINE_UNQUOTED([COMPILER_VERSION],
    ["$ax_cv_c_compiler_version"], [Compiler version])

# Add warning flags to compile command line.
AX_CFLAGS_WARN_ALL

# Check for SIMD (etc.) extensions supported by hardware and compiler.
AX_EXT

# Act on the above tests (which sets the "ax_cv_support_*_ext"
# variables), and add appropriate flags to CFLAGS, or define
# DISABLE_SSE, DISABLE_AVX, DISABLE_FMA if the extensions are not
# supported or disabled by the user.  AVX depends on SSE, and FMA depends
# on AVX, so disabling one of them also disables the ones after it.
AS_IF([test "x$enable_sse" = "xno" || test "x$ax_cv_support_sse2_ext" != "xyes"],
    [AC_DEFINE([DISABLE_SSE], [1], [SSE code path should not be compiled.])
     enable_avx=no],
    [CFLAGS="$CFLAGS -msse"])
AS_IF([test "x$enable_avx" = "xno" || test "x$ax_cv_support_avx_ext" != "xyes"],
    [AC_DEFINE([DISABLE_AVX], [1], [AVX code path should not be compiled.])
     enable_fma=no],
    [CFLAGS="$CFLAGS -mavx"])
AS_IF([test "x$enable_fma" = "xno" || test "x$ax_cv_support_fma3_ext" != "xyes"],
    [AC_DEFINE([DISABLE_FMA], [1], [FMA code path should not be compiled.])],
    [CFLAGS="$CFLAGS -mfma"])

# Checks for library functions.
AC_CHECK_FUNCS([floor memset pow sqrt strchr])

AC_CONFIG_FILES([Makefile
                 doc/Makefile
                 doc/SMME_paper/Makefile
                 doc/manual/Makefile
                 examples/Makefile
                 src/Makefile
                 testing/Makefile
])
AC_CONFIG_FILES([testing/runtests.sh], [chmod +x testing/runtests.sh])
AC_OUTPUT
