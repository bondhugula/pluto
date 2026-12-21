dnl
dnl configure.in
dnl
dnl PLUTO - parallelism and locality transformer (experimental)
dnl
dnl Copyright (C) 2007-2008 Uday Bondhugula
dnl
dnl This program is free software; you can redistribute it and/or
dnl modify it under the terms of the GNU General Public License
dnl as published by the Free Software Foundation; either version 2
dnl of the License, or (at your option) any later version.
dnl
dnl The complete GNU General Public Licence Notice can be found as the
dnl `COPYING' file in the top-level directory.
dnl

AC_PREREQ([2.69])

AC_INIT([pluto],[0.13.1],[udayb@iisc.ac.in])
AC_CONFIG_AUX_DIR([.])
AC_CONFIG_MACRO_DIR([m4])

dnl pass 'foreign' since we have a README.md instead of README.
AM_INIT_AUTOMAKE([foreign])
AM_SILENT_RULES([yes])
AC_CONFIG_HEADERS(config.h)

# Define REL_SRCDIR_PREFIX to be used when invoking configure script
# of subprojects
case $srcdir in
  . )
    REL_SRCDIR_PREFIX=..
    ;;
  [[\\/]]* | ?:[[\\/]]* )
    REL_SRCDIR_PREFIX=$srcdir
    ;;
  *)
    REL_SRCDIR_PREFIX=../$srcdir
    ;;
esac

dnl check for some compiler characteristics
dnl MC_CHECK_GUIDING_DECLS
AC_SUBST(GUIDING_DECLS)

dnl Determine a C compiler to use
AC_PROG_CC

LT_INIT
AC_PROG_SED

dnl check for typedefs, structures, compiler features
AC_C_CONST

AC_CHECK_HEADERS(math.h stdlib.h stdio.h assert.h string.h)

if test -n "${CXXFLAGS}"; then
  user_set_cxxflags=yes
fi
dnl Determine a C++ compiler to use
AC_PROG_CXX
AX_CXX_COMPILE_STDCXX(17, noext, mandatory)
if test X$user_set_cxxflags != Xyes; then
	dnl Enable all warnings.
  CXXFLAGS="-Wall"
fi

if test -n "${CFLAGS}"; then
  user_set_cflags=yes
fi

if test X$user_set_cflags != Xyes; then
  CFLAGS="-Wall"
fi


debug="false"
dnl debugging flag
AC_ARG_ENABLE(debug,
              [  --enable-debug  enable compilation with debugging info ],
              debug="true")

AM_CONDITIONAL(PLUTO_DEBUG, test x$debug = xtrue)

if test x$debug = x"true"; then
    CXXFLAGS="$CXXFLAGS -g -O0"
    CFLAGS="$CFLAGS -g -O0"
fi

build_polycc="yes"
AC_ARG_ENABLE(polycc,
       [AS_HELP_STRING([--enable-polycc],
              [Enable pluto command-line interface polycc])],
        [case "${enableval}" in
         yes) build_polycc="yes" ;;
         no)  build_polycc="no" ;;
         *)   AC_MSG_ERROR([Invalid value for --enable-polycc: ${enableval}]) ;;
         esac])

AM_CONDITIONAL(BUILD_POLYCC, test x$build_polycc = xyes)


AC_SUBST(ISL_INCLUDE)
AC_SUBST(ISL_LDFLAGS)
AC_SUBST(ISL_LIBADD)

dnl Provide --with-isl-prefix
AC_ARG_WITH(isl-prefix,
            AS_HELP_STRING([--with-isl-prefix=DIR],[DIR location where isl is installed]),
              [isl_prefix=$withval;
               ISL_INCLUDE="-I$withval/include";
               ISL_LDFLAGS="-L$withval/lib";
               ISL_LIBADD="$withval/lib/libisl.la";
               external_isl=true
               ],
              [external_isl=false])
AM_CONDITIONAL(EXTERNAL_ISL, test x$external_isl = xtrue)

AC_SUBST(OSL_INCLUDE)
AC_SUBST(OSL_LDFLAGS)
AC_SUBST(OSL_LIBADD)

dnl Provide --with-osl-prefix
AC_ARG_WITH(osl-prefix,
            AS_HELP_STRING([--with-osl-prefix=DIR],[DIR location where osl is installed]),
              [osl_prefix=$withval;
               OSL_INCLUDE="-I$withval/include";
               OSL_LDFLAGS="-L$withval/lib";
               OSL_LIBADD="$withval/lib/libosl.la";
               external_osl=true
               ],
              [external_osl=false])
AM_CONDITIONAL(EXTERNAL_OSL, test x$external_osl = xtrue)

AC_SUBST(CANDL_INCLUDE)
AC_SUBST(CANDL_LDFLAGS)
AC_SUBST(CANDL_LIBADD)

dnl Provide --with-candl-prefix
AC_ARG_WITH(candl-prefix,
            AS_HELP_STRING([--with-candl-prefix=DIR],[DIR location where candl is installed]),
              [candl_prefix=$withval;
               CANDL_INCLUDE="-I$withval/include";
               CANDL_LDFLAGS="-L$withval/lib";
               CANDL_LIBADD="$withval/lib/libcandl.la";
               external_candl=true
               ],
              [external_candl=false])
AM_CONDITIONAL(EXTERNAL_CANDL, test x$external_candl = xtrue)

AC_SUBST(PIPLIB_INCLUDE)
AC_SUBST(PIPLIB_LDFLAGS)
AC_SUBST(PIPLIB_LIBADD)

dnl Provide --with-piplib-prefix
AC_ARG_WITH(piplib-prefix,
            AS_HELP_STRING([--with-piplib-prefix=DIR],[DIR location where piplib is installed]),
              [piplib_prefix=$withval;
               PIPLIB_INCLUDE="-I$withval/include";
               PIPLIB_LDFLAGS="-L$withval/lib";
               PIPLIB_LIBADD="$withval/lib/libpiplib_dp.la";
               external_piplib=true
               ],
              [external_piplib=false])
AM_CONDITIONAL(EXTERNAL_PIPLIB, test x$external_piplib = xtrue)

AC_SUBST(POLYLIB_INCLUDE)
AC_SUBST(POLYLIB_LDFLAGS)
AC_SUBST(POLYLIB_LIBADD)

dnl Provide --with-polylib-prefix
AC_ARG_WITH(polylib-prefix,
            AS_HELP_STRING([--with-polylib-prefix=DIR],[DIR location where polylib is installed]),
              [polylib_prefix=$withval;
               POLYLIB_INCLUDE="-I$withval/include";
               POLYLIB_LDFLAGS="-L$withval/lib";
               POLYLIB_LIBADD="$withval/lib/libpolylib.la";
               external_polylib=true
               ],
              [external_polylib=false])
AM_CONDITIONAL(EXTERNAL_POLYLIB, test x$external_polylib = xtrue)


dnl set BUILD_DIR to build directory
BUILD_DIR=`pwd`
AC_SUBST(BUILD_DIR)

dnl Offer --with-clang-prefix
dnl no need for clang if only libpluto is being built
if test x$build_polycc = x"yes"; then
  AC_ARG_WITH(clang-prefix,
      AS_HELP_STRING([--with-clang-prefix=DIR],[DIR location of clang install]),
      [
          CLANG_PREFIX="$withval";
          external_clang=true
      ],
      [external_clang=false]
  )
dnl Polycc is not available if building only libpluto so the test.sh script cannot work
dnl Therefore we don't need FileCheck
dnl TODO: check for FileCheck at other places.
AC_CHECK_PROG(FILECHECK,FileCheck,yes,no,"$CLANG_PREFIX/bin:$PATH:/usr/lib64/llvm")
AS_IF([test x"$FILECHECK" != x"yes"], [AC_MSG_ERROR([Please install LLVM FileCheck before configuring.])])
fi


glpk="false"
dnl glpk flag
AC_ARG_ENABLE(glpk,
              [  --enable-glpk  enable ILP solving with GLPK], glpk="true")

gurobi="false"
dnl check for gurobi
AC_ARG_ENABLE(gurobi,
              [  --enable-gurobi  enable ILP solving with GUROBI], gurobi="true")

dnl Offer --with-glpk-prefix.
AC_ARG_WITH(glpk-prefix,
            AS_HELP_STRING([--with-glpk-prefix=DIR],[DIR location of GLPK package]),
                           [CPPFLAGS="${CPPFLAGS} -I$withval/include";
                            LDFLAGS="${LDFLAGS} -L$withval/lib";
                            GLPK_PREFIX="$withval";
                            ])

if test $glpk = "true"; then
    dnl check for glpk
    AC_CHECK_HEADER([glpk.h],[AC_DEFINE([GLPK],[1],[GLPK solver for solving ILP])]
                                CFLAGS="$CFLAGS -DGLPK" LDFLAGS="$LDFLAGS -lglpk"
                                CXXFLAGS="$CXXFLAGS -DGLPK"
                                , [AC_MSG_ERROR(glpk.h header not found)])
    AC_CHECK_LIB([glpk], [glp_create_prob], []
                 , [AC_MSG_ERROR(GLPK library not found)])
fi

dnl Offer --with-gurobi-prefix.
AC_ARG_WITH(gurobi-prefix,
            AS_HELP_STRING([--with-gurobi-prefix=DIR],[DIR location of GUROBI package]),
                           [CPPFLAGS="${CPPFLAGS} -I$withval/include";
                            LDFLAGS="${LDFLAGS} -L$withval/lib";
                            # MAJOR_VERSION=`cat $withval/include/gurobi_c.h| grep VERSION_MAJOR`;
                            # echo "major version = ${MAJOR_VERSION}";
                            # LIBS="-lgurobi75 $LIBS";
                            GUROBI_PREFIX="$withval";
                            ])

if test $gurobi = "true"; then
    dnl check for gurobi
    AC_CHECK_HEADER([gurobi_c.h],[AC_DEFINE([GUROBI],[1],[GUROBI solver for solving ILP])]
                                   major_version=`cat $GUROBI_PREFIX/include/gurobi_c.h| grep VERSION_MAJOR| awk '{print $3}'`
                                   minor_version=`cat $GUROBI_PREFIX/include/gurobi_c.h| grep VERSION_MINOR| awk '{print $3}'`
                                   grb_version=gurobi$major_version$minor_version
                                   CFLAGS="$CFLAGS -DGUROBI" LDFLAGS="$LDFLAGS -l$grb_version"
                                   CXXFLAGS="$CXXFLAGS -DGUROBI"
                                   , [AC_MSG_ERROR(gurobi_c.h header not found)])
    AC_CHECK_LIB([$grb_version], [GRBnewmodel], []
                 , [AC_MSG_ERROR(Gurobi library not found)])
fi

dnl Offer --with-gmp-prefix.
AC_ARG_WITH(gmp-prefix,
            AS_HELP_STRING([--with-gmp-prefix=DIR],[DIR Location of GMP package]),
                           [CPPFLAGS="${CPPFLAGS} -I$withval/include";
                            LDFLAGS="${LDFLAGS} -L$withval/lib";
                            LIBS="-lgmp $LIBS";
                            GMP_PREFIX="$withval";
                            ])

AC_CHECK_HEADER(gmp.h,
                [AC_CHECK_LIB(gmp,main,
                 [poly_cv_gmpfatal="no"],
                 [poly_cv_gmpfatal="yes"])],
                 [poly_cv_gmpfatal="yes"])

dnl Request arch flag
ARCHGIVEN="false"
AC_ARG_WITH(gcc-arch,
			AS_HELP_STRING([--with-gcc-arch=ARCH],[ARCH Architecture to compile pluto for (march, mcpu etc.]),
						   [ARCHGIVEN="true";
						   ARCH="$withval";])

archopts=""
if test $ARCHGIVEN = "true"; then
    archopts="--with-gcc-arch=$ARCH"
fi

if test "$poly_cv_gmpfatal" = "yes"; then
  AC_MSG_ERROR([GMP not found])
else
  AC_CHECK_DECLS(mp_get_memory_functions,[],[
                                          AC_LIBOBJ(mp_get_memory_functions)
                                          ],[#include <gmp.h>
                                             ])
fi

dnl clan, candl, piplib, cloog are all configured with 64-bit data type support
dnl NOTE: configuring these 64-bit data type support has nothing to do with arch
dnl being 32-bit/64-bit

dnl Configuring PipLib (long long int is 64 bits)
echo ""
echo "=========================="
echo "Configuring PipLib"
echo "=========================="
configureopts="--with-gmp --with-bits=64 \
--with-gmp-prefix=$GMP_PREFIX \
--prefix=$prefix"
(mkdir -p piplib
 cd piplib/
 $RM config.cache;
 $REL_SRCDIR_PREFIX/piplib/configure ${configureopts} ${archopts}
 )


dnl Configuring Openscop
echo ""
echo "=========================="
echo "Configuring Openscop"
echo "=========================="
if test x$external_osl = xfalse; then
configureopts="--with-gmp=system \
--with-gmp-prefix=$GMP_PREFIX \
--prefix=$prefix"
(mkdir -p openscop
 cd openscop/
 $REL_SRCDIR_PREFIX/openscop/configure ${configureopts} ${archopts}
 )
fi

dnl Configuring Candl-osl
dnl can't enable the gmp version without modifying
dnl the precision the is used elsewhere in pluto
echo ""
echo "=========================="
echo "Configuring Candl"
echo "=========================="
if test x$external_candl = xfalse; then
configureopts="--enable-llint-version \
--prefix=$prefix \
--with-gmp-prefix=$GMP_PREFIX \
"
  if test x$external_piplib = xfalse; then
  configureopts="$configureopts \
    --with-piplib=build \
    --with-piplib-builddir=../piplib"
  else
  configureopts="$configureopts \
    --with-piplib=system \
    --with-piplib-prefix=$piplib_prefix"
  fi
  if test x$external_osl = xfalse; then
  configureopts="$configureopts \
    --with-osl=build \
    --with-osl-builddir=../openscop"
  else
  configureopts="$configureopts \
    --with-osl=system \
    --with-osl-prefix=$osl_prefix"
  fi
(mkdir -p candl
 cd candl/
 $REL_SRCDIR_PREFIX/candl/configure ${configureopts} ${archopts}
 )
fi


dnl Configuring isl
dnl the current isl submodule still supports the piplib
dnl options, but the trunk of isl doesn't
if test x$external_isl = xfalse; then
echo ""
echo "======================"
echo "Configuring isl"
echo "======================"
configureopts="--with-gmp=system \
--with-gmp-prefix=$GMP_PREFIX \
--with-gmp-exec-prefix=$GMP_PREFIX \
--prefix=$prefix"
(mkdir -p isl
 cd isl/
 $REL_SRCDIR_PREFIX/isl/configure ${configureopts} ${archopts}
)
fi

if test x$build_polycc = x"yes"; then
dnl Configuring polylib
echo ""
echo "======================"
echo "Configuring polylib"
echo "======================"
if test x$external_polylib = xfalse; then
configureopts="--enable-longlongint-lib \
--prefix=$prefix"
(mkdir -p polylib
 cd polylib/
 $REL_SRCDIR_PREFIX/polylib/configure ${configureopts}
)
fi

dnl Configuring Clan-osl
echo ""
echo "=========================="
echo "Configuring Clan"
echo "=========================="
if test x$external_osl = xfalse; then
configureopts="--prefix=$prefix \
--with-osl=build \
--with-osl-builddir=../openscop"
else
configureopts="--prefix=$prefix \
--with-osl=system \
--with-osl-prefix=$osl_prefix"
fi
(mkdir -p clan
 cd clan/
 $REL_SRCDIR_PREFIX/clan/configure ${configureopts} ${archopts}
 )

dnl check if clan configure failed
AC_CHECK_FILE([clan/Makefile], [], [AC_MSG_ERROR([configure in clan/ failed])])

dnl Configure PET
echo -e "\n=========================="
echo "Configuring PET"
echo "=========================="

if test x$external_clang = xtrue; then
    configureopts="CXXFLAGS=-fno-rtti --with-clang-prefix=$CLANG_PREFIX --with-clang-exec-prefix=$CLANG_PREFIX --with-isl-builddir=../isl --prefix=$prefix"
else
    configureopts="CXXFLAGS=-fno-rtti --with-isl-builddir=../isl --prefix=$prefix"
fi

(mkdir -p pet
 cd pet && $REL_SRCDIR_PREFIX/pet/configure ${configureopts})
dnl check if pet configure had failed
AC_CHECK_FILE([pet/Makefile], [], [AC_MSG_ERROR([configure in pet/ failed])])

dnl Configuring Cloog 0.14.1 (long long int)
echo ""
echo "=========================="
echo "Configuring Cloog-isl"
echo "=========================="
configureopts="--prefix=$prefix \
  --with-gmp=system \
  --with-gmp-prefix=$GMP_PREFIX
"
if test x$external_isl = xfalse; then
configureopts="$configureopts \
--with-isl=build \
--with-isl-builddir=../isl 
"
else
configureopts="$configureopts \
--with-isl=system \
--with-isl-prefix=$isl_prefix
"
fi

echo "=========================="
if test x$external_osl = xfalse; then
configureopts="$configureopts \
--with-osl=build \
--with-osl-builddir=../openscop
"
else
configureopts="$configureopts \
--with-osl=system \
--with-osl-prefix=$osl_prefix"
fi

(mkdir -p cloog-isl
 cd cloog-isl/
 $REL_SRCDIR_PREFIX/cloog-isl/configure ${configureopts} ${archopts}
 )

fi

AC_PATH_PROGS(BASH, bash)

AC_CONFIG_FILES([getversion.sh], [chmod +x ./getversion.sh])
AC_CONFIG_FILES([test.sh], [chmod +x ./test.sh])
AC_CONFIG_COMMANDS([version.h],
                   [echo '#define PLUTO_VERSION "'`./getversion.sh`'"' > lib/version.h])

AC_CONFIG_FILES([Makefile \
          lib/Makefile \
          tool/Makefile \
          polycc.sh
          ])
AC_OUTPUT

echo " /*-----------------------------------------------*"
echo "  *           PLUTO configuration is OK           *"
echo "  *-----------------------------------------------*/"
echo "Your system is ready to compile PLUTO"
echo "Run 'make' next to compile"
echo "Then, run 'make check-pluto' to check if everything is working correctly"
if test x$build_polycc = x"yes"; then
  echo "Use polycc (see README)"
  else
  echo "polycc is not built. Use the libpluto library"
  echo "Use the --enable-polycc option to build the cli polycc"
fi
