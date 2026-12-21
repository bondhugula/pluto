# Pluto
#
# Copyright (C) Uday Bondhugula 2007
#
SUBDIRS =

MAINTAINERCLEANFILES = Makefile.in

if EXTERNAL_ISL
# ISL_INCLUDE, ISL_LIBADD were already defined
else
ISL_INCLUDE += -I$(top_srcdir)/isl/include -I$(top_builddir)/isl/include
ISL_LIBADD += $(top_builddir)/isl/libisl.la
endif
if EXTERNAL_OSL
# OSL_INCLUDE, OSL_LIBADD were already defined
else
OSL_INCLUDE += -I../openscop/include -I$(top_srcdir)/openscop/include 
OSL_LIBADD += ../openscop/libosl.la
endif
if EXTERNAL_CANDL
# CANDL_INCLUDE, CANDL_LIBADD were already defined
else
CANDL_INCLUDE += -I../candl/include -I$(top_srcdir)/candl/include
CANDL_LIBADD += ../candl/libcandl.la
endif
if EXTERNAL_PIPLIB
# PIPLIB_INCLUDE, PIPLIB_LIBADD were already defined
else
PIPLIB_INCLUDE += -I../piplib/include -I$(top_srcdir)/piplib/include
PIPLIB_LIBADD += ../piplib/libpiplib_dp.la
endif
if EXTERNAL_POLYLIB
# POLYLIB_INCLUDE, POLYLIB_LIBADD were already defined
else
POLYLIB_INCLUDE += -I../polylib/include -I$(top_srcdir)/polylib/include
POLYLIB_LIBADD += ../polylib/libpolylib64.la
endif

bin_PROGRAMS = pluto

pluto_SOURCES = \
      ast_transform.h \
      ast_transform.c \
		constraints_polylib.c \
		constraints_polylib.h \
		main.cpp \
		pet_to_pluto.cpp \
      pluto_codegen_if.h \
      pluto_codegen_if.c \
		version.h

pluto_CXXFLAGS = $(OPT_FLAGS) $(DEBUG_FLAGS) \
   -DSCOPLIB_INT_T_IS_LONGLONG -DCLOOG_INT_GMP -DPLUTO_OPENCL \
   -I../include \
   -I$(top_srcdir)/include \
   $(PIPLIB_INCLUDE) \
   -I../clan/include \
   -I$(top_srcdir)/clan/include \
   -I$(top_srcdir)/pet/include \
   $(ISL_INCLUDE) \
   -I../cloog-isl/include \
   -I$(top_srcdir)/cloog-isl/include \
   $(OSL_INCLUDE) \
   $(CANDL_INCLUDE) \
   $(POLYLIB_INCLUDE) \
   -I$(top_srcdir)/lib

# To avoid same name object from being created with libtool and without it.
pluto_CFLAGS = $(AM_CFLAGS) $(pluto_CXXFLAGS)

pluto_LDFLAGS = -static
# libpet needs to come later after libisl so that the right isl is linked.
pluto_LDADD =  \
   ../cloog-isl/libcloog-isl.la \
   ../clan/libclan.la \
   ../lib/libpluto.la \
   $(POLYLIB_LIBADD) \
   $(ISL_LIBADD) \
   ../pet/libpet.la \
   -lm
