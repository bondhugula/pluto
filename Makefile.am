#
# Makefile.am
#
# Copyright (C) 2007 Uday Bondhugula
#
#
RM = rm -f
LN = ln -s

if EXTERNAL_ISL
MAY_ISL =
# ISL_INCLUDE and ISL_LIBADD were already defined
else
MAY_ISL = isl
ISL_INCLUDE += -I$(top_srcdir)/isl/include -I$(top_builddir)/isl/include
ISL_LIBADD += $(top_builddir)/isl/libisl.la
endif
if EXTERNAL_OSL
MAY_OSL =
# OSL_INCLUDE was already defined
else
MAY_OSL = openscop
OSL_INCLUDE += -I$(top_srcdir)/openscop/include -I$(top_builddir)/openscop/include
OSL_LIBADD += $(top_builddir)/openscop/libosl.la
endif
if EXTERNAL_CANDL
MAY_CANDL =
else
MAY_CANDL = candl
endif
if EXTERNAL_PIPLIB
MAY_PIPLIB =
else
MAY_PIPLIB = piplib
endif

if BUILD_POLYCC
MAY_PLUTO_TOOL = polylib cloog-isl clan pet tool
else
MAY_PLUTO_TOOL = 
endif

SUBDIRS = $(MAY_PIPLIB) $(MAY_ISL) $(MAY_OSL) $(MAY_CANDL) lib $(MAY_PLUTO_TOOL)

ACLOCAL_AMFLAGS = -I m4

dist-hook:
	rm -rf `find $(distdir)/doc -name CVS`

if BUILD_POLYCC
bin_SCRIPTS = polycc getversion.sh
else
bin_SCRIPTS = getversion.sh
endif

CLEANFILES = $(bin_SCRIPTS) parsetab.py test_libpluto test_libpluto_osl unit_tests
EXTRA_DIST = polycc.sh.in  examples test

pkginclude_HEADERS = \
	include/pluto/pluto.h \
	include/pluto/matrix.h \
	include/pluto/osl_pluto.h

if BUILD_POLYCC
polycc: polycc.sh
	echo "#! " $(BASH) > polycc
	cat polycc.sh >> polycc
	chmod ugo+x polycc

.PHONY: bin binit release

# Create a release tarball pluto-<version>.tar.gz in the source directory.
release:
	$(top_srcdir)/make-release.sh

bindir:
	@if [ ! -d bin ];then \
		echo mkdir bin; \
		mkdir bin; \
		fi

binit:
	cp -f tool/pluto bin/
	cp -r polycc bin/
endif

pclean:
	$(MAKE) -C lib clean
	$(MAKE) -C tool clean

test_libpluto: test/test_libpluto.c
	libtool --mode=link --tag=CC $(CC) $(CFLAGS) $<  -Llib/.libs/ -I $(top_srcdir)/include $(ISL_INCLUDE) $(ISL_LIBADD) -lpluto -lgomp -o test_libpluto

test_libpluto_osl: test/test_libpluto_osl.c
	libtool --mode=link --tag=CC $(CC) $(CFLAGS) $<  -Llib/.libs/ -I $(top_srcdir)/include $(ISL_INCLUDE) $(OSL_INCLUDE) $(ISL_LIBADD) $(OSL_LDFLAGS) $(OSL_LIBADD) -lpluto -lgomp -o test_libpluto_osl

unit_tests: test/unit_tests.c
	libtool --mode=link --tag=CC $(CC) $(CFLAGS) $< -Llib/.libs/ -I $(top_srcdir)/include $(ISL_INCLUDE) $(ISL_LIBADD) -I$(top_srcdir)/lib -lpluto -o unit_tests

# Check that each installed header compiles on its own, as C and C++, with only
# the public include directory (not lib/, which holds the private headers).
check-headers:
	@for h in $(pkginclude_HEADERS); do \
	  inc=pluto/`basename $$h`; \
	  echo "check-headers: $$inc"; \
	  echo "#include <$$inc>" | $(CC) $(CFLAGS) -fsyntax-only -x c -I$(top_srcdir)/include $(ISL_INCLUDE) $(OSL_INCLUDE) - || exit 1; \
	  echo "#include <$$inc>" | $(CXX) $(CXXFLAGS) -fsyntax-only -x c++ -I$(top_srcdir)/include $(ISL_INCLUDE) $(OSL_INCLUDE) - || exit 1; \
	done

.PHONY: check-headers

force:
	true

libpluto: force
	$(MAKE) $(MFLAGS) -C lib libpluto.la

if BUILD_POLYCC
pluto: libpluto
	$(MAKE) $(MFLAGS) -C tool pluto

check-pluto: polycc test_libpluto test_libpluto_osl unit_tests test.sh check-headers
	$(BASH) ./test.sh

test-alt: polycc pluto
	./test-alt.sh --silent --notile --noparallel
	./test-alt.sh --silent --cloogsh --nocloogbacktrack
	./test-alt.sh --silent --nodiamond-tile --cloogsh --nocloogbacktrack
	./test-alt.sh --silent --lastwriter --cloogsh --nocloogbacktrack
	./test-alt.sh --silent --lastwriter --nodiamond-tile --cloogsh --nocloogbacktrack
	./test-alt.sh --silent --lastwriter
	./test-alt.sh --silent --nofuse --cloogsh --nocloogbacktrack
	./test-alt.sh --silent --maxfuse --cloogsh --nocloogbacktrack
	./test-alt.sh --silent --nofuse
	./test-alt.sh --silent --iss
else
check-pluto: test_libpluto test_libpluto_osl unit_tests check-headers
	./test_libpluto | FileCheck $(top_srcdir)/test/test_libpluto.c
	./test_libpluto_osl $(top_srcdir)/test/simple-case-computation.scop $(top_srcdir)/test/simple-case-verification.scop | FileCheck $(top_srcdir)/test/test_libpluto_osl.c
	grep -v "^// " $(top_srcdir)/test/unit_tests.in | ./unit_tests | FileCheck $(top_srcdir)/test/unit_tests.in
endif