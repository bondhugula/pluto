#!/usr/bin/env bash

export BASE=`pwd`

# ------------------------------------------------
# (Re)Generate autotools files
# ------------------------------------------------

echo -e "\n*** Running autotools on pluto ***"
autoreconf -vi

if test -f isl/autogen.sh; then
  echo -e "\n*** Running autotools on isl ***"
  (cd isl; ./autogen.sh)
fi

if test -f cloog-isl/autogen.sh; then
  echo -e "\n*** Running autotools on cloog-isl ***"
  cd cloog-isl
  ./autogen.sh
  cd ..
fi

if test -f piplib/autogen.sh; then
  echo -e "\n*** Running autotools on piplib ***"
  cd piplib
  ./autogen.sh
  cd ..
fi

echo -e "\n*** Running autotools on polylib ***"
cd polylib
autoreconf -vi
cd ..

echo -e "\n*** Running autotools on openscop ***"
cd openscop
autoreconf -vi
cd ..

echo -e "\n*** Running autotools on candl ***"
cd candl
autoreconf -vi
cd ..

echo -e "\n*** Running autotools on clan ***"
if test -f clan/autogen.sh; then
  cd clan
  ./autogen.sh
  cd ..
fi

if test -f pet/autogen.sh; then
  echo -e "\n*** Running autotools on pet ***"
  (cd pet && ./autogen.sh)
fi

cd ..