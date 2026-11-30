#!/usr/bin/env bash

set -e

if (($# != 1)) ; then
echo "usage: $0 <vesin-version>"
exit 1
fi

version=$1
cd "$(dirname "$0")"

rm -f vesin-single-build-v*.tar.gz
curl -fL --retry 2 -O "https://github.com/Luthaf/vesin/releases/download/v$version/vesin-single-build-v$version.tar.gz"

tar xf "vesin-single-build-v$version.tar.gz"

mv vesin-single-build-nocuda.cpp vesin.cpp
rm -f vesin-single-build.cpp

# Patch files to follow PLUMED linter
sed 's|#define VESIN_H|#define VESIN_H\n/*INDENT-OFF*/\n|
     s|VESIN_H|__PLUMED_metatomic_vesin_h|g
     s|<stddef.h>|<cstddef>|
     s|<stdint.h>|<cstdint>|
     s|extern "C" {|namespace PLMD {\nnamespace metatomic {\nnamespace vesin {\nextern "C" {|
     s|} // extern "C"|} // extern "C"\n} // namespace vesin\n} // namespace metatomic\n} // namespace PLMD|
    ' vesin.h > tmp
mv tmp vesin.h

sed '1 s|^|/*INDENT-OFF*/\n#include "vesin.h"\n|
     s|<stddef.h>|<cstddef>|
     s|<stdint.h>|<cstdint>|
     s|vesin::|PLMD::metatomic::vesin::|
     s|namespace vesin {|namespace PLMD {\nnamespace metatomic {\nnamespace vesin {|
     s|} // namespace vesin|} // namespace vesin\n} // namespace metatomic\n} // namespace PLMD|
     s|using namespace PLMD::metatomic::vesin::cpu;|using namespace PLMD::metatomic::vesin;\nusing namespace PLMD::metatomic::vesin::cpu;|
    ' vesin.cpp > tmp
mv tmp vesin.cpp

# Keep PLUMED's caller-owned error storage and distinct C++ entry point.
# Refuse a partial/fuzzy adaptation if the upstream source has changed.
patch --batch --forward --fuzz=0 -p1 < vesin-workspace.patch

cd ..
./header.sh metatomic
