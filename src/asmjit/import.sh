#! /usr/bin/env bash

path=$1

if (($# != 1)) ; then
echo "usage: $0 /path/to/asmjit"
echo
exit 0
fi

rm -f *.cpp *.h

for file in $path/src/asmjit/*.h
do
move=${file##*/}
sed 's|/base/string.h|/moved_string.h|' $file |
sed "s|/base/|/|" |
sed "s|/x86/|/|" |
sed "s/::asmjit/::PLMD::asmjit/" |
sed "s/defined(ASMJIT_EMBED)/1/" |
sed "s/define FIXUP_GPB(REG_OP, REG_ID, ...)/define FIXUP_GPB(REG_OP, REG_ID)/" | # this is giving too many warnings on travis-ci
cat > $move
done

for file in $path/src/asmjit/{base,x86}/*.{h,cpp}
do
move=${file##*/}
if [ $move == "string.h" ] ; then
  move=moved_string.h # should be moved to avoid problems with include <string.h>
fi
test -f "$move" && echo "ERROR $file" && exit 1
sed 's|/base/string.h|/moved_string.h|' $file |
sed 's|\.\./[a-z0-9A-Z_]*/|./|' |
sed 's|\.\./|./|' |
sed "s/::asmjit/::PLMD::asmjit/" |
sed "s/define FIXUP_GPB(REG_OP, REG_ID, ...)/define FIXUP_GPB(REG_OP, REG_ID)/" | # this is giving too many warnings on travis-ci
grep -v "bool-operation" | # this is giving too many warnings on travis-ci
awk '
BEGIN{
print "#ifdef __PLUMED_HAS_ASMJIT"
print "#pragma GCC diagnostic push"
print "#pragma GCC diagnostic ignored \"-Wpedantic\""
}
{
if($1=="namespace" && $2=="asmjit") print "namespace PLMD {"
if(match($0,"^#undef T.*$")) print "}"
print
if($1=="}" && $2=="//" && $3=="asmjit") print "} // namespace PLMD"
if(match($0,"^#define T.*$")) print "namespace { // unnamed namespace to avoid unique global symbols"
}END{
print "#pragma GCC diagnostic pop"
print "#endif // __PLUMED_HAS_ASMJIT"
}' > $move
done

# These pairs push and pop macro definitions at each inclusion.
for repeat in asmjit_apibegin.h asmjit_apiend.h asmjit-scope-begin.h asmjit-scope-end.h; do
  if [[ -f $repeat ]]; then
    {
      printf '%s\n' '// PLUMED_NO_HEADER_GUARD'
      cat "$repeat"
    } > "$repeat.tmp"
    mv "$repeat.tmp" "$repeat"
  fi
done

cd ../
./header.sh asmjit





