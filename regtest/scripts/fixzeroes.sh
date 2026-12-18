#! /usr/bin/env bash

set -o pipefail
export LC_ALL=C

stdout=no
strip_cr=()
if [[ "$1" == --stdout ]]; then
  stdout=yes
  shift
  if [[ "$1" == --strip-cr ]]; then
    strip_cr=(-e 's/\r$//')
    shift
  fi
fi
file=$1

if [[ $# != 1 || ! -f "$file" ]]; then
  echo "usage: $0 [--stdout [--strip-cr]] FILE" >&2
  exit 2
fi

grep -aqE '[^[:print:][:space:]]' -- "$file"
case $? in
  0)
    # High bytes can belong to UTF-8 text. ASCII control bytes and invalid
    # UTF-8 need byte-for-byte comparison.
    controls=$(tr -d '[:print:][:space:]\200-\377' < "$file" | wc -c) || exit 2
    if [[ "$controls" -ne 0 ]] || ! iconv -f UTF-8 -t UTF-8 < "$file" >/dev/null 2>&1; then
      if [[ "$stdout" == yes ]]; then
        if [[ ${#strip_cr[@]} -gt 0 ]]; then
          sed "${strip_cr[@]}" -- "$file"
        else
          cat -- "$file"
        fi
      fi
      exit
    fi
    ;;
  1) ;;
  *) exit 2 ;;
esac

normalize() {
sed -E "${strip_cr[@]}" -e 's/-nan/nan/g' -- "$file" | awk '
  function normalize_line(line, result, i, j, separator, token, start) {
    result=""
    i=1
    while(i<=length(line)) {
      separator=""
      while(i<=length(line) && substr(line,i,1) ~ /[[:space:]]/) {
        separator=separator substr(line,i,1)
        i++
      }
      if(i>length(line)) return result separator
      start=i
      while(i<=length(line) && substr(line,i,1) !~ /[[:space:]]/) i++
      token=substr(line,start,i-start)
      if(token ~ /^[-+]?0+(\.0*)?([eE][-+]?[0-9]+)?$/) {
        # Canonicalize spacing before zero fields so padded and unpadded
        # numeric formats compare equally without changing nonzero fields.
        if(result=="") separator=""
        else if(separator!="") separator=" "
        sub(/^[+-]/,"",token)
      }
      result=result separator token
    }
    return result
  }
  {
    if($1=="#!" && $2=="FIELDS") gsub("@[1-9][0-9]*","@___")
    print normalize_line($0)
  }
'
}

if [[ "$stdout" == yes ]]; then
  normalize
else
  if normalize > "$file.$$.tmp"; then
    mv -- "$file.$$.tmp" "$file"
  else
    rm -f -- "$file.$$.tmp"
    exit 2
  fi
fi

