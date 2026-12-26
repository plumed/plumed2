# awk -f expand.awk shortcuts.json plumed.dat : plumed.dat with each shortcut replaced by its expansion,
# read from the file written by driver --shortcut-ofile
FNR==NR {
  if( match($0,/^   "[^"]*" : \{/) ) { key=$0; sub(/^   "/,"",key); sub(/" : \{.*/,"",key) }
  if( index($0,"\"expansion\" : \"") ) {
    e=substr($0,index($0,"\"expansion\" : \"")+15); sub(/",?$/,"",e)
    gsub(/\\n/,"\n",e); gsub(/\\"/,"\"",e); gsub(/\\\\/,"\\",e)
    expansion[key]=e
  }
  next
}
{
  lab=$1; sub(/:$/,"",lab)
  if( $1 ~ /:$/ && (lab in expansion) ) print expansion[lab]; else print
}
