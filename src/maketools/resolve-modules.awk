# Breadth-first closure, including cycles. Input: name enabled dependencies...
function fail(message) {
  print "module dependencies: " message > "/dev/stderr"
  bad=1
}
{
  known[$1]=1
  if ($2) {
    selected[$1]=1
    queue[++tail]=$1
    path[$1]=$1
  }
  for (i=3; i<=NF; ++i) use[$1]=use[$1] " " $i
}
# Visit a candidate's USE graph until reaching a failed feature. A fresh
# visitation set for each root makes cycles safe without memoizing partial paths.
function missing(name, path, generation,    deps,n,i,result) {
  if (name in missing_feature) {
    if (missing_feature[name] == "excluded") return path " is explicitly disabled"
    return path " needs " missing_feature[name]
  }
  if (seen[name] == generation) return ""
  seen[name]=generation
  n=split(use[name], deps, " ")
  for (i=1; i<=n; ++i) {
    if (deps[i] == "" || deps[i] == "config") continue
    result=missing(deps[i], path " -> " deps[i], generation)
    if (result != "") return result
  }
  return ""
}
END {
  split(excluded, words, " ")
  for (i in words) forbidden[words[i]]=1
  if (mode == "filter") {
    n=split(unavailable, entries, /[[:space:]]+/)
    for (i=1; i<=n; i++) {
      if (split(entries[i], pair, ":") == 2) missing_feature[pair[1]]=pair[2]
    }
    for (i=1; i<=tail; i++) {
      name=queue[i]
      reason=missing(name, name, i)
      if (reason == "") continue
      if (name in forbidden) fail("requested " reason)
      else print name, reason
    }
    exit bad
  }
  for (head=1; head<=tail; ++head) {
    name=queue[head]
    if (forbidden[name]) fail(path[name] " is explicitly disabled")
    n=split(use[name], deps, " ")
    for (i=1; i<=n; ++i) {
      dep=deps[i]
      if (dep == "" || dep == "config") continue
      reason=path[name] " -> " dep
      if (!(dep in known)) {
        fail(reason ": unknown module")
      } else if (forbidden[dep]) {
        fail(reason ": required module " dep " is explicitly disabled")
      } else if (!(dep in selected)) {
        if (mode == "check") {
          fail(reason ": required module " dep " is unavailable after feature checks")
        } else {
          selected[dep]=1
          queue[++tail]=dep
          path[dep]=reason
          additions[++count]=dep " " reason
        }
      }
    }
  }
  if (bad) exit 1
  # Extension configure needs the complete selection to inspect its toolchains.
  if (mode == "closure") {
    for (i=1; i<=tail; ++i) print queue[i]
    exit
  }
  for (i=1; i<=count; ++i) print additions[i]
}
