# Metatomic module for PLUMED


## Building the code

See [the main documentation](module.md) for more
information on how to compile and use this module.


This module uses [vesin](https://github.com/Luthaf/vesin) to compute neighbor
lists. To update it, run `import-vesin.sh <version>` (the bundled version is 0.5.7):

```bash
cd /path/to/plumed2/src/metatomic
./import-vesin.sh 0.5.7
```

The script downloads the single-build release and applies `vesin-workspace.patch`
after the namespace transformations. The patch preserves the caller-owned error
storage and bundled-header linter annotations. An incompatible upstream change
makes the import fail, so update the patch before committing refreshed sources.

The adapted C++ entry point, `plumed_vesin_neighbors`, accepts a caller-owned
`std::string` for errors instead of using upstream's thread-local `LAST_ERROR`.
Its distinct name avoids binding the changed signature to an external copy of
upstream vesin. Unchanged functions such as `vesin_free` retain C linkage.
