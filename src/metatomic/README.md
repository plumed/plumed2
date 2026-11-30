# Metatomic module for PLUMED


## Building the code

See [the main documentation](module.md) for more
information on how to compile and use this module.


This module uses [vesin](https://github.com/Luthaf/vesin) to compute neighbor
lists. If you need to update it, you should use the `import.sh` script:

```bash
git clone https://github.com/Luthaf/vesin
cd /path/to/plumed2/src/metaomic
./import.sh /path/to/vesin
```

The bundled neighbor-list entry point is adapted as `plumed_vesin_neighbors`:
it accepts a caller-owned `std::string` for errors instead of using upstream's
thread-local `LAST_ERROR`. Preserve this adaptation when refreshing the bundled
sources. The distinct symbol avoids binding a changed signature to an external
copy of upstream vesin.
