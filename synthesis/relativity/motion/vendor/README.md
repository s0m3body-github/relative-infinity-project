# Eclipse calculation for the private numerical workers

This directory contains the ellc 1.9.1 flux interface and its Linux x86-64 library, the corresponding Fortran source files, copyright notices and [GPLv3 license](LICENSE.txt). The numerical implementation is by P. F. L. Maxted and contributors. See [Maxted 2016](https://doi.org/10.1051/0004-6361/201628579). The [archived calibration](../../../../gravity/compact_binary/j0651/secondary/quadrature/method.md) used the same release. The wrapper has normalized whitespace. The local package exposes only fluxes.

Rebuild from the project root using `bash synthesis/relativity/motion/vendor/build.sh` with the archived source and GCC 13 toolchain. The script verifies the original source distribution, builds the unmodified scientific routines and links against the Fortran runtime supplied with the pinned NumPy installation. A local fatal error handler covers the newer compiler's allocation failure entry point. The library requires NumPy to be loaded first. No system libraries on workers need updating.

Run `build/lunar-rotation/env/bin/python -B -m unittest synthesis.relativity.motion.test_optics` from the root to compare with the original 157 held fluxes. Keep the binary with its source and build instructions on the private compute remote.
