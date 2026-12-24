#!/bin/bash
# Project root. Rebuild the private numerical worker dependency using the archived toolchain.
set -eu
dest="$PWD/synthesis/relativity/motion/vendor"
src="$PWD/build/j0651-joint/toolchain"
lib="$PWD/build/lunar-rotation/env/lib/python3.12/site-packages/numpy.libs/libgfortran-040039e1.so.5.0.0"
echo "5a3c200114df8a79d9cb2c28d1b6988e66d6e21899b06d2303d805b7d615efef  $src/ellc-1.9.1.tar.gz" | sha256sum -c -
mkdir -p build/motion-parity/toolchain
cd build/motion-parity/toolchain
tar -xzf "$src/ellc-1.9.1.tar.gz" ellc-1.9.1/{LICENSE.txt,meson.build,ellc/fluxes.py,f_src}
python3 -c 'from pathlib import Path; print("\n".join(line.rstrip() for line in Path("ellc-1.9.1/ellc/fluxes.py").read_text().splitlines()).rstrip())' > "$dest/ellc/fluxes.py"
cp ellc-1.9.1/LICENSE.txt "$dest/"
tar -czf "$dest/sources.tar.gz" --sort=name --mtime=@0 --owner=0 --group=0 ellc-1.9.1/{meson.build,f_src/*.f90}
"$src/local/usr/bin/x86_64-linux-gnu-gfortran-13" -fPIC -O3 -c ellc-1.9.1/f_src/{constants,utils,coords,gauss_legendre,solve_real_poly,ellipse,stellar,spots,ellc}.f90
# The NumPy wheel supplies GFORTRAN_8. Map GCC 13's allocation failure diagnostic to a fatal runtime error.
gcc -fPIC -c "$dest/fatal.c" -o fatal.o
gcc -shared -Wl,-z,defs -o "$dest/ellc/libellc.so" *.o "$lib" -lm -lgcc_s
