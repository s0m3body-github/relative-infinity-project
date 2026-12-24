/* Only called on a fatal Fortran OS error. Never continue a failed allocation. */
#include <stdio.h>
#include <stdlib.h>
void _gfortran_os_error_at(const char *where, const char *message, ...) {
    fprintf(stderr, "Fortran OS error at %s (%s)\n", where, message);
    abort();
}
