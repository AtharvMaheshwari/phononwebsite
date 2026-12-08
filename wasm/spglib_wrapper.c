#include <emscripten.h>
#include <stdlib.h>
#include <stdio.h>
#include "spglib/spglib.h"

// Thin WebAssembly interface to spglib, loaded by src/symmetry.js through the
// Emscripten glue src/spglib.js. Build: scripts/build-spglib-wasm.sh.
//
// We want to return rotations and translations.
// Since WASM only supports returning numbers, we write to caller-owned buffers.

// Default capacity, used when the caller does not pass max_size (older callers
// with 7 arguments: the missing argument arrives as 0).
#define DEFAULT_MAX_SIZE 192

// Fills rotations_out (max_size * 9 ints) and translations_out
// (max_size * 3 doubles) with the space-group operations of the cell and
// returns their number. Returns 0 on failure, e.g. when the cell has more
// than max_size operations (see get_symmetry_error_code).
//
// A cell has at most 48 * (number of lattice points in the cell) operations,
// and the number of lattice points is at most num_atom, so
// max_size = 48 * num_atom is always enough.
EMSCRIPTEN_KEEPALIVE
int get_symmetry(
    double* lattice, // 9 doubles (3x3)
    double* position, // 3 * num_atom doubles
    int* types, // num_atom ints
    int num_atom,
    double symprec,
    int* rotations_out, // buffer for max_size * 9 ints
    double* translations_out, // buffer for max_size * 3 doubles
    int max_size // capacity of the buffers, in operations (<= 0: 192)
) {
    if (max_size <= 0) max_size = DEFAULT_MAX_SIZE;

    int size_sym = spg_get_symmetry(
        (int (*)[3][3])rotations_out,
        (double (*)[3])translations_out,
        max_size,
        (const double (*)[3])lattice,
        (const double (*)[3])position,
        types,
        num_atom,
        symprec
    );
    return size_sym;
}

// spglib's error code (SpglibError) of the last call, 0 = success.
EMSCRIPTEN_KEEPALIVE
int get_symmetry_error_code(void) {
    return (int)spg_get_error_code();
}

// Human-readable message for the last spglib error (static string).
EMSCRIPTEN_KEEPALIVE
const char* get_symmetry_error_message(void) {
    return spg_get_error_message(spg_get_error_code());
}
