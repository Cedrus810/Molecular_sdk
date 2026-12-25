/* Optional XTC interoperability helper. Build against chemfiles/xdrfile. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "xdrfile.h"
#include "xdrfile_xtc.h"

static const int NATOMS = 12;
static const float BASE[12][3] = {
    {0.1f, 0.2f, 0.3f},   {-0.4f, 0.5f, 0.6f},  {0.7f, -0.8f, 0.9f},
    {1.0f, 1.1f, 1.2f},   {-1.3f, 1.4f, 1.5f}, {1.6f, -1.7f, 1.8f},
    {1.9f, 2.0f, -2.1f},  {2.2f, 2.3f, 2.4f},  {-2.5f, 2.6f, 2.7f},
    {2.8f, -2.9f, 3.0f},  {3.1f, 3.2f, 3.3f},  {-3.4f, 3.5f, 3.6f},
};

static int generate(const char *path) {
    XDRFILE *xd = xdrfile_open(path, "w");
    if (xd == NULL) return 2;
    matrix box = {{4.0f, 0.1f, 0.2f}, {0.3f, 4.5f, 0.4f}, {0.5f, 0.6f, 5.0f}};
    rvec x[12];
    for (int frame = 0; frame < 100; ++frame) {
        for (int i = 0; i < NATOMS; ++i) {
            x[i][0] = BASE[i][0] + 0.001f * frame;
            x[i][1] = BASE[i][1] + 0.0005f * frame;
            x[i][2] = BASE[i][2] - 0.00025f * frame;
        }
        if (write_xtc(xd, NATOMS, frame * 50, 0.1f * frame, box, x, 1000.0f) != exdrOK) {
            xdrfile_close(xd);
            return 3;
        }
    }
    return xdrfile_close(xd) == exdrOK ? 0 : 4;
}

static uint64_t hash_u32(uint64_t hash, uint32_t value) {
    for (int shift = 24; shift >= 0; shift -= 8) {
        hash ^= (value >> shift) & 0xffu;
        hash *= UINT64_C(1099511628211);
    }
    return hash;
}

static uint64_t hash_float(uint64_t hash, float value) {
    uint32_t bits;
    memcpy(&bits, &value, sizeof(bits));
    return hash_u32(hash, bits);
}

static int inspect(const char *path, long selected) {
    int natoms;
    if (read_xtc_natoms(path, &natoms) != exdrOK || natoms <= 0) return 2;
    XDRFILE *xd = xdrfile_open(path, "r");
    if (xd == NULL) return 3;
    rvec *x = calloc((size_t)natoms, sizeof(rvec));
    if (x == NULL) {
        xdrfile_close(xd);
        return 4;
    }
    int step;
    float time;
    float precision = 1000.0f;
    matrix box;
    uint64_t hash = UINT64_C(14695981039346656037);
    long frames = 0;
    for (;;) {
        int result = read_xtc(xd, natoms, &step, &time, box, x, &precision);
        if (result == exdrENDOFFILE) break;
        if (result != exdrOK) {
            free(x);
            xdrfile_close(xd);
            return 5;
        }
        hash = hash_u32(hash, (uint32_t)natoms);
        hash = hash_u32(hash, (uint32_t)step);
        hash = hash_float(hash, time);
        for (int row = 0; row < 3; ++row)
            for (int column = 0; column < 3; ++column)
                hash = hash_float(hash, box[row][column]);
        for (int atom = 0; atom < natoms; ++atom)
            for (int axis = 0; axis < 3; ++axis)
                hash = hash_float(hash, x[atom][axis]);
        if (frames == selected) {
            printf("selected=%ld step=%d time=%.9g x0=%.9g y0=%.9g z0=%.9g\n",
                   selected, step, time, x[0][0], x[0][1], x[0][2]);
        }
        frames++;
    }
    printf("frames=%ld hash=%016llx\n", frames, (unsigned long long)hash);
    free(x);
    xdrfile_close(xd);
    return 0;
}

int main(int argc, char **argv) {
    if (argc == 3 && strcmp(argv[1], "generate") == 0) return generate(argv[2]);
    if (argc == 4 && strcmp(argv[1], "inspect") == 0) {
        char *end = NULL;
        long selected = strtol(argv[3], &end, 10);
        if (end == NULL || *end != '\0' || selected < 0) return 2;
        return inspect(argv[2], selected);
    }
    fprintf(stderr, "usage: %s generate OUTPUT.xtc\n", argv[0]);
    fprintf(stderr, "       %s inspect INPUT.xtc FRAME\n", argv[0]);
    return 2;
}
