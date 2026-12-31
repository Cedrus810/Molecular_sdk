/* Optional H5MD domain interoperability helper. Requires libhdf5. */
#include <hdf5.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NATOMS 2
#define NFRAMES 4

static hid_t fixed_ascii(size_t size) {
    hid_t type = H5Tcopy(H5T_C_S1);
    H5Tset_size(type, size);
    H5Tset_cset(type, H5T_CSET_ASCII);
    return type;
}

static int write_unit(hid_t object, const char *unit) {
    hid_t type = fixed_ascii(strlen(unit) + 1);
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t attr = H5Acreate2(object, "unit", type, space, H5P_DEFAULT, H5P_DEFAULT);
    if (attr < 0 || H5Awrite(attr, type, unit) < 0) return -1;
    H5Aclose(attr);
    H5Sclose(space);
    H5Tclose(type);
    return 0;
}

static int write_i64_attr(hid_t object, const char *name, int64_t value) {
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t attr = H5Acreate2(object, name, H5T_NATIVE_INT64, space, H5P_DEFAULT, H5P_DEFAULT);
    if (attr < 0 || H5Awrite(attr, H5T_NATIVE_INT64, &value) < 0) return -1;
    H5Aclose(attr);
    H5Sclose(space);
    return 0;
}

static int write_i64_1d(hid_t object, const char *name, const int64_t *values) {
    hsize_t dims[1] = {NFRAMES};
    hsize_t maxdims[1] = {H5S_UNLIMITED};
    hsize_t chunks[1] = {2};
    hid_t space = H5Screate_simple(1, dims, maxdims);
    hid_t plist = H5Pcreate(H5P_DATASET_CREATE);
    H5Pset_chunk(plist, 1, chunks);
    hid_t dataset = H5Dcreate2(object, name, H5T_NATIVE_INT64, space, H5P_DEFAULT, plist, H5P_DEFAULT);
    if (dataset < 0 || H5Dwrite(dataset, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, values) < 0) return -1;
    H5Dclose(dataset);
    H5Pclose(plist);
    H5Sclose(space);
    return 0;
}

static int write_f64_1d(hid_t object, const char *name, const double *values) {
    hsize_t dims[1] = {NFRAMES};
    hsize_t maxdims[1] = {H5S_UNLIMITED};
    hsize_t chunks[1] = {2};
    hid_t space = H5Screate_simple(1, dims, maxdims);
    hid_t plist = H5Pcreate(H5P_DATASET_CREATE);
    H5Pset_chunk(plist, 1, chunks);
    hid_t dataset = H5Dcreate2(object, name, H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, plist, H5P_DEFAULT);
    if (dataset < 0 || H5Dwrite(dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, values) < 0) return -1;
    if (write_unit(dataset, "ps") < 0) return -1;
    H5Dclose(dataset);
    H5Pclose(plist);
    H5Sclose(space);
    return 0;
}

static int write_f64_3d(hid_t object, const char *name, const double *values, hsize_t d1, hsize_t d2) {
    hsize_t dims[3] = {NFRAMES, d1, d2};
    hsize_t maxdims[3] = {H5S_UNLIMITED, d1, d2};
    hsize_t chunks[3] = {2, d1, d2};
    hid_t space = H5Screate_simple(3, dims, maxdims);
    hid_t plist = H5Pcreate(H5P_DATASET_CREATE);
    H5Pset_chunk(plist, 3, chunks);
    H5Pset_shuffle(plist);
    H5Pset_deflate(plist, 6);
    hid_t dataset = H5Dcreate2(object, name, H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, plist, H5P_DEFAULT);
    if (dataset < 0 || H5Dwrite(dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, values) < 0) return -1;
    if (write_unit(dataset, "nm") < 0) return -1;
    H5Dclose(dataset);
    H5Pclose(plist);
    H5Sclose(space);
    return 0;
}

static int generate(const char *path) {
    hid_t file = H5Fcreate(path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (file < 0) return 2;
    hid_t h5md = H5Gcreate2(file, "h5md", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    hsize_t version_dims[1] = {2};
    hid_t version_space = H5Screate_simple(1, version_dims, NULL);
    hid_t version = H5Acreate2(h5md, "version", H5T_NATIVE_INT32, version_space, H5P_DEFAULT, H5P_DEFAULT);
    int32_t version_value[2] = {1, 0};
    if (version < 0 || H5Awrite(version, H5T_NATIVE_INT32, version_value) < 0) return 3;
    H5Aclose(version);
    H5Sclose(version_space);

    hid_t particles = H5Gcreate2(file, "particles", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    hid_t all = H5Gcreate2(particles, "all", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    hid_t position = H5Gcreate2(all, "position", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int64_t steps[NFRAMES] = {0, 50, 100, 150};
    double times[NFRAMES] = {0.0, 0.1, 0.2, 0.3};
    double positions[NFRAMES][NATOMS][3];
    for (int frame = 0; frame < NFRAMES; ++frame) {
        for (int atom = 0; atom < NATOMS; ++atom) {
            positions[frame][atom][0] = 0.1 + atom * 0.3 + frame * 0.01;
            positions[frame][atom][1] = 0.2 + atom * 0.3 + frame * 0.005;
            positions[frame][atom][2] = 0.3 + atom * 0.3 - frame * 0.0025;
        }
    }
    if (write_i64_1d(position, "step", steps) < 0 || write_f64_1d(position, "time", times) < 0 ||
        write_f64_3d(position, "value", &positions[0][0][0], NATOMS, 3) < 0) return 4;

    hid_t box = H5Gcreate2(all, "box", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (write_i64_attr(box, "dimension", 3) < 0) return 5;
    hid_t boundary_type = fixed_ascii(8);
    hsize_t boundary_dims[1] = {3};
    hid_t boundary_space = H5Screate_simple(1, boundary_dims, NULL);
    hid_t boundary = H5Acreate2(box, "boundary", boundary_type, boundary_space, H5P_DEFAULT, H5P_DEFAULT);
    char boundary_values[3][8];
    for (int i = 0; i < 3; ++i) memcpy(boundary_values[i], "periodic", 8);
    if (boundary < 0 || H5Awrite(boundary, boundary_type, boundary_values) < 0) return 6;
    H5Aclose(boundary);
    H5Sclose(boundary_space);
    H5Tclose(boundary_type);

    hid_t edges = H5Gcreate2(box, "edges", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (H5Lcreate_hard(file, "/particles/all/position/step", edges, "step", H5P_DEFAULT, H5P_DEFAULT) < 0 ||
        H5Lcreate_hard(file, "/particles/all/position/time", edges, "time", H5P_DEFAULT, H5P_DEFAULT) < 0) return 7;
    double boxes[NFRAMES][3][3];
    for (int frame = 0; frame < NFRAMES; ++frame) {
        double edge = 4.0 + frame * 0.01;
        boxes[frame][0][0] = edge; boxes[frame][0][1] = 0.1; boxes[frame][0][2] = 0.2;
        boxes[frame][1][0] = 0.3; boxes[frame][1][1] = edge + 0.5; boxes[frame][1][2] = 0.4;
        boxes[frame][2][0] = 0.5; boxes[frame][2][1] = 0.6; boxes[frame][2][2] = edge + 1.0;
    }
    if (write_f64_3d(edges, "value", &boxes[0][0][0], 3, 3) < 0) return 8;

    H5Gclose(edges);
    H5Gclose(box);
    H5Gclose(position);
    H5Gclose(all);
    H5Gclose(particles);
    H5Gclose(h5md);
    return H5Fclose(file) < 0 ? 9 : 0;
}

static uint64_t hash_u64(uint64_t hash, uint64_t value) {
    for (int shift = 56; shift >= 0; shift -= 8) {
        hash ^= (value >> shift) & 0xffu;
        hash *= UINT64_C(1099511628211);
    }
    return hash;
}

static uint64_t hash_double(uint64_t hash, double value) {
    uint64_t bits;
    memcpy(&bits, &value, sizeof(bits));
    return hash_u64(hash, bits);
}

static int inspect(const char *path, long selected) {
    hid_t file = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (file < 0) return 2;
    /* The fixture names its group "all", the SDK writes "system". */
    int all = H5Lexists(file, "particles/all", H5P_DEFAULT) > 0;
    hid_t group = H5Gopen2(file, all ? "particles/all" : "particles/system", H5P_DEFAULT);
    if (group < 0) return 3;
    hid_t position = H5Gopen2(group, "position", H5P_DEFAULT);
    hid_t step = H5Dopen2(position, "step", H5P_DEFAULT);
    hid_t time = H5Dopen2(position, "time", H5P_DEFAULT);
    hid_t value = H5Dopen2(position, "value", H5P_DEFAULT);
    hid_t box = H5Gopen2(group, "box", H5P_DEFAULT);
    hid_t edges = H5Gopen2(box, "edges", H5P_DEFAULT);
    hid_t box_value = H5Dopen2(edges, "value", H5P_DEFAULT);
    if (position < 0 || step < 0 || time < 0 || value < 0 || box < 0 || edges < 0 || box_value < 0) return 3;

    hsize_t dims[3];
    if (H5Dget_space(value) < 0) return 4;
    H5Sget_simple_extent_dims(H5Dget_space(value), dims, NULL);
    hsize_t frames = dims[0], natoms = dims[1];
    int64_t *steps = malloc(frames * sizeof(int64_t));
    double *times = malloc(frames * sizeof(double));
    double *positions = malloc(frames * natoms * 3 * sizeof(double));
    double *boxes = malloc(frames * 9 * sizeof(double));
    if (!steps || !times || !positions || !boxes) return 5;
    if (H5Dread(step, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, steps) < 0 ||
        H5Dread(time, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, times) < 0 ||
        H5Dread(value, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, positions) < 0 ||
        H5Dread(box_value, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, boxes) < 0) return 6;

    uint64_t hash = UINT64_C(14695981039346656037);
    for (hsize_t frame = 0; frame < frames; ++frame) {
        hash = hash_u64(hash, natoms);
        hash = hash_u64(hash, (uint64_t)steps[frame]);
        hash = hash_double(hash, times[frame]);
        for (int i = 0; i < 9; ++i) hash = hash_double(hash, boxes[frame * 9 + i]);
        for (hsize_t i = 0; i < natoms * 3; ++i) hash = hash_double(hash, positions[frame * natoms * 3 + i]);
        if ((long)frame == selected) {
            printf("selected=%ld step=%lld time=%.9g x0=%.9g y0=%.9g z0=%.9g\n",
                   selected, (long long)steps[frame], times[frame],
                   positions[frame * natoms * 3], positions[frame * natoms * 3 + 1],
                   positions[frame * natoms * 3 + 2]);
        }
    }
    printf("frames=%llu natoms=%llu hash=%016llx\n",
           (unsigned long long)frames, (unsigned long long)natoms, (unsigned long long)hash);
    free(steps); free(times); free(positions); free(boxes);
    H5Dclose(box_value); H5Gclose(edges); H5Gclose(box); H5Dclose(value);
    H5Dclose(time); H5Dclose(step); H5Gclose(position); H5Gclose(group); H5Fclose(file);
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
    fprintf(stderr, "usage: %s generate OUTPUT.h5\n", argv[0]);
    fprintf(stderr, "       %s inspect INPUT.h5 FRAME\n", argv[0]);
    return 2;
}
