#include <hdf5.h>
#include <stdint.h>

static int write_i64(hid_t parent, const char *name, const hsize_t dims[1], const int64_t values[2]) {
    hid_t space = H5Screate_simple(1, dims, NULL);
    hid_t type = H5T_NATIVE_INT64;
    hid_t data = H5Dcreate2(parent, name, type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (data < 0 || H5Dwrite(data, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, values) < 0) {
        if (data >= 0) H5Dclose(data);
        H5Sclose(space);
        return -1;
    }
    H5Dclose(data);
    H5Sclose(space);
    return 0;
}

static int write_f64(hid_t parent, const char *name, const hsize_t dims[2], const double values[6]) {
    hid_t space = H5Screate_simple(2, dims, NULL);
    hid_t type = H5T_NATIVE_DOUBLE;
    hid_t data = H5Dcreate2(parent, name, type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (data < 0 || H5Dwrite(data, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, values) < 0) {
        if (data >= 0) H5Dclose(data);
        H5Sclose(space);
        return -1;
    }
    H5Dclose(data);
    H5Sclose(space);
    return 0;
}

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    hid_t file = H5Fcreate(argv[1], H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (file < 0) return 3;
    hid_t particles = H5Gcreate2(file, "particles", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    hid_t value = H5Gcreate2(particles, "value", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    const hsize_t one[1] = {2};
    const hsize_t two[2] = {2, 3};
    const int64_t steps[2] = {7, 8};
    const double positions[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    if (write_i64(value, "step", one, steps) < 0 ||
        write_f64(value, "position", two, positions) < 0) {
        H5Gclose(value);
        H5Gclose(particles);
        H5Fclose(file);
        return 4;
    }
    H5Gclose(value);
    H5Gclose(particles);
    H5Fclose(file);
    return 0;
}
