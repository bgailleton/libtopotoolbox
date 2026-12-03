#define TOPOTOOLBOX_BUILD

#include <math.h>

#include "topotoolbox.h"

#define SQRT2 1.41421356237309504880

TOPOTOOLBOX_API
void flow_routing_mfd_directions_f32(uint8_t *direction, float *dem,
                                     ptrdiff_t dims[2], int order) {
  // Multiple flow direction routing: flow to every strictly lower
  // neighbor. Comparisons with NaNs are false, so NaN pixels have no
  // outgoing edges and receive no flow.

  // These are the offsets for the appropriate neighbors.
  ptrdiff_t e[2][8] = {{0, -1, -1, -1, 0, 1, 1, 1},
                       {1, 1, 0, -1, -1, -1, 0, 1}};

  for (ptrdiff_t j = 0; j < dims[1]; j++) {
    for (ptrdiff_t i = 0; i < dims[0]; i++) {
      float z = dem[j * dims[0] + i];
      direction[j * dims[0] + i] = 0;

      for (ptrdiff_t n = 0; n < 8; n++) {
        ptrdiff_t in = i + e[order & 1][n];
        ptrdiff_t jn = j + e[(order ^ 1) & 1][n];

        if (in < 0 || in >= dims[0] || jn < 0 || jn >= dims[1]) {
          continue;
        }

        if (dem[jn * dims[0] + in] < z) {
          direction[j * dims[0] + i] |= 1 << n;
        }
      }
    }
  }
}

TOPOTOOLBOX_API
void flow_routing_mfd_directions_f64(uint8_t *direction, double *dem,
                                     ptrdiff_t dims[2], int order) {
  ptrdiff_t e[2][8] = {{0, -1, -1, -1, 0, 1, 1, 1},
                       {1, 1, 0, -1, -1, -1, 0, 1}};

  for (ptrdiff_t j = 0; j < dims[1]; j++) {
    for (ptrdiff_t i = 0; i < dims[0]; i++) {
      double z = dem[j * dims[0] + i];
      direction[j * dims[0] + i] = 0;

      for (ptrdiff_t n = 0; n < 8; n++) {
        ptrdiff_t in = i + e[order & 1][n];
        ptrdiff_t jn = j + e[(order ^ 1) & 1][n];

        if (in < 0 || in >= dims[0] || jn < 0 || jn >= dims[1]) {
          continue;
        }

        if (dem[jn * dims[0] + in] < z) {
          direction[j * dims[0] + i] |= 1 << n;
        }
      }
    }
  }
}

TOPOTOOLBOX_API
void flow_routing_mfd_weights_f32(float *weight, uint8_t *direction, float *dem,
                                  float cellsize, float min_slope,
                                  ptrdiff_t dims[2], int order) {
  // The flow is partitioned in proportion to max(slope, min_slope) *
  // distance, which is the elevation drop to each receiver as long as
  // the slope is larger than min_slope.
  ptrdiff_t e[2][8] = {{0, -1, -1, -1, 0, 1, 1, 1},
                       {1, 1, 0, -1, -1, -1, 0, 1}};

  float chamfer[8] = {1.0f, (float)SQRT2, 1.0f, (float)SQRT2,
                      1.0f, (float)SQRT2, 1.0f, (float)SQRT2};

  float w[8];

  ptrdiff_t k = 0;
  for (ptrdiff_t j = 0; j < dims[1]; j++) {
    for (ptrdiff_t i = 0; i < dims[0]; i++) {
      float z = dem[j * dims[0] + i];
      uint8_t d = direction[j * dims[0] + i];

      ptrdiff_t count = 0;
      float total = 0.0f;
      for (ptrdiff_t n = 0; n < 8; n++) {
        if (!(d & (1 << n))) {
          continue;
        }
        ptrdiff_t in = i + e[order & 1][n];
        ptrdiff_t jn = j + e[(order ^ 1) & 1][n];

        float distance = chamfer[n] * cellsize;
        float slope = (z - dem[jn * dims[0] + in]) / distance;
        w[count] = (slope > min_slope ? slope : min_slope) * distance;
        total += w[count++];
      }

      for (ptrdiff_t m = 0; m < count; m++) {
        weight[k++] = w[m] / total;
      }
    }
  }
}

TOPOTOOLBOX_API
void flow_routing_mfd_weights_f64(float *weight, uint8_t *direction,
                                  double *dem, double cellsize,
                                  double min_slope, ptrdiff_t dims[2],
                                  int order) {
  ptrdiff_t e[2][8] = {{0, -1, -1, -1, 0, 1, 1, 1},
                       {1, 1, 0, -1, -1, -1, 0, 1}};

  double chamfer[8] = {1.0, SQRT2, 1.0, SQRT2, 1.0, SQRT2, 1.0, SQRT2};

  // The weights are normalized in double precision before they are
  // stored
  double w[8];

  ptrdiff_t k = 0;
  for (ptrdiff_t j = 0; j < dims[1]; j++) {
    for (ptrdiff_t i = 0; i < dims[0]; i++) {
      double z = dem[j * dims[0] + i];
      uint8_t d = direction[j * dims[0] + i];

      ptrdiff_t count = 0;
      double total = 0.0;
      for (ptrdiff_t n = 0; n < 8; n++) {
        if (!(d & (1 << n))) {
          continue;
        }
        ptrdiff_t in = i + e[order & 1][n];
        ptrdiff_t jn = j + e[(order ^ 1) & 1][n];

        double distance = chamfer[n] * cellsize;
        double slope = (z - dem[jn * dims[0] + in]) / distance;
        w[count] = (slope > min_slope ? slope : min_slope) * distance;
        total += w[count++];
      }

      for (ptrdiff_t m = 0; m < count; m++) {
        weight[k++] = (float)(w[m] / total);
      }
    }
  }
}

TOPOTOOLBOX_API
void flow_routing_mfd_freeman_weights_f32(float *weight, uint8_t *direction,
                                          float *dem, float cellsize,
                                          float min_slope, float exponent,
                                          ptrdiff_t dims[2], int order) {
  // The flow is partitioned in proportion to max(slope,
  // min_slope)^exponent following Freeman (1991).
  ptrdiff_t e[2][8] = {{0, -1, -1, -1, 0, 1, 1, 1},
                       {1, 1, 0, -1, -1, -1, 0, 1}};

  float chamfer[8] = {1.0f, (float)SQRT2, 1.0f, (float)SQRT2,
                      1.0f, (float)SQRT2, 1.0f, (float)SQRT2};

  float w[8];

  ptrdiff_t k = 0;
  for (ptrdiff_t j = 0; j < dims[1]; j++) {
    for (ptrdiff_t i = 0; i < dims[0]; i++) {
      float z = dem[j * dims[0] + i];
      uint8_t d = direction[j * dims[0] + i];

      ptrdiff_t count = 0;
      float total = 0.0f;
      for (ptrdiff_t n = 0; n < 8; n++) {
        if (!(d & (1 << n))) {
          continue;
        }
        ptrdiff_t in = i + e[order & 1][n];
        ptrdiff_t jn = j + e[(order ^ 1) & 1][n];

        float slope = (z - dem[jn * dims[0] + in]) / (chamfer[n] * cellsize);
        w[count] = powf(slope > min_slope ? slope : min_slope, exponent);
        total += w[count++];
      }

      for (ptrdiff_t m = 0; m < count; m++) {
        weight[k++] = w[m] / total;
      }
    }
  }
}

TOPOTOOLBOX_API
void flow_routing_mfd_freeman_weights_f64(float *weight, uint8_t *direction,
                                          double *dem, double cellsize,
                                          double min_slope, double exponent,
                                          ptrdiff_t dims[2], int order) {
  ptrdiff_t e[2][8] = {{0, -1, -1, -1, 0, 1, 1, 1},
                       {1, 1, 0, -1, -1, -1, 0, 1}};

  double chamfer[8] = {1.0, SQRT2, 1.0, SQRT2, 1.0, SQRT2, 1.0, SQRT2};

  double w[8];

  ptrdiff_t k = 0;
  for (ptrdiff_t j = 0; j < dims[1]; j++) {
    for (ptrdiff_t i = 0; i < dims[0]; i++) {
      double z = dem[j * dims[0] + i];
      uint8_t d = direction[j * dims[0] + i];

      ptrdiff_t count = 0;
      double total = 0.0;
      for (ptrdiff_t n = 0; n < 8; n++) {
        if (!(d & (1 << n))) {
          continue;
        }
        ptrdiff_t in = i + e[order & 1][n];
        ptrdiff_t jn = j + e[(order ^ 1) & 1][n];

        double slope = (z - dem[jn * dims[0] + in]) / (chamfer[n] * cellsize);
        w[count] = pow(slope > min_slope ? slope : min_slope, exponent);
        total += w[count++];
      }

      for (ptrdiff_t m = 0; m < count; m++) {
        weight[k++] = (float)(w[m] / total);
      }
    }
  }
}
