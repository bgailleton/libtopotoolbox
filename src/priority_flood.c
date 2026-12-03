#define TOPOTOOLBOX_BUILD

#include <math.h>
#include <stddef.h>
#include <stdint.h>

#include "helpers/priority_queue.h"
#include "helpers/priority_queue_f64.h"
#include "topotoolbox.h"

/*
  Priority flood with epsilon filling (Barnes et al. 2014)

  Pixels with bc == 1 seed the priority queue. Pixels are removed
  from the queue in order of increasing elevation and each unvisited
  neighbor is raised to the next representable value above the
  current pixel plus epsilon if it is not already higher. The filled
  DEM therefore has no flats and the order in which pixels leave the
  queue is a topological order of the filled DEM.

  The back pointers of the priority queue also mark the visited
  pixels: -2 for pixels that have not been queued yet, a nonnegative
  heap position for pixels in the queue and -1 for pixels that have
  left the queue.
*/
TOPOTOOLBOX_API
ptrdiff_t priority_flood_f32(float *output, ptrdiff_t *stack, ptrdiff_t *heap,
                             ptrdiff_t *back, float *dem, uint8_t *bc,
                             float epsilon, ptrdiff_t dims[2]) {
  PriorityQueue q = pq_create(dims[0] * dims[1], heap, back, output, 0);

  for (ptrdiff_t j = 0; j < dims[1]; j++) {
    for (ptrdiff_t i = 0; i < dims[0]; i++) {
      ptrdiff_t idx = j * dims[0] + i;
      output[idx] = dem[idx];
      back[idx] = -2;
      if (bc[idx] == 1 && !isnan(dem[idx])) {
        pq_insert(&q, idx, dem[idx]);
      }
    }
  }

  ptrdiff_t i_offset[8] = {-1, -1, -1, 0, 0, 1, 1, 1};
  ptrdiff_t j_offset[8] = {-1, 0, 1, -1, 1, -1, 0, 1};

  ptrdiff_t count = 0;
  while (!pq_isempty(&q)) {
    ptrdiff_t trial = pq_deletemin(&q);
    if (stack != NULL) {
      stack[count] = trial;
    }
    count++;

    float z = nextafterf(output[trial], INFINITY) + epsilon;

    ptrdiff_t j = trial / dims[0];
    ptrdiff_t i = trial % dims[0];

    for (ptrdiff_t neighbor = 0; neighbor < 8; neighbor++) {
      ptrdiff_t neighbor_i = i + i_offset[neighbor];
      ptrdiff_t neighbor_j = j + j_offset[neighbor];
      ptrdiff_t neighbor_idx = neighbor_j * dims[0] + neighbor_i;

      // Skip pixels outside the boundary, NaNs and visited pixels
      if (neighbor_i < 0 || neighbor_i >= dims[0] || neighbor_j < 0 ||
          neighbor_j >= dims[1] || isnan(dem[neighbor_idx]) ||
          back[neighbor_idx] != -2) {
        continue;
      }

      float neighbor_z = output[neighbor_idx];
      pq_insert(&q, neighbor_idx, neighbor_z > z ? neighbor_z : z);
    }
  }
  return count;
}

TOPOTOOLBOX_API
ptrdiff_t priority_flood_f64(double *output, ptrdiff_t *stack, ptrdiff_t *heap,
                             ptrdiff_t *back, double *dem, uint8_t *bc,
                             double epsilon, ptrdiff_t dims[2]) {
  PriorityQueueF64 q = pq64_create(dims[0] * dims[1], heap, back, output, 0);

  for (ptrdiff_t j = 0; j < dims[1]; j++) {
    for (ptrdiff_t i = 0; i < dims[0]; i++) {
      ptrdiff_t idx = j * dims[0] + i;
      output[idx] = dem[idx];
      back[idx] = -2;
      if (bc[idx] == 1 && !isnan(dem[idx])) {
        pq64_insert(&q, idx, dem[idx]);
      }
    }
  }

  ptrdiff_t i_offset[8] = {-1, -1, -1, 0, 0, 1, 1, 1};
  ptrdiff_t j_offset[8] = {-1, 0, 1, -1, 1, -1, 0, 1};

  ptrdiff_t count = 0;
  while (!pq64_isempty(&q)) {
    ptrdiff_t trial = pq64_deletemin(&q);
    if (stack != NULL) {
      stack[count] = trial;
    }
    count++;

    double z = nextafter(output[trial], INFINITY) + epsilon;

    ptrdiff_t j = trial / dims[0];
    ptrdiff_t i = trial % dims[0];

    for (ptrdiff_t neighbor = 0; neighbor < 8; neighbor++) {
      ptrdiff_t neighbor_i = i + i_offset[neighbor];
      ptrdiff_t neighbor_j = j + j_offset[neighbor];
      ptrdiff_t neighbor_idx = neighbor_j * dims[0] + neighbor_i;

      // Skip pixels outside the boundary, NaNs and visited pixels
      if (neighbor_i < 0 || neighbor_i >= dims[0] || neighbor_j < 0 ||
          neighbor_j >= dims[1] || isnan(dem[neighbor_idx]) ||
          back[neighbor_idx] != -2) {
        continue;
      }

      double neighbor_z = output[neighbor_idx];
      pq64_insert(&q, neighbor_idx, neighbor_z > z ? neighbor_z : z);
    }
  }
  return count;
}
