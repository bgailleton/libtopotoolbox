#undef NDEBUG

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "flow.h"
#include "grid.h"
#include "topotoolbox.h"
#include "utils.h"

#define test(desc)                                               \
  for (int _res = 0, _break = 1; _break; _break = 0,             \
           _res ? printf("not ok %d - %s\n", ++_testcount, desc) \
                : printf("ok %d - %s\n", ++_testcount, desc),    \
           _success |= _res)
#define test_fail _res = 1
#define test_init()                                                    \
  for (int _success = 0, _testcount = (printf("TAP version 14\n"), 0), \
           _break = 1;                                                 \
       _break; _break = 0, printf("1..%d\n", _testcount), exit(_success))

int test_tsort(Flow fd) {
  // Are the edge lists topologically sorted?
  // All incoming edges to a vertex v occur before any outgoing edges

  int tsort_success = 1;

  Grid outdegree = GridCreate(GridU8, NULL, fd.cellsize, fd.dims);

  for (ptrdiff_t e = 0; e < fd.count; e++) {
    ptrdiff_t u = fd.source[e];
    ptrdiff_t v = fd.target[e];

    ((uint8_t *)outdegree.data)[u] += 1;
    if (((uint8_t *)outdegree.data)[v] > 0) {
      tsort_success = 0;
    }
  }
  if (!tsort_success) {
    printf("# Edge list was not topologically sorted\n");
  }
  GridFree(&outdegree);
  return tsort_success;
}

int test_nanflow(Flow fd, Grid dem) {
  // Missing data in the DEM should have no flow into or out of them.
  int res = 1;

  for (ptrdiff_t e = 0; e < fd.count; e++) {
    ptrdiff_t u = fd.source[e];
    ptrdiff_t v = fd.target[e];
    if (isnan(((float *)dem.data)[u])) {
      res = 0;
      printf("# NaN pixel of DEM is a source: %ld\n", u);
    }

    if (isnan(((float *)dem.data)[v])) {
      res = 0;
      printf("# NaN pixel of DEM is a target: %ld\n", v);
    }
  }

  return res;
}

int test_lower_neighbors(Flow fd, Grid dem) {
  // Every edge should point to a strictly lower neighbor
  int res = 1;

  for (ptrdiff_t e = 0; e < fd.count; e++) {
    ptrdiff_t u = fd.source[e];
    ptrdiff_t v = fd.target[e];

    ptrdiff_t ui = u % fd.dims[0];
    ptrdiff_t uj = u / fd.dims[0];

    ptrdiff_t vi = v % fd.dims[0];
    ptrdiff_t vj = v / fd.dims[0];

    if (llabs(ui - vi) > 1 || llabs(uj - vj) > 1) {
      printf("# Indices (%ld, %ld) and (%ld,%ld) are not neighbors.\n", ui, uj,
             vi, vj);
      res = 0;
    }

    if (!(((float *)dem.data)[v] < ((float *)dem.data)[u])) {
      printf("# Edge %ld => %ld does not point downhill.\n", u, v);
      res = 0;
    }
  }
  return res;
}

int test_sum_edge_weights(Flow fd) {
  // Outgoing edge weights should sum to one
  int res = 1;

  Grid edge_sums = GridCreate(GridF32, NULL, fd.cellsize, fd.dims);
  for (ptrdiff_t e = 0; e < fd.count; e++) {
    ptrdiff_t u = fd.source[e];

    ((float *)edge_sums.data)[u] += fd.fraction[e];
  }

  for (ptrdiff_t e = 0; e < fd.count; e++) {
    ptrdiff_t u = fd.source[e];

    if (fabsf(((float *)edge_sums.data)[u] - 1.0f) > 1e-6) {
      printf("# Outgoing edges from pixel %ld do not sum to 1.\n", u);
      res = 0;
    }
  }
  GridFree(&edge_sums);

  return res;
}

// If node is not NULL, the edge list is built in that order instead
// of being topologically sorted
Flow mfd_flow(Grid dem, uint8_t *mask, ptrdiff_t *node, ptrdiff_t node_count,
              int order) {
  Flow fd = {0};

  Grid direction = GridCreate(GridU8, NULL, dem.cellsize, dem.dims);
  flow_routing_mfd_directions_f32(direction.data, dem.data, dem.dims, order);
  if (mask != NULL) {
    edgeset_mask_targets(direction.data, mask, dem.dims, order);
  }

  Grid scan = GridCreate(GridIdx, NULL, dem.cellsize, dem.dims);
  ptrdiff_t count = edgeset_scan(scan.data, direction.data, direction.dims);
  float *weight = calloc(count, sizeof *weight);
  flow_routing_mfd_weights_f32(weight, direction.data, dem.data, dem.cellsize,
                               0.0f, dem.dims, order);

  Grid stream = GridCreate(GridIdx, NULL, dem.cellsize, dem.dims);
  ptrdiff_t *source = calloc(count, sizeof *source);
  ptrdiff_t *target = calloc(count, sizeof *target);
  float *sorted_weight = calloc(count, sizeof *sorted_weight);

  Grid stack = GridCreate(GridIdx, NULL, dem.cellsize, dem.dims);
  Grid stackdir = GridCreate(GridU8, NULL, dem.cellsize, dem.dims);
  Grid visited = GridCreate(GridU8, NULL, dem.cellsize, dem.dims);
  if (node != NULL) {
    count = flow_routing_edgelist(source, target, sorted_weight, node,
                                  node_count, direction.data, weight, scan.data,
                                  dem.dims, order);
  } else {
    flow_routing_tsort(stream.data, source, target, sorted_weight, stack.data,
                       stackdir.data, direction.data, weight, scan.data,
                       visited.data, count, dem.dims, order);
  }

  fd.stream = stream.data;
  fd.source = source;
  fd.target = target;
  fd.fraction = sorted_weight;
  fd.count = count;
  fd.cellsize = dem.cellsize;
  fd.dims[0] = dem.dims[0];
  fd.dims[1] = dem.dims[1];

  GridFree(&visited);
  GridFree(&stackdir);
  GridFree(&stack);

  free(weight);
  GridFree(&scan);
  GridFree(&direction);

  return fd;
}

int main(void) {
  test_init() {
    test("Slope") {
      ptrdiff_t dims[2] = {3, 3};
      float data[9] = {2, 2, 2, 1, 1, 1, 0, 0, 0};
      Grid dem = GridCreate(GridF32, data, 1.0, dims);
      Flow fd = mfd_flow(dem, NULL, NULL, 0, 0);

      if (!test_tsort(fd)) test_fail;
      if (!test_nanflow(fd, dem)) test_fail;
      if (!test_lower_neighbors(fd, dem)) test_fail;
      if (!test_sum_edge_weights(fd)) test_fail;

      FlowFree(&fd);
    }

    test("Sink") {
      ptrdiff_t dims[2] = {3, 3};
      float data[9] = {2, 2, 2, 2, 1, 2, 2, 2, 2};
      Grid dem = GridCreate(GridF32, data, 1.0, dims);
      Flow fd = mfd_flow(dem, NULL, NULL, 0, 0);

      if (!test_tsort(fd)) test_fail;
      if (!test_nanflow(fd, dem)) test_fail;
      if (!test_lower_neighbors(fd, dem)) test_fail;
      if (!test_sum_edge_weights(fd)) test_fail;

      FlowFree(&fd);
    }

    test("Outward sloping cone") {
      ptrdiff_t dims[2] = {17, 17};
      float cellsize = 150.0 / (dims[0] - 1);
      Grid dem = GridCreate(GridF32, NULL, cellsize, dims);
      for (ptrdiff_t j = 0; j < dims[1]; j++) {
        for (ptrdiff_t i = 0; i < dims[0]; i++) {
          float x = cellsize * i - 75.0;
          float y = cellsize * j - 75.0;
          ((float *)dem.data)[j * dims[0] + i] = 200 - sqrtf(x * x + y * y);
        }
      }

      Flow fd = mfd_flow(dem, NULL, NULL, 0, 0);

      if (!test_tsort(fd)) test_fail;
      if (!test_nanflow(fd, dem)) test_fail;
      if (!test_lower_neighbors(fd, dem)) test_fail;
      if (!test_sum_edge_weights(fd)) test_fail;

      FlowFree(&fd);
      GridFree(&dem);
    }

    test("nans") {
      ptrdiff_t dims[2] = {5, 5};
      float cellsize = 1.0;
      Grid dem = GridCreate(GridF32, NULL, cellsize, dims);

      for (ptrdiff_t j = 0; j < dims[1]; j++) {
        for (ptrdiff_t i = 0; i < dims[0]; i++) {
          float x = cellsize * i;
          float y = cellsize * j;
          ((float *)dem.data)[j * dims[0] + i] = x + y;
        }
      }
      ((float *)dem.data)[2 * dims[0] + 2] = NAN;

      Flow fd = mfd_flow(dem, NULL, NULL, 0, 0);

      if (!test_tsort(fd)) test_fail;
      if (!test_nanflow(fd, dem)) test_fail;
      if (!test_lower_neighbors(fd, dem)) test_fail;
      if (!test_sum_edge_weights(fd)) test_fail;

      FlowFree(&fd);
      GridFree(&dem);
    }

    test("Partition") {
      // The center pixel drops by 1 to a cardinal and to a diagonal
      // neighbor. The flow should be split equally between them.
      ptrdiff_t dims[2] = {3, 3};
      float data[9] = {2, 2, 2, 2, 1, 2, 2, 0, 0};
      Grid dem = GridCreate(GridF32, data, 1.0, dims);
      Flow fd = mfd_flow(dem, NULL, NULL, 0, 0);

      int center_edges = 0;
      for (ptrdiff_t e = 0; e < fd.count; e++) {
        if (fd.source[e] == 4) {
          center_edges++;
          if (fabsf(fd.fraction[e] - 0.5f) > 1e-6) test_fail;
        }
      }
      if (center_edges != 2) test_fail;

      FlowFree(&fd);
    }

    test("Masked targets") {
      ptrdiff_t dims[2] = {3, 3};
      float data[9] = {2, 2, 2, 1, 1, 1, 0, 0, 0};
      uint8_t mask[9] = {1, 1, 1, 1, 0, 1, 1, 1, 1};
      Grid dem = GridCreate(GridF32, data, 1.0, dims);
      Flow fd = mfd_flow(dem, mask, NULL, 0, 0);

      for (ptrdiff_t e = 0; e < fd.count; e++) {
        if (fd.target[e] == 4) test_fail;
      }
      if (!test_tsort(fd)) test_fail;
      if (!test_sum_edge_weights(fd)) test_fail;

      FlowFree(&fd);
    }

    test("Freeman partition") {
      // Same drop to a cardinal and to a diagonal neighbor. With an
      // exponent of 1 the cardinal edge gets sqrt(2) times the flow
      // of the diagonal edge.
      ptrdiff_t dims[2] = {3, 3};
      float data[9] = {2, 2, 2, 2, 1, 2, 2, 0, 0};
      uint8_t direction[9];
      ptrdiff_t scan[9];
      float weight[16];

      flow_routing_mfd_directions_f32(direction, data, dims, 0);
      ptrdiff_t count = edgeset_scan(scan, direction, dims);
      flow_routing_mfd_freeman_weights_f32(weight, direction, data, 1.0f, 0.0f,
                                           1.0f, dims, 0);

      if (count - scan[4] < 2) test_fail;
      float w1 = weight[scan[4]];
      float w2 = weight[scan[4] + 1];
      float ratio = w1 > w2 ? w1 / w2 : w2 / w1;
      if (fabsf(w1 + w2 - 1.0f) > 1e-6) test_fail;
      if (fabsf(ratio - sqrtf(2.0f)) > 1e-5) test_fail;
    }

    test("Priority flood order") {
      // The reversed stack of the priority flood is a topological
      // order of the filled DEM, so it should give the same flow
      // accumulation as the topological sort.
      ptrdiff_t dims[2] = {19, 17};
      ptrdiff_t n = dims[0] * dims[1];

      Grid dem = GridRandom(0x746f706f7f6f6f6c, 1.0, dims);
      Grid filled = GridCreate(GridF32, NULL, 1.0, dims);
      ptrdiff_t *stack = calloc(n, sizeof *stack);
      ptrdiff_t *node = calloc(n, sizeof *node);
      ptrdiff_t *heap = calloc(n, sizeof *heap);
      ptrdiff_t *back = calloc(n, sizeof *back);
      uint8_t *bc = calloc(n, sizeof *bc);

      for (ptrdiff_t j = 0; j < dims[1]; j++) {
        for (ptrdiff_t i = 0; i < dims[0]; i++) {
          bc[j * dims[0] + i] =
              i == 0 || i == dims[0] - 1 || j == 0 || j == dims[1] - 1;
        }
      }

      ptrdiff_t count = priority_flood_f32(filled.data, stack, heap, back,
                                           dem.data, bc, 0.0f, dims);
      for (ptrdiff_t k = 0; k < count; k++) {
        node[k] = stack[count - 1 - k];
      }

      Flow sorted = mfd_flow(filled, NULL, NULL, 0, 0);
      Flow listed = mfd_flow(filled, NULL, node, count, 0);

      if (listed.count != sorted.count) test_fail;
      if (!test_tsort(listed)) test_fail;

      Grid sorted_acc = FlowAccumulation(sorted);
      Grid listed_acc = FlowAccumulation(listed);
      if (!GridAllClose(sorted_acc, listed_acc, 1e-5)) test_fail;

      GridFree(&listed_acc);
      GridFree(&sorted_acc);
      FlowFree(&listed);
      FlowFree(&sorted);

      free(bc);
      free(back);
      free(heap);
      free(node);
      free(stack);
      GridFree(&filled);
      GridFree(&dem);
    }

    test("Memory order random") {
      ptrdiff_t dims[2] = {19, 17};

      Grid fdem = GridRandom(0x746f706f7f6f6f6c, 1.0, dims);
      Grid cdem = GridTranspose(fdem);

      Flow cfd = mfd_flow(cdem, NULL, NULL, 0, 1);
      Flow ffd = mfd_flow(fdem, NULL, NULL, 0, 0);

      Grid cacc = FlowAccumulation(cfd);
      Grid facc = FlowAccumulation(ffd);
      Grid caccT = GridTranspose(cacc);

      if (!GridAllClose(caccT, facc, 1e-5)) test_fail;

      GridFree(&caccT);
      GridFree(&cacc);
      GridFree(&facc);

      FlowFree(&cfd);
      FlowFree(&ffd);

      GridFree(&cdem);
      GridFree(&fdem);
    }
  }
}
