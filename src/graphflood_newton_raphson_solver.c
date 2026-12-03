#define TOPOTOOLBOX_BUILD

#include <math.h>

#include "topotoolbox.h"

/*
  Discharge carried by a depth h over the link to the receiver, with
  the water surface slope (drop + h - receiver_depth) / distance.
 */
static double manning_discharge(double h, double drop, double receiver_depth,
                                double distance, double width, double manning) {
  double slope = fmax((drop + h - receiver_depth) / distance, 0.0);
  return width / manning * pow(h, 5.0 / 3.0) * sqrt(slope);
}

TOPOTOOLBOX_API
void graphflood_bottom_up_depth(double *depth, ptrdiff_t *node,
                                ptrdiff_t node_count, ptrdiff_t *receiver,
                                double *distance, double *width, double *dem,
                                double *discharge, double *manning) {
  for (ptrdiff_t k = 0; k < node_count; k++) {
    ptrdiff_t u = node[k];
    ptrdiff_t r = receiver[u];
    if (r < 0) {
      continue;
    }

    double q = fmax(discharge[u], 0.0);
    double drop = dem[u] - dem[r];
    double receiver_depth = depth[r];
    double length = distance[u];

    // The water surface cannot be lower than the one of the receiver
    double lo = fmax(receiver_depth - drop, 0.0);
    if (q <= 0.0) {
      depth[u] = lo;
      continue;
    }

    // The Manning depth at the current slope is the first guess
    double old = fmax(depth[u], 0.0);
    double old_slope = fmax((drop + old - receiver_depth) / length, 1e-12);
    double guess = pow(q * manning[u] / (width[u] * sqrt(old_slope)), 0.6);

    double hi = fmax(fmax(old, guess), lo + 1e-7);
    for (int it = 0; it < 64; it++) {
      if (manning_discharge(hi, drop, receiver_depth, length, width[u],
                            manning[u]) >= q) {
        break;
      }
      hi = 2 * hi + 1e-6;
    }

    // Newton-Raphson iterations, falling back to bisection when a step
    // leaves the bracket
    double x = fmin(fmax(guess, lo), hi);
    for (int it = 0; it < 32; it++) {
      double qx = manning_discharge(x, drop, receiver_depth, length, width[u],
                                    manning[u]);
      if (qx < q) {
        lo = x;
      } else {
        hi = x;
      }
      if (fabs(qx - q) <= 1e-10 * q || hi - lo <= 1e-12 * hi) {
        break;
      }

      double slope = (drop + x - receiver_depth) / length;
      double derivative = qx * 5.0 / 3.0 / fmax(x, 1e-12);
      if (slope > 0.0) {
        derivative += qx * 0.5 / (slope * length);
      }
      double next = x - (qx - q) / fmax(derivative, 1e-20);
      if (!(next > lo && next < hi)) {
        next = 0.5 * (lo + hi);
      }
      x = next;
    }
    depth[u] = x;
  }
}
