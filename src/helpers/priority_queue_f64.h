#ifndef TOPOTOOLBOX_PRIORITY_QUEUE_F64_H
#define TOPOTOOLBOX_PRIORITY_QUEUE_F64_H

#include <stddef.h>
#include <stdint.h>

/*
  Priority queue implemented as a binary min-heap

  Priorities (i.e. elevations) are stored in their correct positions
  in a double array while indices are stored in a ptrdiff_t array.
 */
typedef struct {
  double *priorities;
  ptrdiff_t *back;  // Back pointers: heap[back[idx]] == idx
  ptrdiff_t *heap;
  ptrdiff_t max_size;  // Not sure if we really need this
  ptrdiff_t count;
} PriorityQueueF64;

// Create a priority queue
//
// If flag is nonzero, assume that the arrays have been pre-filled and
// run the heap algorithm to ensure that the queue is ready to use.
PriorityQueueF64 pq64_create(ptrdiff_t count, ptrdiff_t *heap, ptrdiff_t *back,
                             double *priorities, int32_t flag);

// Returns 1 if queue is empty, 0 if queue has elements
int32_t pq64_isempty(PriorityQueueF64 *q);

double pq64_get_priority(PriorityQueueF64 *q, ptrdiff_t key);

// Insert key with priority
void pq64_insert(PriorityQueueF64 *q, ptrdiff_t key, double priority);

// Delete the minimum key from the queue and return it
//
// The corresponding priority can still be retrieved with get_priority
ptrdiff_t pq64_deletemin(PriorityQueueF64 *q);

void pq64_decrease_key(PriorityQueueF64 *q, ptrdiff_t idx, double new_priority);
void pq64_increase_key(PriorityQueueF64 *q, ptrdiff_t idx, double new_priority);

// For testing
int32_t pq64_hasminheap(PriorityQueueF64 *q);

#endif  // TOPOTOOLBOX_PRIORITY_QUEUE_F64_H
