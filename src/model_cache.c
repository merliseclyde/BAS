// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
#include "bas.h"
#include <stdint.h>

/* A compact cache of the log marginal likelihoods of models that the MCMC
   samplers have fit but not stored (proposals that were rejected, or
   accepted on an iteration that is thinned out), so that a model proposed
   again is not refit.  Only the model, as a bit set over the variables
   that are sampled, and its log marginal likelihood are kept: 8 bytes per
   64 variables plus 8 bytes per model, with the table at most half full,
   so about 32 bytes per model for p <= 64 and 288 bytes for p = 1000.
   (The tree used by the samplers takes up to p nodes of about 56 bytes for
   each model, and the stored models their coefficients and standard
   errors; GitHub issue #20.)  A model taken from the cache and accepted is
   refit to obtain the rest of its summaries.

   The table is an open-addressing hash table with linear probing that
   doubles when it is half full, up to a limit on its memory, after which
   no more models are added.  It is allocated with R_alloc, so it is freed
   at the end of the call to the sampler, also on an error or interrupt
   (the tables that have been outgrown are freed then too, which at most
   doubles the memory used). */

struct model_cache {
  int nvars, nwords;
  R_xlen_t capacity, size, max_size;
  uint64_t *keys;   /* nwords per slot */
  double *values;
  unsigned char *used;
  double max_bytes;
  uint64_t *keybuf; /* scratch key */
};

static size_t cache_slot_bytes(int nwords)
{
  return (size_t) nwords * sizeof(uint64_t) + sizeof(double) + 1;
}

static void cache_alloc(model_cache *c, R_xlen_t capacity)
{
  c->capacity = capacity;
  c->keys = (uint64_t *) R_alloc((size_t) capacity * c->nwords, sizeof(uint64_t));
  c->values = (double *) R_alloc((size_t) capacity, sizeof(double));
  c->used = (unsigned char *) R_alloc((size_t) capacity, sizeof(unsigned char));
  memset(c->used, 0, (size_t) capacity);
}

/* a cache for models over the variables vars[0], ..., vars[nvars - 1], using
   at most max_mb megabytes; NULL if max_mb is not positive */
model_cache *model_cache_create(int nvars, double max_mb)
{
  model_cache *c;
  R_xlen_t cap = 1024;

  if (!(max_mb > 0.0) || nvars < 1) return NULL;
  c = (model_cache *) R_alloc(1, sizeof(model_cache));
  c->nvars = nvars;
  c->nwords = (nvars + 63) / 64;
  c->size = 0;
  c->max_bytes = max_mb * 1048576.0;
  /* the table must hold at least one model, half full */
  while (cap > 2 && (double) cap * cache_slot_bytes(c->nwords) > c->max_bytes) {
    cap /= 2;
  }
  cache_alloc(c, cap);
  c->max_size = cap / 2;
  c->keybuf = (uint64_t *) R_alloc(c->nwords, sizeof(uint64_t));
  return c;
}

R_xlen_t model_cache_size(model_cache *c)
{
  return (c == NULL) ? 0 : c->size;
}

static void cache_key(model_cache *c, int *model, struct Var *vars,
                      uint64_t *key)
{
  int i;

  memset(key, 0, c->nwords * sizeof(uint64_t));
  for (i = 0; i < c->nvars; i++) {
    if (model[vars[i].index] == 1) key[i / 64] |= ((uint64_t) 1) << (i % 64);
  }
}

/* splitmix64 finalizer, combined over the words of the key */
static uint64_t cache_hash(const uint64_t *key, int nwords)
{
  uint64_t h = 0x9E3779B97F4A7C15ULL, z;
  int w;

  for (w = 0; w < nwords; w++) {
    z = key[w] + h + 0x9E3779B97F4A7C15ULL * (w + 1);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    h = z ^ (z >> 31);
  }
  return h;
}

/* the slot holding key, or the empty slot where it would go */
static R_xlen_t cache_find(model_cache *c, const uint64_t *key)
{
  R_xlen_t mask = c->capacity - 1,
    s = (R_xlen_t) (cache_hash(key, c->nwords) & (uint64_t) mask);

  while (c->used[s] &&
         memcmp(c->keys + (size_t) s * c->nwords, key,
                c->nwords * sizeof(uint64_t)) != 0) {
    s = (s + 1) & mask;
  }
  return s;
}

/* 1 and *logmarg if the model is in the cache, 0 otherwise */
int model_cache_lookup(model_cache *c, int *model, struct Var *vars,
                       double *logmarg)
{
  uint64_t *key;
  R_xlen_t s;

  if (c == NULL || c->size == 0) return 0;
  key = c->keybuf;
  cache_key(c, model, vars, key);
  s = cache_find(c, key);
  if (!c->used[s]) return 0;
  *logmarg = c->values[s];
  return 1;
}

static void cache_grow(model_cache *c)
{
  uint64_t *keys = c->keys;
  double *values = c->values;
  unsigned char *used = c->used;
  R_xlen_t old = c->capacity, i, s;

  cache_alloc(c, 2 * old);
  for (i = 0; i < old; i++) {
    if (used[i]) {
      s = cache_find(c, keys + (size_t) i * c->nwords);
      memcpy(c->keys + (size_t) s * c->nwords, keys + (size_t) i * c->nwords,
             c->nwords * sizeof(uint64_t));
      c->values[s] = values[i];
      c->used[s] = 1;
    }
  }
}

/* add a model; ignored once the cache has reached its memory limit */
void model_cache_insert(model_cache *c, int *model, struct Var *vars,
                        double logmarg)
{
  uint64_t *key;
  R_xlen_t s;

  if (c == NULL) return;
  if (c->size >= c->max_size) {
    if (2.0 * c->capacity * cache_slot_bytes(c->nwords) > c->max_bytes) return;
    cache_grow(c);
    c->max_size = c->capacity / 2;
  }
  key = c->keybuf;
  cache_key(c, model, vars, key);
  s = cache_find(c, key);
  if (!c->used[s]) {
    memcpy(c->keys + (size_t) s * c->nwords, key, c->nwords * sizeof(uint64_t));
    c->used[s] = 1;
    c->size++;
  }
  c->values[s] = logmarg;
}
