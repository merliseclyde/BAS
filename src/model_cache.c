// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
#include "bas.h"
#include <stdint.h>

/* A hash table of the models visited by the MCMC samplers (GitHub issue
   #20).  It holds two kinds of model:

   - models stored in the result, with their position ('where'), so that
     a model proposed again is found without the tree that the samplers
     used before.  The tree takes up to p nodes of about 56 bytes for each
     model, up to 56 KB per model when p = 1000;

   - models fit but not stored (proposals that were rejected, or accepted
     on an iteration that is thinned out), with their log marginal
     likelihood, so that they are not refit when proposed again.  A model
     taken from the table that is then accepted is refit to obtain the
     rest of its summaries.

   A model is kept as a bit set over the variables that are sampled with
   its log marginal likelihood and position: 8 bytes per 64 variables plus
   12 bytes, with the table at most half full, so about 40 bytes per model
   for p <= 64 and 280 bytes for p = 1000.  Stored models are always added;
   models that are not stored are added only while they take less than
   the memory limit (max_mb), after which they are refit when proposed
   again.

   The hash is Zobrist's: the XOR of a fixed random word for each variable
   in the model, so that the hash of a neighbour (one variable flipped) is
   found in O(1) (model_cache_set_base(), model_cache_lookup_flip(),
   model_cache_insert_flip(): asi_conditionals() looks up all p neighbours
   of a model, which with a key built for each cost O(p^2)).

   The table uses open addressing with linear probing and doubles when it
   is half full.  It is allocated with R_alloc, so it is freed at the end
   of the call to the sampler, also on an error or interrupt (the tables
   that have been outgrown are freed then too, which at most doubles the
   memory used). */

#define SLOT_EMPTY  -2
#define NOT_STORED  -1

struct model_cache {
  int nvars, nwords;
  R_xlen_t capacity, size, n_cached, max_cached;
  uint64_t *keys;   /* nwords per slot */
  double *values;   /* log marginal likelihoods */
  int *where;       /* position in the result, NOT_STORED or SLOT_EMPTY */
  uint64_t *keybuf; /* scratch key */
  uint64_t *basekey, basehash;  /* the model whose neighbours are looked up */
};

static size_t cache_slot_bytes(int nwords)
{
  return (size_t) nwords * sizeof(uint64_t) + sizeof(double) + sizeof(int);
}

static void cache_alloc(model_cache *c, R_xlen_t capacity)
{
  R_xlen_t i;

  c->capacity = capacity;
  c->keys = (uint64_t *) R_alloc((size_t) capacity * c->nwords,
                                 sizeof(uint64_t));
  c->values = (double *) R_alloc((size_t) capacity, sizeof(double));
  c->where = (int *) R_alloc((size_t) capacity, sizeof(int));
  for (i = 0; i < capacity; i++) c->where[i] = SLOT_EMPTY;
}

/* a table for models of the nvars sampled variables; models that are not
   stored may use up to max_mb megabytes (0 to not keep them) */
model_cache *model_cache_create(int nvars, double max_mb)
{
  model_cache *c;

  if (nvars < 0) return NULL;
  c = (model_cache *) R_alloc(1, sizeof(model_cache));
  c->nvars = nvars;
  /* one word also when every variable is forced in (a single model) */
  c->nwords = (nvars > 0) ? (nvars + 63) / 64 : 1;
  c->size = 0;
  c->n_cached = 0;
  /* the table is at most half full, so a model takes two slots */
  c->max_cached = (max_mb > 0.0) ?
    (R_xlen_t) (max_mb * 1048576.0 / (2.0 * cache_slot_bytes(c->nwords))) : 0;
  cache_alloc(c, 1024);
  c->keybuf = (uint64_t *) R_alloc(c->nwords, sizeof(uint64_t));
  c->basekey = (uint64_t *) R_alloc(c->nwords, sizeof(uint64_t));
  memset(c->basekey, 0, c->nwords * sizeof(uint64_t));
  c->basehash = 0;
  return c;
}

/* the model as a bit set over the sampled variables, in the order of vars */
static void cache_key(model_cache *c, int *model, struct Var *vars,
                      uint64_t *key)
{
  int i;

  memset(key, 0, c->nwords * sizeof(uint64_t));
  for (i = 0; i < c->nvars; i++) {
    if (model[vars[i].index] == 1)
      key[i / 64] |= ((uint64_t) 1) << (i % 64);
  }
}

/* the random word of variable i (splitmix64 of i) */
static inline uint64_t cache_zobrist(int i)
{
  uint64_t z = 0x9E3779B97F4A7C15ULL * ((uint64_t) i + 1);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

/* the XOR of the words of the variables in the key */
static uint64_t cache_hash(const uint64_t *key, int nwords)
{
  uint64_t h = 0;
  for (int w = 0; w < nwords; w++) {
    uint64_t b = key[w];
    while (b) {
      int t = __builtin_ctzll(b);
      h ^= cache_zobrist(64 * w + t);
      b &= b - 1;
    }
  }
  return h;
}

/* the slot holding key (whose hash is h), or the empty slot where it would go */
static R_xlen_t cache_find_h(model_cache *c, const uint64_t *key, uint64_t h)
{
  R_xlen_t mask = c->capacity - 1, s = (R_xlen_t) (h & (uint64_t) mask);

  while (c->where[s] != SLOT_EMPTY &&
         memcmp(c->keys + (size_t) s * c->nwords, key,
                c->nwords * sizeof(uint64_t)) != 0) {
    s = (s + 1) & mask;
  }
  return s;
}

static R_xlen_t cache_find(model_cache *c, const uint64_t *key)
{
  return cache_find_h(c, key, cache_hash(key, c->nwords));
}

/* 1 if the model is in the table, with its log marginal likelihood and
   its position in the result (-1 if it is not stored); 0 otherwise */
int model_cache_lookup(model_cache *c, int *model, struct Var *vars,
                       double *logmarg, int *where)
{
  R_xlen_t s;

  if (c == NULL || c->size == 0) return 0;
  cache_key(c, model, vars, c->keybuf);
  s = cache_find(c, c->keybuf);
  if (c->where[s] == SLOT_EMPTY) return 0;
  *logmarg = c->values[s];
  *where = c->where[s];
  return 1;
}

static void cache_grow(model_cache *c)
{
  uint64_t *keys = c->keys;
  double *values = c->values;
  int *where = c->where;
  R_xlen_t old = c->capacity, i, s;

  cache_alloc(c, 2 * old);
  for (i = 0; i < old; i++) {
    if (where[i] != SLOT_EMPTY) {
      s = cache_find(c, keys + (size_t) i * c->nwords);
      memcpy(c->keys + (size_t) s * c->nwords, keys + (size_t) i * c->nwords,
             c->nwords * sizeof(uint64_t));
      c->values[s] = values[i];
      c->where[s] = where[i];
    }
  }
}

static void cache_put(model_cache *c, int where, double logmarg)
{
  R_xlen_t s = cache_find(c, c->keybuf);

  if (c->where[s] == SLOT_EMPTY) {
    if (c->size >= c->capacity / 2) {
      cache_grow(c);
      s = cache_find(c, c->keybuf);
    }
    memcpy(c->keys + (size_t) s * c->nwords, c->keybuf,
           c->nwords * sizeof(uint64_t));
    c->size++;
    if (where == NOT_STORED) c->n_cached++;
  } else if (c->where[s] == NOT_STORED && where != NOT_STORED) {
    c->n_cached--;
  }
  c->values[s] = logmarg;
  c->where[s] = where;
}

/* the model whose neighbours are looked up next */
void model_cache_set_base(model_cache *c, int *model, struct Var *vars)
{
  if (c == NULL) return;
  cache_key(c, model, vars, c->basekey);
  c->basehash = cache_hash(c->basekey, c->nwords);
}

/* model_cache_lookup() for the base model with the i-th variable (of
   vars) flipped */
int model_cache_lookup_flip(model_cache *c, int i, double *logmarg, int *where)
{
  if (c == NULL || c->size == 0) return 0;
  uint64_t bit = ((uint64_t) 1) << (i % 64);
  c->basekey[i / 64] ^= bit;
  R_xlen_t s = cache_find_h(c, c->basekey, c->basehash ^ cache_zobrist(i));
  c->basekey[i / 64] ^= bit;
  if (c->where[s] == SLOT_EMPTY) return 0;
  *logmarg = c->values[s];
  *where = c->where[s];
  return 1;
}

/* model_cache_insert() for the base model with the i-th variable flipped */
void model_cache_insert_flip(model_cache *c, int i, double logmarg)
{
  if (c == NULL) return;
  if (c->n_cached >= c->max_cached) {
    /* only to leave a stored model as it is: nothing to add */
    return;
  }
  memcpy(c->keybuf, c->basekey, c->nwords * sizeof(uint64_t));
  c->keybuf[i / 64] ^= ((uint64_t) 1) << (i % 64);
  R_xlen_t s = cache_find_h(c, c->keybuf, c->basehash ^ cache_zobrist(i));
  if (c->where[s] >= 0) return;
  cache_put(c, NOT_STORED, logmarg);
}

/* add a model that is not stored, while the memory limit allows; a model
   that is stored is left as it is */
void model_cache_insert(model_cache *c, int *model, struct Var *vars,
                        double logmarg)
{
  R_xlen_t s;

  if (c == NULL) return;
  cache_key(c, model, vars, c->keybuf);
  s = cache_find(c, c->keybuf);
  if (c->where[s] >= 0) return;
  if (c->where[s] == SLOT_EMPTY && c->n_cached >= c->max_cached) return;
  cache_put(c, NOT_STORED, logmarg);
}

/* record that the model is stored at position where in the result */
void model_cache_store(model_cache *c, int *model, struct Var *vars,
                       int where, double logmarg)
{
  if (c == NULL) return;
  cache_key(c, model, vars, c->keybuf);
  cache_put(c, where, logmarg);
}
