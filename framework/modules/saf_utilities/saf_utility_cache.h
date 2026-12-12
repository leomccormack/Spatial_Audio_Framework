/*
 * Copyright 2026 Christian Hoene
 *
 * Permission to use, copy, modify, and/or distribute this software for any
 * purpose with or without fee is hereby granted, provided that the above
 * copyright notice and this permission notice appear in all copies.
 *
 * THE SOFTWARE IS PROVIDED "AS IS" AND THE AUTHOR DISCLAIMS ALL WARRANTIES WITH
 * REGARD TO THIS SOFTWARE INCLUDING ALL IMPLIED WARRANTIES OF MERCHANTABILITY
 * AND FITNESS. IN NO EVENT SHALL THE AUTHOR BE LIABLE FOR ANY SPECIAL, DIRECT,
 * INDIRECT, OR CONSEQUENTIAL DAMAGES OR ANY DAMAGES WHATSOEVER RESULTING FROM
 * LOSS OF USE, DATA OR PROFITS, WHETHER IN AN ACTION OF CONTRACT, NEGLIGENCE OR
 * OTHER TORTIOUS ACTION, ARISING OUT OF OR IN CONNECTION WITH THE USE OR
 * PERFORMANCE OF THIS SOFTWARE.
 */

/**
 * @file saf_utility_cache.h
 * @ingroup Utilities
 * @brief An optional, process-wide cache for the results of expensive,
 *        deterministic set-up computations
 *
 * Several SAF functions that prepare HRTF data take a long time but always
 * return the same result for the same input: estimateITDs(),
 * HRIRs2HRTFs_afSTFT(), getVoronoiWeights() and generateVBAPgainTable3D().
 * An application that creates many instances of, for example, binauraliser,
 * ambi_bin or ambi_dec with the same HRIRs computes the same data in every
 * instance. With the cache enabled, each distinct computation is done only
 * once; later calls with byte-identical input get a copy of the stored result.
 *
 * The cache is disabled by default, so nothing changes for applications that
 * do not enable it. It is thread-safe: if several threads ask for the same
 * result at the same time, one computes it and the others wait for it.
 * Entries are only freed by saf_cache_clear() (or when the cache is disabled).
 *
 * @author Christian Hoene
 * @date 12.12.2026
 * @license ISC
 */

#ifndef SAF_CACHE_H_INCLUDED
#define SAF_CACHE_H_INCLUDED

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif /* __cplusplus */

/* ========================================================================== */
/*                                 Public API                                 */
/* ========================================================================== */

/**
 * Enables (1) or disables (0) the cache; it is disabled by default
 *
 * Disabling the cache also frees all entries.
 */
void saf_cache_enable(int enable);

/** Returns 1 if the cache is enabled, 0 if not */
int saf_cache_isEnabled(void);

/** Frees all entries of the cache (it stays enabled, if it was) */
void saf_cache_clear(void);

/** Returns the number of entries in the cache */
int saf_cache_getNumEntries(void);

/** Returns the number of bytes held by the cache (keys and results) */
size_t saf_cache_getMemoryUsage(void);


/* ========================================================================== */
/*                    Functions used by the cached SAF functions              */
/* ========================================================================== */

/** Identifies the cached SAF function, part of every key */
typedef enum {
    SAF_CACHE_FN_ESTIMATE_ITDS = 1,       /**< estimateITDs() */
    SAF_CACHE_FN_HRIRS2HRTFS_AFSTFT,      /**< HRIRs2HRTFs_afSTFT() */
    SAF_CACHE_FN_VORONOI_WEIGHTS,         /**< getVoronoiWeights() */
    SAF_CACHE_FN_VBAP_GAINTABLE_3D        /**< generateVBAPgainTable3D() */
} SAF_CACHE_FUNCTIONS;

/** A cache key: the function and all its input, byte for byte */
typedef struct _saf_cache_key {
    unsigned char* data;  /**< Serialised input */
    size_t len;           /**< Length of data, in bytes */
    size_t cap;           /**< Allocated length of data, in bytes */
    int error;            /**< 1 if an allocation failed */
} saf_cache_key;

/**
 * Starts a key for function 'fn'
 *
 * Returns 0 (and leaves the key empty) if the cache is disabled; the caller
 * then computes the result as usual and calls neither saf_cache_lookup() nor
 * saf_cache_store().
 */
int saf_cache_keyBegin(saf_cache_key* key, SAF_CACHE_FUNCTIONS fn);

/** Appends 'len' bytes of input to the key */
void saf_cache_keyAdd(saf_cache_key* key, const void* data, size_t len);

/** Appends an int to the key */
void saf_cache_keyAddInt(saf_cache_key* key, int value);

/**
 * Looks the key up; locks the cache until saf_cache_store() or
 * saf_cache_release() is called for the same key
 *
 * Returns 1 and sets result and resultLen to the stored result (owned by the
 * cache; copy it before calling saf_cache_release()) if the key is known.
 * Returns 0 if not: the caller computes the result and passes it to
 * saf_cache_store(), or calls saf_cache_release() if the computation failed.
 * Holding the lock while computing makes other threads that want the same
 * result wait for it instead of computing it too.
 */
int saf_cache_lookup(saf_cache_key* key, const void** result, size_t* resultLen);

/** Stores a copy of the result for the key, unlocks the cache, frees the key */
void saf_cache_store(saf_cache_key* key, const void* result, size_t resultLen);

/** Unlocks the cache and frees the key without storing anything */
void saf_cache_release(saf_cache_key* key);


#ifdef __cplusplus
} /* extern "C" { */
#endif /* __cplusplus */

#endif /* SAF_CACHE_H_INCLUDED */
