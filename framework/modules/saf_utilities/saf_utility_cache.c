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
 * @file saf_utility_cache.c
 * @ingroup Utilities
 * @brief An optional, process-wide cache for the results of expensive,
 *        deterministic set-up computations
 *
 * @author Christian Hoene
 * @date 12.12.2026
 * @license ISC
 */

#include "saf_utility_cache.h"
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

/* ========================================================================== */
/*                       A recursive, lazily created lock                     */
/* ========================================================================== */

#if defined(_WIN32)
# include <windows.h>
static CRITICAL_SECTION cacheLock;
static INIT_ONCE cacheLockOnce = INIT_ONCE_STATIC_INIT;
static BOOL CALLBACK cacheLockInit(PINIT_ONCE once, PVOID param, PVOID* ctx){
    (void)once; (void)param; (void)ctx;
    InitializeCriticalSection(&cacheLock); /* recursive */
    return TRUE;
}
static void lockCache(void){
    InitOnceExecuteOnce(&cacheLockOnce, cacheLockInit, NULL, NULL);
    EnterCriticalSection(&cacheLock);
}
static void unlockCache(void){ LeaveCriticalSection(&cacheLock); }
#else
# include <pthread.h>
static pthread_mutex_t cacheLock;
static pthread_once_t cacheLockOnce = PTHREAD_ONCE_INIT;
static void cacheLockInit(void){
    pthread_mutexattr_t attr;
    pthread_mutexattr_init(&attr);
    pthread_mutexattr_settype(&attr, PTHREAD_MUTEX_RECURSIVE);
    pthread_mutex_init(&cacheLock, &attr);
    pthread_mutexattr_destroy(&attr);
}
static void lockCache(void){
    pthread_once(&cacheLockOnce, cacheLockInit);
    pthread_mutex_lock(&cacheLock);
}
static void unlockCache(void){ pthread_mutex_unlock(&cacheLock); }
#endif


/* ========================================================================== */
/*                                   Entries                                  */
/* ========================================================================== */

typedef struct _saf_cache_entry {
    uint64_t hash;
    unsigned char* key;
    size_t keyLen;
    void* result;
    size_t resultLen;
    struct _saf_cache_entry* next;
} saf_cache_entry;

static int cacheEnabled = 0;               /* guarded by cacheLock */
static saf_cache_entry* cacheEntries = NULL; /* guarded by cacheLock */

/* FNV-1a, 64 bit: only to skip entries quickly; keys are compared in full */
static uint64_t hashKey(const unsigned char* data, size_t len)
{
    uint64_t h = 14695981039346656037ULL;
    size_t i;
    for(i=0; i<len; i++){
        h ^= data[i];
        h *= 1099511628211ULL;
    }
    return h;
}

static void freeEntries(void)
{
    saf_cache_entry* e, *next;
    for(e = cacheEntries; e != NULL; e = next){
        next = e->next;
        free(e->key);
        free(e->result);
        free(e);
    }
    cacheEntries = NULL;
}

static void freeKey(saf_cache_key* key)
{
    free(key->data);
    key->data = NULL;
    key->len = key->cap = 0;
}


/* ========================================================================== */
/*                                 Public API                                 */
/* ========================================================================== */

void saf_cache_enable(int enable)
{
    lockCache();
    cacheEnabled = enable ? 1 : 0;
    if(!cacheEnabled)
        freeEntries();
    unlockCache();
}

int saf_cache_isEnabled(void)
{
    int enabled;
    lockCache();
    enabled = cacheEnabled;
    unlockCache();
    return enabled;
}

void saf_cache_clear(void)
{
    lockCache();
    freeEntries();
    unlockCache();
}

int saf_cache_getNumEntries(void)
{
    int n = 0;
    saf_cache_entry* e;
    lockCache();
    for(e = cacheEntries; e != NULL; e = e->next)
        n++;
    unlockCache();
    return n;
}

size_t saf_cache_getMemoryUsage(void)
{
    size_t bytes = 0;
    saf_cache_entry* e;
    lockCache();
    for(e = cacheEntries; e != NULL; e = e->next)
        bytes += sizeof(saf_cache_entry) + e->keyLen + e->resultLen;
    unlockCache();
    return bytes;
}


/* ========================================================================== */
/*                    Functions used by the cached SAF functions              */
/* ========================================================================== */

int saf_cache_keyBegin(saf_cache_key* key, SAF_CACHE_FUNCTIONS fn)
{
    memset(key, 0, sizeof(saf_cache_key));
    if(!saf_cache_isEnabled())
        return 0;
    saf_cache_keyAddInt(key, (int)fn);
    return 1;
}

void saf_cache_keyAdd(saf_cache_key* key, const void* data, size_t len)
{
    unsigned char* grown;
    size_t cap;
    if(key->error || len==0)
        return;
    if(key->len + len > key->cap){
        cap = key->cap ? key->cap : 256;
        while(cap < key->len + len)
            cap *= 2;
        grown = (unsigned char*)realloc(key->data, cap);
        if(grown == NULL){
            key->error = 1;
            return;
        }
        key->data = grown;
        key->cap = cap;
    }
    memcpy(key->data + key->len, data, len);
    key->len += len;
}

void saf_cache_keyAddInt(saf_cache_key* key, int value)
{
    saf_cache_keyAdd(key, &value, sizeof(int));
}

int saf_cache_lookup(saf_cache_key* key, const void** result, size_t* resultLen)
{
    saf_cache_entry* e;
    uint64_t hash;

    *result = NULL;
    *resultLen = 0;
    lockCache(); /* released by saf_cache_store() or saf_cache_release() */
    if(key->error || !cacheEnabled)
        return 0;
    hash = hashKey(key->data, key->len);
    for(e = cacheEntries; e != NULL; e = e->next){
        if(e->hash==hash && e->keyLen==key->len && memcmp(e->key, key->data, key->len)==0){
            *result = e->result;
            *resultLen = e->resultLen;
            return 1;
        }
    }
    return 0;
}

void saf_cache_store(saf_cache_key* key, const void* result, size_t resultLen)
{
    saf_cache_entry* e;

    /* still holding the lock taken in saf_cache_lookup() */
    if(!key->error && cacheEnabled){
        e = (saf_cache_entry*)calloc(1, sizeof(saf_cache_entry));
        if(e != NULL){
            e->result = malloc(resultLen ? resultLen : 1);
            if(e->result != NULL){
                memcpy(e->result, result, resultLen);
                e->resultLen = resultLen;
                e->hash = hashKey(key->data, key->len);
                e->key = key->data;    /* the entry takes over the key */
                e->keyLen = key->len;
                key->data = NULL;
                e->next = cacheEntries;
                cacheEntries = e;
            }
            else
                free(e);
        }
    }
    freeKey(key);
    unlockCache();
}

void saf_cache_release(saf_cache_key* key)
{
    freeKey(key);
    unlockCache();
}
